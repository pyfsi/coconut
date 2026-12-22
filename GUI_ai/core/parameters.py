'''
parameters.py: SIM0/parameters.json, the settings of the simulation

The file itself is the only source: the GUI reads it, changes single values and keeps everything it does not know.
new() builds a first version, with the structure of examples/tube/fluent3d_abaqus3d and, for one solver, of
examples/test_single_solver.
'''
import copy
import json
import os

from core import outputs
from core.case import read_json, write_json
from core.fluent_setup import FORCES, directions

FILE = "parameters.json"
RBF = {"type": "mappers.interface",
       "settings": {"type": "mappers.radial_basis", "settings": {"directions": ["x", "y", "z"]}}}


def path(case):
    return os.path.join(case.folders.sim0, FILE)


def load(case):
    '''The parameters, or None if there is no file. A broken file raises ValueError.'''
    if not os.path.isfile(path(case)):
        return None
    with open(path(case)) as f:
        return json.load(f)


def save(case, parameters):
    write_json(path(case), parameters)


# ---------------------------------------------------------------------------------------------- #
# Reading and changing values
# ---------------------------------------------------------------------------------------------- #

def get(data, keys, default=None):
    for k in keys:
        try:
            data = data[k]
        except (KeyError, IndexError, TypeError):
            return default
    return data


def put(data, keys, value):
    for k in keys[:-1]:
        data = data.setdefault(k, {}) if isinstance(data, dict) else data[k]
    data[keys[-1]] = value


def wrapper(parameters, kind):
    '''The settings dictionary of the solver wrapper "fluent" or "abaqus" (also inside a mapped wrapper).'''
    for w in get(parameters, ["coupled_solver", "solver_wrappers"], []) or []:
        if w.get("type") == "solver_wrappers.mapped":
            w = get(w, ["settings", "solver_wrapper"], {})
        if ".{}.".format(kind) in w.get("type", ""):
            return w
    return None


def version(w):
    return w["type"].split(".")[-1] if w else None


def is_single(parameters):
    return get(parameters, ["coupled_solver", "type"]) == "coupled_solvers.test_single_solver"


def interface(surfaces, suffix, variables):
    return [{"model_part": s + suffix, "variables": list(variables)} for s in surfaces]


def set_surfaces(parameters, surfaces):
    '''The surfaces of the FSI interface in the Fluent wrapper.'''
    s = wrapper(parameters, "fluent")["settings"]
    s["thread_names"] = list(surfaces)
    s["interface_input"] = interface(surfaces, "_nodes", ["displacement"])
    s["interface_output"] = interface(surfaces, "_faces", ["pressure", "traction"])


def force_commands(surfaces, alpha):
    '''Fluent commands after every time step: drag and lift of the surfaces, printed in fluent.log.'''
    out = []
    for name, d in zip(("drag", "lift"), directions(alpha)):
        out.append('(newline) (display "{}") (newline)'.format(FORCES.format(name)))
        out.append('(ti-menu-load-string "report forces wall-forces n {} () {} n")'.format(
            " ".join(surfaces), " ".join("{:.10g}".format(c) for c in d)))
    return " ".join(out)


def timestep_commands(case):
    '''end_of_timestep_commands of the GUI: the forces, and the output planes chosen in PRE (core/outputs.py).'''
    pre = case.pre_cfd
    return " ".join(c for c in (force_commands(pre["fsi_surfaces"], pre["alpha"]), outputs.timestep_commands(case)) if c)


# ---------------------------------------------------------------------------------------------- #
# A new file
# ---------------------------------------------------------------------------------------------- #

def fluent_wrapper(case, max_nodes):
    pre = case.pre_cfd
    w = {"type": "solver_wrappers.fluent." + pre["version"],
         "settings": {"working_directory": "CFD", "case_file": case.case_file(), "dimensions": 3,
                      "unsteady": pre["time"] == "unsteady", "thread_names": [], "interface_input": [],
                      "interface_output": [], "cores": pre["cores"], "fluent_gui": False,
                      "max_nodes_per_face": max_nodes, "flow_iterations": 50, "save_results": 20}}
    set_surfaces({"coupled_solver": {"solver_wrappers": [w]}}, pre["fsi_surfaces"])
    w["settings"]["end_of_timestep_commands"] = timestep_commands(case)
    return w


def abaqus_wrapper(version_):
    w = {"type": "solver_wrappers.abaqus." + version_,
         "settings": {"working_directory": "CSM", "input_file": "case.inp", "cores": 1, "dimensions": 3,
                      "arraysize": 1e5, "save_results": 1,
                      "interface_input": interface(["WALLOUTSIDE"], "_load_points", ["pressure", "traction"]),
                      "interface_output": interface(["WALLOUTSIDE"], "_nodes", ["displacement"])}}
    return {"type": "solver_wrappers.mapped",
            "settings": {"solver_wrapper": w, "mapper_interface_input": copy.deepcopy(RBF),
                         "mapper_interface_output": copy.deepcopy(RBF)}}


def new(case, max_nodes=4, abaqus="v2024"):
    '''Parameters for the type of problem of the case. max_nodes: the most nodes of a face on the FSI surfaces.'''
    fluent = fluent_wrapper(case, max_nodes)
    settings = {"timestep_start": 0, "number_of_timesteps": 20, "delta_t": 1e-4}
    if case.problem == "single_cfd":
        solver = {"type": "coupled_solvers.test_single_solver", "test_settings": {"solver_index": 0},
                  "settings": {"write_results": 1, "case_name": "case"}, "solver_wrappers": [fluent]}
    elif case.problem == "single_csm":
        # the solver index is 1 (it sets the direction of the interface), so the flow solver stays in the list, unused
        solver = {"type": "coupled_solvers.test_single_solver", "test_settings": {"solver_index": 1},
                  "settings": {"write_results": 1, "case_name": "case"},
                  "solver_wrappers": [fluent, abaqus_wrapper(abaqus)]}
    else:
        settings["save_restart"] = -1
        solver = {"type": "coupled_solvers.iqni" if case.problem == "fsi" else "coupled_solvers.one_way",
                  "settings": {"omega": 0.01, "write_results": 1, "case_name": "case",
                               "model": {"type": "coupled_solvers.models.ls",
                                         "settings": {"min_significant": 1e-9, "q": 10}}},
                  "predictor": {"type": "predictors.linear"},
                  "convergence_criterion": {"type": "convergence_criteria.or", "settings": {"criteria_list": [
                      {"type": "convergence_criteria.iteration_limit", "settings": {"maximum": 20}},
                      {"type": "convergence_criteria.relative_norm", "settings": {"tolerance": 1e-3, "order": 2}}]}},
                  "solver_wrappers": [fluent, abaqus_wrapper(abaqus)]}
    return {"settings": settings, "coupled_solver": solver}


def from_pre(case, mesh):
    '''{setting of the Fluent wrapper: value} that follows from PRE.'''
    s = fluent_wrapper(case, max([mesh.zone(n).max_nodes for n in case.pre_cfd["fsi_surfaces"]], default=4))["settings"]
    keys = ["case_file", "unsteady", "thread_names", "max_nodes_per_face", "end_of_timestep_commands"]
    return {k: s[k] for k in keys}


def differs_from_pre(case, parameters, mesh):
    '''Names of the settings that do not match PRE (own Fluent commands, without the GUI's force reports, are fine).'''
    s, out = wrapper(parameters, "fluent")["settings"], []
    for k, v in from_pre(case, mesh).items():
        own_commands = k == "end_of_timestep_commands" and FORCES.format("") not in s.get(k, "")
        if s.get(k) != v and not own_commands:
            out.append(k)
    return out


def take_over(case, parameters, mesh):
    '''Set everything that follows from PRE; own Fluent commands are kept.'''
    changed, new_ = differs_from_pre(case, parameters, mesh), from_pre(case, mesh)
    s = wrapper(parameters, "fluent")["settings"]
    if "thread_names" in changed:
        set_surfaces(parameters, new_["thread_names"])
    s.update({k: new_[k] for k in changed})
    return changed


# ---------------------------------------------------------------------------------------------- #
# Checks
# ---------------------------------------------------------------------------------------------- #

def problems(case, parameters, mesh=None):
    '''[(level, message)]; an "error" blocks the launch.'''
    if parameters is None:
        return [("error", "SIM0/parameters.json does not exist yet")]
    out = []
    p, single = parameters, is_single(parameters)
    if single != case.problem.startswith("single"):
        out.append(("error", "parameters.json is for another type of problem ({})".format(
            get(p, ["coupled_solver", "type"]))))
    n, dt = get(p, ["settings", "number_of_timesteps"]), get(p, ["settings", "delta_t"])
    if not isinstance(n, int) or n < 1:
        out.append(("error", "The number of time steps must be at least 1"))
    if not isinstance(dt, (int, float)) or dt <= 0:
        out.append(("error", "delta_t must be larger than 0"))
    other = get(p, ["coupled_solver", "test_settings", "delta_t"])
    if single and other is not None and other != dt:
        out.append(("error", "delta_t is given twice: test_settings has {}, which CoCoNuT uses instead of {}".format(
            other, dt)))
    f = wrapper(p, "fluent")
    if case.problem != "single_csm":
        if f is None:
            return out + [("error", "No Fluent wrapper in parameters.json")]
        s = f["settings"]
        cfd = os.path.join(case.folders.sim0, s["working_directory"])
        for name in (s["case_file"], s["case_file"].replace(".cas", ".dat", 1)):
            if not os.path.isfile(os.path.join(cfd, name)):
                out.append(("error", "SIM0/{}/{} is missing: copy the Fluent case from PRE".format(
                    s["working_directory"], name)))
        upper = [t for t in s["thread_names"] if t != t.lower()]
        if upper:
            out.append(("error", "Surface names must be lower case, as in Fluent: " + ", ".join(upper)))
        if not s["thread_names"]:
            out.append(("error", "No FSI surfaces chosen"))
        copied = get(read_json(os.path.join(cfd, "copied.json"), {}), ["settings"], {})
        made = copied.get("time")
        if made and (made == "unsteady") != bool(s["unsteady"]):
            out.append(("error", "The Fluent case is {}, but parameters.json has unsteady = {}".format(
                made, s["unsteady"])))
        planes, every = outputs.in_commands(s.get("end_of_timestep_commands"))
        missing = [n for n in planes if n not in [q["name"] for q in copied.get("planes", [])]]
        if made and missing:
            out.append(("error", "The Fluent case in SIM0 has no output plane {}: make the case again in PRE "
                                 "(step 5) and copy it to SIM0".format(", ".join(missing))))
        if every and isinstance(n, int) and n % every:
            out.append(("warning", "The output planes are written every {} time steps, so not at the last one ({})"
                                   .format(every, n)))
        if mesh is not None:
            unknown = [t for t in s["thread_names"] if t not in mesh.names()]
            if unknown:
                out.append(("error", "Surfaces that are not in the mesh: " + ", ".join(unknown)))
            else:
                need = max([mesh.zone(t).max_nodes for t in s["thread_names"]], default=0)
                if s["max_nodes_per_face"] < need:
                    out.append(("error", "max_nodes_per_face is {}, but the surfaces have faces with {} nodes".format(
                        s["max_nodes_per_face"], need)))
                different = [k for k in differs_from_pre(case, p, mesh) if k != "max_nodes_per_face"]
                if different:
                    out.append(("warning", "Not the same as in PRE: {}. Use \"Take over from PRE\"".format(
                        ", ".join(different))))
        if s["cores"] > (os.cpu_count() or 1):
            out.append(("warning", "Fluent uses {} cores, this machine has {}".format(s["cores"], os.cpu_count())))
    a = wrapper(p, "abaqus")
    if case.problem != "single_cfd":
        if a is None:
            return out + [("error", "No Abaqus wrapper in parameters.json")]
        s = a["settings"]
        if not os.path.isfile(os.path.join(case.folders.sim0, s["working_directory"], s["input_file"])):
            out.append(("error", "SIM0/{}/{} is missing".format(s["working_directory"], s["input_file"])))
    if case.problem == "fsi_rbm":
        out.append(("error", "FSI + RBM is not available yet (see LIMITATIONS_ai.md)"))
    return out
