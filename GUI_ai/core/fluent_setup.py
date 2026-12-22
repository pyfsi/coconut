'''
fluent_setup.py: makes the Fluent case and data file for CoCoNuT from the mesh (PRE - CFD)

journal() writes the Fluent journal from the settings in case.json; start() runs it in batch in PRE/CFD/setup/. The
answers were checked with Fluent 2025R2. A group of empty lines accepts the defaults of the remaining questions (their
number depends on the version and the models); in the main menu an empty line does nothing.

CoCoNuT itself sets the time step and the dynamic mesh zones of the FSI surfaces (fluent.jou of the wrapper). The output
planes are made here too (core/outputs.py), with the initial flow on them in setup/planes/.
'''
import json
import math
import os
import re
import shutil

from core import msh, outputs, paths, runner, solvers
from core.case import read_json

TURBULENCE = {"kw-sst": "k-omega SST", "spalart-allmaras": "Spalart-Allmaras", "ke-realizable": "k-epsilon realizable",
              "laminar": "Laminar"}
EQUATIONS = {"kw-sst": ["k", "omega"], "spalart-allmaras": ["nut"], "ke-realizable": ["k", "epsilon"], "laminar": []}
COUPLING = {"coupled": 24, "simple": 20, "simplec": 21, "piso": 22}
PRESSURE = {"second-order": 12, "standard": 10, "presto": 14}
UPWIND = {1: 0, 2: 1}                                       # order: Fluent's number of the upwind scheme
FORCES = "### GUI forces {}"                                # line before a force report in the log
STAGE = "### GUI stage: "
ENDED = "### GUI steady flow: "                             # followed by converged | stopped | maximum
STOP = "stop_iterating"                                     # a file with this name ends the steady iterations
BLOCK = 5                                                   # iterations between two looks at that file
DONE = STAGE + "done"
DEFAULTS = "\n" * 14
# The steady iterations in blocks, so that they can be ended from outside without losing the flow
ITERATE = '''(define gui_left {n})
(do ((ready #f)) (ready)
    (let ((n (min gui_left {block})))
        (ti-menu-load-string (format #f "solve iterate ~a" n))
        (set! gui_left (- gui_left n))
        (set! ready (or (<= gui_left 0) (%rpgetvar 'solution/converged?) (file-exists? "{stop}")))
    )
)
(begin (newline) (display "{ended}")
    (display (if (%rpgetvar 'solution/converged?) "converged" (if (file-exists? "{stop}") "stopped" "maximum")))
    (newline)
)'''
WRAPPER = os.path.join(paths.REPO, "coupling_components", "solver_wrappers", "fluent")
SAFE = re.compile(r"[\w.:-]+")


def setup_folder(case):
    return os.path.join(case.folders.pre_cfd, "setup")


def directions(alpha):
    '''Unit vectors of drag and lift for an angle of attack in the x-z plane (x downstream, z up).'''
    a = math.radians(alpha)
    return (math.cos(a), 0.0, math.sin(a)), (-math.sin(a), 0.0, math.cos(a))


def request(case, mesh):
    '''
    Everything the Fluent case depends on; compared to see whether it is outdated. The quantities and the interval of
    the output planes are not in the case (they are in parameters.json); no planes is left out, as before they existed.
    '''
    keys = [k for k in case.pre_cfd if k not in ("cores", "output") and not (k == "planes" and not case.pre_cfd[k])]
    return {"settings": {k: case.pre_cfd[k] for k in sorted(keys)}, "mesh": msh.stamp(mesh.file)}


def problems(case, mesh):
    '''[(level, message)] of the PRE settings; an "error" means the case cannot be made.'''
    s, out = case.pre_cfd, []
    if mesh.dimensions != 3:
        out.append(("error", "The mesh is 2D; only 3D meshes are supported"))
    names = mesh.names()
    bad = [n for n in names + mesh.cell_zones if not SAFE.fullmatch(n)]
    if bad:
        out.append(("error", "Zone names with special characters: " + ", ".join(bad)))
    if not s["fsi_surfaces"]:
        out.append(("error", "Choose at least one FSI surface"))
    missing = [n for n in s["fsi_surfaces"] if n not in names]
    if missing:
        out.append(("error", "FSI surfaces that are not in the mesh: " + ", ".join(missing)))
    not_wall = [n for n in s["fsi_surfaces"] if n in names and mesh.zone(n).type != "wall"]
    if not_wall:
        out.append(("error", "FSI surfaces that are not walls: " + ", ".join(not_wall)))
    if not mesh.names("velocity-inlet"):
        out.append(("warning", "No velocity inlet in the mesh: the speed and angle of attack are not used"))
    for k in ("rho", "mu", "speed", "residual"):
        if not s[k] or s[k] <= 0:
            out.append(("error", "{} must be larger than 0".format(k)))
    if s["steady_iterations"] < 1:
        out.append(("warning", "No steady iterations: CoCoNuT starts from a uniform flow"))
    touching = mesh.touching([n for n in s["fsi_surfaces"] if n in names])
    for n in touching:
        z = s["zones"].get(n, {"type": "none"})
        if z["type"] != "plane":
            out.append(("warning", "{} touches an FSI surface but is {}: its nodes cannot follow the "
                                   "motion".format(n, "stationary" if z["type"] == "stationary" else "not set")))
        elif not any(z["normal"]):
            out.append(("error", "{}: the normal of the plane is zero".format(n)))
    return out + outputs.problems(case, mesh)


def _num(v):
    return "{:.10g}".format(float(v))


def journal(case, mesh):
    s = case.pre_cfd
    unsteady = s["time"] == "unsteady"
    drag, lift = directions(s["alpha"])
    u = [s["speed"] * c for c in drag]
    n_eq = 4 + len(EQUATIONS[s["turbulence"]])
    out = []
    add = out.append

    def stage(name):
        add("; ---- {} ----".format(name))
        add('(begin (newline) (display "{}{}") (newline))'.format(STAGE, name))

    def forces():
        for name, d in (("drag", drag), ("lift", lift)):
            add('(begin (newline) (display "{}") (newline))'.format(FORCES.format(name)))
            add("/report/forces/wall-forces n {} () {} n".format(" ".join(s["fsi_surfaces"]),
                                                                " ".join(_num(c) for c in d)))

    def schemes():
        add("/solve/set/p-v-coupling {}".format(COUPLING[s["coupling"]]))
        add("/solve/set/discretization-scheme/pressure {}".format(PRESSURE[s["pressure_scheme"]]))
        for name in ["mom"] + EQUATIONS[s["turbulence"]]:
            add("/solve/set/discretization-scheme/{} {}".format(name, UPWIND[s["upwind"]]))

    add("; setup_fluent.jou: written by the CoCoNuT AWEsim GUI; changes are overwritten")
    add("file set-batch-options n y n")                     # overwrite, exit on error, show questions
    add("(enable-dynamic-mesh-node-ids #t)")                # needed by CoCoNuT, before the mesh is read
    stage("read mesh")
    add('file read-case "../{}"'.format(os.path.basename(mesh.file)))
    add("/mesh/check")

    stage("models")
    add("/define/models/solver/pressure-based y")
    add("/define/models/steady")
    add("/define/models/viscous/{} y".format(s["turbulence"]))
    if s["turbulence"] == "ke-realizable":
        add("/define/models/viscous/near-wall-treatment/enhanced-wall-treatment? y")
    add("/define/materials/change-create air air y constant {} n n y constant {} n n n".format(
        _num(s["rho"]), _num(s["mu"])))

    stage("boundary conditions")
    # the intensity is given in percent here (in the mesh file and in expressions it is a fraction);
    # Spalart-Allmaras has one variable, so only the viscosity ratio
    turbulence = {0: "", 1: "turb-viscosity-ratio n {1}", 2: "turb-intensity {0} turb-viscosity-ratio {1}"}[
        len(EQUATIONS[s["turbulence"]])].format(_num(s["intensity"]), _num(s["viscosity_ratio"]))
    for z in mesh.names("velocity-inlet"):
        # components; absolute frame; gauge pressure 0; Cartesian; no profiles
        add("/define/boundary-conditions/velocity-inlet {} no yes yes no 0 yes no {} no {} no {}{}".format(
            z, *(_num(c) for c in u), DEFAULTS))
        if turbulence:
            add("/define/boundary-conditions/set/velocity-inlet {} () {} q".format(z, turbulence))
    for z in mesh.names("pressure-outlet"):
        if turbulence:
            add("/define/boundary-conditions/set/pressure-outlet {} () {} q".format(z, turbulence))

    stage("initial flow")
    schemes()
    add("/solve/monitors/residual/check-convergence " + " ".join(["y"] * n_eq))
    add("/solve/monitors/residual/convergence-criteria " + " ".join([_num(s["residual"])] * n_eq))
    add("/solve/initialize/hyb-initialization")
    if s["steady_iterations"] > 0:
        out.extend(ITERATE.format(n=int(s["steady_iterations"]), block=BLOCK, stop=STOP, ended=ENDED).splitlines())
    forces()

    stage("dynamic mesh")
    if unsteady:
        add("/define/models/unsteady-{}-order y".format({1: "1st", 2: "2nd"}[s["order"]]))
        schemes()                                           # Fluent goes back to SIMPLE when unsteady is switched on
        add("/define/dynamic-mesh/dynamic-mesh y n n y n")
    else:
        add("/define/dynamic-mesh/dynamic-mesh y n n")
    sm = s["smoothing"]
    base = "/define/dynamic-mesh/controls/"
    add(base + "smoothing y")
    add(base + "smoothing-parameters/smoothing-method " + sm["method"])
    if sm["method"] == "diffusion":
        add(base + 'smoothing-parameters/diffusion-coeff-function "{}"'.format(sm["function"]))
        add(base + "smoothing-parameters/diffusion-coeff-parameter " + _num(sm["parameter"]))
    else:
        add(base + "smoothing-parameters/constant-factor " + _num(sm["spring_factor"]))
        add(base + "smoothing-parameters/spring-on-all-elements y")
    add(base + "smoothing-parameters/max-iter {}".format(int(sm["max_iter"])))
    add(base + "layering n")
    add(base + "remeshing n")
    for z in mesh.names():
        c = s["zones"].get(z, {"type": "none"})
        if z in s["fsi_surfaces"] or c["type"] == "none":
            continue
        if c["type"] == "plane":                            # no feature detection, smoothing, no remeshing
            add("/define/dynamic-mesh/zones/create {} deforming plane {} {} {}{}".format(
                z, " ".join(_num(v) for v in c["point"]), " ".join(_num(v) for v in c["normal"]),
                "n y n n" if sm["method"] == "spring" else "n y n", DEFAULTS))      # spring: no Laplace smoothing
        else:
            add("/define/dynamic-mesh/zones/create {} stationary{}".format(z, DEFAULTS))
    add("; {}: no zone here. CoCoNuT makes the dynamic mesh zones of the FSI surfaces".format(
        ", ".join(s["fsi_surfaces"])))
    add("; at the start of every simulation, with its own fluent.jou")
    add("/define/dynamic-mesh/zones/list")

    if s["planes"]:
        stage("output planes")
        out.extend(outputs.journal_part(case))

    stage("write")
    add('/report/summary y "summary.txt"')
    add('/file/write-case-data "{}"'.format(case.case_file()))
    stage("done")
    add("exit y")
    return "\n".join(out) + "\n"


def coconut_part(case, delta_t=None):
    '''
    The commands with which CoCoNuT adds the FSI surfaces to the case at the start of a simulation, read from the
    fluent.jou of the wrapper and written out for the surfaces of this case.
    '''
    surfaces, unsteady = case.pre_cfd["fsi_surfaces"], case.pre_cfd["time"] == "unsteady"
    with open(os.path.join(WRAPPER, "fluent.jou")) as f:
        text = f.read()
    out = ["; from coupling_components/solver_wrappers/fluent/fluent.jou, for time step 0"]
    for title, begin, end in (("functions that move the nodes and read the loads (fluent.c)", "COMPILE AND LOAD UDF",
                               "STORE REPORTING INTERVAL"),
                              ("dynamic mesh of the FSI surfaces", "SETUP DYNAMIC MESH (FSI)", "STORE COORDINATES"),
                              ("time step", "SET DELTA_T", "FSI LOOP")):
        part = text[text.index(begin):text.index(end)]
        commands = []
        for c in re.findall(r'ti-menu-load-string (?:\(format #f )?"((?:[^"\\]|\\.)*)"', part):
            c = c.replace("\\n", "").replace('\\"', '"')
            if c.startswith("file read") or not unsteady and ("dynamic-mesh?" in c or "implicit" in c or "time-step" in c):
                continue
            if "zones create ~a" in c:
                commands += [c.replace("~a", name) for name in surfaces]
            else:
                commands.append(c.replace("~a", "<delta_t>" if delta_t is None else "{:g}".format(delta_t)))
        if commands:
            out += ["; ---- {} ----".format(title)] + commands
    return "\n".join(out) + "\n"


def stop_iterating(case):
    '''End the steady iterations after the current block; Fluent then goes on and writes the case with this flow.'''
    open(os.path.join(setup_folder(case), STOP), "w").close()


def stop_requested(case):
    return os.path.exists(os.path.join(setup_folder(case), STOP))


def start(case, mesh):
    '''Run the journal in Fluent. The new case replaces the old one only when everything succeeded.'''
    s = case.pre_cfd
    folder = setup_folder(case)
    if runner.state(folder) == "running":
        raise RuntimeError("Fluent is already making this case")
    text, req = journal(case, mesh), request(case, mesh)    # before the old folder is removed
    if os.path.isdir(folder):
        shutil.rmtree(folder)                               # made by this function only
    os.makedirs(folder)
    with open(os.path.join(folder, "setup_fluent.jou"), "w") as f:
        f.write(text)
    with open(os.path.join(folder, "request.json"), "w") as f:
        json.dump(req, f, indent=2)
    cas = case.case_file()
    dat = cas.replace(".cas", ".dat", 1)
    script = "\n".join([
        "set -o pipefail", solvers.load_command("fluent", s["version"]) + " > /dev/null 2>&1",
        "fluent -r{} 3ddp -gu -t{} -i setup_fluent.jou || exit 1".format(solvers.fluent_release(s["version"]),
                                                                          int(s["cores"])),
        'grep -q "^{}" setup.log || exit 1'.format(DONE), "mv {} {} .. || exit 1".format(cas, dat),
        "cp request.json ../setup.json"])
    return runner.start(folder, script, "setup.log", {"kind": "fluent setup"})


def status(case, mesh=None):
    '''"none" | "running" | "failed" | "stopped" | "outdated" | "ok" | "unknown" (made, but the mesh is not read yet).'''
    folder = setup_folder(case)
    if runner.state(folder) == "running":
        return "running"
    cas = os.path.join(case.folders.pre_cfd, case.case_file())
    made = read_json(os.path.join(case.folders.pre_cfd, "setup.json"))
    exists = os.path.isfile(cas) and os.path.isfile(cas.replace(".cas", ".dat", 1))
    if not exists:
        last = runner.state(folder)
        return last if last in ("failed", "stopped") else "none"
    if made is None:
        return "outdated"
    if mesh is None:
        return "unknown"
    return "ok" if made == json.loads(json.dumps(request(case, mesh))) else "outdated"


def errors(log_text):
    '''The error messages of a Fluent log.'''
    out = []
    for line in log_text.splitlines():
        if re.match(r"\s*Error( at |:)", line) or "negative cell volume" in line.lower() or \
                "Floating point exception" in line:
            if line.strip() not in out:
                out.append(line.strip())
    return out
