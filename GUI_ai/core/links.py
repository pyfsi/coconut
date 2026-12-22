'''
links.py: all links from the GUI to CoCoNuT files, and the help texts that use them

A link names a file and a text in it; the line number is looked up when the link is made, so it stays right when the
file changes (tests/test_core.py checks that every text is still found). The link opens the local file in the GUI
(source.py): this branch differs from the one on GitHub. "docs" is a page of the online documentation.
'''
import os
import re
from urllib.parse import urlencode

from core import paths

DOCS = "https://pyfsi.github.io/coconut/"
_F, _C, _S = "coupling_components/solver_wrappers/fluent/", "coupling_components/coupled_solvers/", "examples/"
# key: (label, file, text to look for, page of the online documentation)
LINKS = {
    "analysis": ("Analysis", "analysis.py", "class Analysis", None),
    "run": ("run_simulation.py", _S + "run_simulation.py", "coconut.Analysis", None),
    "fluent": ("Fluent wrapper", _F + "fluent.py", "class SolverWrapperFluent", "fluent.html"),
    "fluent-params": ("Fluent parameters", _F + "fluent.py", "# set parameters", "fluent.html#parameters"),
    "fluent-zones": ("zone names", _F + "fluent.py", "# get surface thread ID's", None),
    "fluent-case": ("Setting up a Fluent case", _F + "fluent.md", "## Setting up a new case",
                    "fluent.html#setting-up-a-new-case"),
    "fluent-save": ("saving", _F + "fluent.py", "def output_solution_step", None),
    "fluent-jou": ("fluent.jou", _F + "fluent.jou", "GENERAL SETTINGS", None),
    "fluent-dyn": ("dynamic mesh of the FSI surfaces", _F + "fluent.jou", "SETUP DYNAMIC MESH (FSI)", None),
    "fluent-loop": ("flow iterations", _F + "fluent.jou", "FSI LOOP", None),
    "fluent-end": ("end_of_timestep_commands", _F + "fluent.py", "|END_OF_TIMESTEP_COMMANDS|", "fluent.html#parameters"),
    "fluent-next": ("end of a time step in fluent.jou", _F + "fluent.jou", '(if (check_message "next")', None),
    "outputs": ("outputs.py (GUI)", "GUI_ai/core/outputs.py", "def timestep_commands", None),
    "post-planes": ("planes.py (GUI)", "GUI_ai/post_scripts/planes.py", "def plot", None),
    "fluent-udf": ("move_nodes", _F + "fluent.c", "DEFINE_GRID_MOTION(move_nodes", None),
    "fluent-traction": ("store_pressure_traction", _F + "fluent.c", "DEFINE_ON_DEMAND(store_pressure_traction)", None),
    "single": ("test_single_solver", _C + "test_single_solver.py", "class CoupledSolverTestSingleSolver",
               "coupled_solvers.html#test-single-solver"),
    "single-input": ("imposed input", _C + "test_single_solver.py", "def solve_solution_step", None),
    "dummy": ("dummy_solver.py example", _S + "test_single_solver/dummy_solver.py", "This is an example",
              "coupled_solvers.html#dummy-solver"),
    "coupled": ("CoupledSolver", _C + "coupled_solver.py", "class CoupledSolver", "coupled_solvers.html"),
    "coupled-save": ("saving results", _C + "coupled_solver.py", "# output save results",
                     "coupled_solvers.html#save-results"),
    "iqni": ("IQN-I", _C + "iqni.py", "class CoupledSolverIQNI", "coupled_solvers.html#iqni"),
    "oneway": ("one_way", _C + "one_way.py", "class CoupledSolverOneWay", "coupled_solvers.html#one-way"),
    "abaqus": ("Abaqus wrapper", "coupling_components/solver_wrappers/abaqus/abaqus.py", "class SolverWrapperAbaqus",
               "abaqus.html"),
    "abaqus-case": ("Setting up an Abaqus case", "coupling_components/solver_wrappers/abaqus/abaqus.md",
                    "## Setting up a case", "abaqus.html#setting-up-a-case-abaqus-input-file-inp"),
    "messages": ("CocoMessages", "tools.py", "class CocoMessages", None),
    "modules": ("solver_modules.py", "solver_modules.py", "solver_load_cmd_dict", None),
    "post": ("PostProcess", _S + "post_processing/post_processing.py", "class PostProcess", "post_processing.html"),
    "post-plot3d": ("Plot3d", _S + "post_processing/post_processing.py", "class Plot3d", None),
    "post-plot2d": ("Plot2d", _S + "post_processing/post_processing.py", "class Plot2d(", None),
    "post-time": ("TimeEvolution", _S + "post_processing/post_processing.py", "class TimeEvolution", None),
    "post-anim": ("Animation3d", _S + "post_processing/post_processing.py", "class Animation3d", None),
    "post-residuals": ("plot_residuals.py", _S + "post_processing/plot_residuals.py", "import", None),
    "tube": ("tube example (Fluent)", _S + "tube/setup_files/fluent3d/case.jou", "define dynamic-mesh", None),
    "tube-json": ("tube example, parameters.json", _S + "tube/fluent3d_abaqus3d/parameters.json", "coupled_solver", None),
}


def line_of(key):
    '''Line number (from 1) of the text of a link; None if the file or the text is not there.'''
    _, file, text, _ = LINKS[key]
    try:
        with open(os.path.join(paths.REPO, file), errors="replace") as f:
            for i, line in enumerate(f, 1):
                if text in line:
                    return i
    except OSError:
        pass
    return None


def url(key):
    return "source?" + urlencode({"file": LINKS[key][1], "line": line_of(key) or 1})


def markdown(key):
    '''Markdown link to the local file, followed by the online documentation if there is a page.'''
    label, _, _, docs = LINKS[key]
    out = '<a href="{}" target="_blank">{}</a>'.format(url(key), label)
    if docs:
        out += ' (<a href="{}" target="_blank">docs</a>)'.format(DOCS + docs)
    return out


def expand(text):
    '''Replaces every {link:key} in a text by the link.'''
    return re.sub(r"\{link:([\w-]+)\}", lambda m: markdown(m.group(1)), text)


def help_text(name):
    with open(os.path.join(paths.GUI, "help", name + ".md")) as f:
        return expand(f.read())


def source(file):
    '''Text of a source file of the repository, for source.py. Other, hidden and case files are refused.'''
    root = os.path.realpath(paths.REPO)
    name = os.path.relpath(os.path.realpath(os.path.join(root, file or "")), root)
    parts = name.split(os.sep)
    if parts[0] == "cases" or any(p.startswith(".") for p in parts) or os.path.splitext(name)[1] not in (
            ".py", ".md", ".jou", ".c", ".json", ".sh", ".f") or not os.path.isfile(os.path.join(root, name)):
        raise ValueError("Not a source file of CoCoNuT: {}".format(file))
    with open(os.path.join(root, name), errors="replace") as f:
        return name, f.read()
