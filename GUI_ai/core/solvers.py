'''
solvers.py: solver versions known to CoCoNuT, and how to start them

Taken from CoCoNuT itself (the wrapper modules and solver_modules.py), so the GUI offers what CoCoNuT can run.
'''
import glob
import importlib.util
import os
import re

from core import paths

WRAPPERS = os.path.join(paths.REPO, "coupling_components", "solver_wrappers")


def versions(solver):
    '''Versions of a solver wrapper ("fluent" or "abaqus"), newest first.'''
    files = glob.glob(os.path.join(WRAPPERS, solver, "v*.py"))
    return sorted((os.path.splitext(os.path.basename(f))[0] for f in files), reverse=True)


def load_command(solver, version):
    '''The module command of solver_modules.py for this machine, or None if it has none.'''
    spec = importlib.util.spec_from_file_location("coconut_solver_modules", os.path.join(paths.REPO,
                                                                                         "solver_modules.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.solver_load_cmd_dict.get(module.machine_name, {}).get("{}.{}".format(solver, version))


def fluent_release(version):
    '''Fluent's internal version, e.g. 25.2.0 for v2025R2 (version_bis of the wrapper).'''
    with open(os.path.join(WRAPPERS, "fluent", version + ".py")) as f:
        return re.search(r"version_bis = '([\d.]+)'", f.read()).group(1)
