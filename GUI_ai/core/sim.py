'''
sim.py: SIM0 and the runs: copy the PRE results to SIM0, launch a copy of SIM0, list the runs

SIM0 is never run in. A launch copies it to SIM_<description> and runs CoCoNuT there (core/runner.py), so it can be
started again and again.
'''
import os
import shlex
import shutil
import sys
import time

from core import msh, paths, runner
from core.case import read_json, write_json

COPIED = "copied.json"                      # in SIM0/CFD: what was copied from PRE
LOG = "coconut.log"
TIMES = "times.csv"
MAX_WAIT = 1e4                              # s per solver call: max_wait_time of CocoMessages in coconut/tools.py


def cfd_files(case):
    cas = case.case_file()
    return [cas, cas.replace(".cas", ".dat", 1)]


def copy_state(case):
    '''"none" | "ok" | "outdated" (PRE was made again) | "changed" (SIM0 was changed by hand).'''
    folder = case.folders.sim0_cfd
    files = [os.path.join(folder, f) for f in cfd_files(case)]
    if not all(os.path.isfile(f) for f in files):
        return "none"
    info = read_json(os.path.join(folder, COPIED))
    if info is None or info["files"] != {os.path.basename(f): msh.stamp(f) for f in files}:
        return "changed"
    return "ok" if info["setup"] == read_json(os.path.join(case.folders.pre_cfd, "setup.json")) else "outdated"


def copy_cfd(case, overwrite=False):
    '''Copy the Fluent case and data file from PRE to SIM0. A SIM0 changed by hand needs overwrite=True.'''
    if copy_state(case) == "changed" and not overwrite:
        raise RuntimeError("The Fluent files in SIM0 were changed by hand")
    setup = read_json(os.path.join(case.folders.pre_cfd, "setup.json"))
    if setup is None:
        raise RuntimeError("PRE has no finished Fluent case")
    os.makedirs(case.folders.sim0_cfd, exist_ok=True)
    stamps = {}
    for f in cfd_files(case):
        target = os.path.join(case.folders.sim0_cfd, f)
        shutil.copy2(os.path.join(case.folders.pre_cfd, f), target + ".tmp")
        os.replace(target + ".tmp", target)
        stamps[f] = msh.stamp(target)
    write_json(os.path.join(case.folders.sim0_cfd, COPIED),
               {"files": stamps, "setup": setup, "settings": setup["settings"]})


def add_run_script(case):
    '''run_simulation.py of the CoCoNuT examples, if SIM0 has none.'''
    target = os.path.join(case.folders.sim0, "run_simulation.py")
    if not os.path.exists(target):
        shutil.copyfile(os.path.join(paths.REPO, "examples", "run_simulation.py"), target)


def size(folder):
    '''Size (bytes) of all files in a folder.'''
    return sum(os.path.getsize(os.path.join(d, f)) for d, _, files in os.walk(folder) for f in files
               if os.path.exists(os.path.join(d, f)))


def launch(case, description):
    '''Copy SIM0 to SIM_<description> and start CoCoNuT in it. Returns the name of the run.'''
    if not paths.valid_name(description):
        raise ValueError("Description: use letters, digits, _ - and . only")
    name = "SIM_" + description
    folder = case.folders.run(name)
    if os.path.exists(folder):
        raise FileExistsError("{} already exists; choose another description".format(name))
    add_run_script(case)
    shutil.copytree(case.folders.sim0, folder)
    python = shlex.quote(sys.executable)
    script = "\n".join([
        "set -o pipefail",
        "export PYTHONPATH={}:$PYTHONPATH".format(shlex.quote(os.path.dirname(paths.REPO))),
        "{} -u run_simulation.py 2>&1 | {} -u {} {}".format(
            python, python, shlex.quote(os.path.join(paths.GUI, "core", "stamp.py")), TIMES)])
    runner.start(folder, script, LOG, {"kind": "simulation", "launched": time.strftime("%Y-%m-%d %H:%M:%S")})
    return name
