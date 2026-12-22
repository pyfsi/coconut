'''
runner.py: runs a job (Fluent set-up, CoCoNuT simulation) independently of the GUI

The job runs in its own session, writes its output to a log file and its exit code to exit_code, so it goes on when
the browser or the GUI is closed, and a new GUI finds it again through run.json (pid and start time). X is not passed
on: Fluent does not need it with -gu, and the run would end with the X connection.
'''
import glob
import os
import shutil
import signal
import socket
import subprocess
import time
from getpass import getuser

import psutil

from core.case import read_json, write_json

RUN = "run.json"
EXIT = "exit_code"
_STARTED = {}                               # Popen objects of this GUI: polled, so finished jobs leave no zombie


def start(folder, script, log, info=None):
    '''Run a bash script in folder; stdout and stderr go to log. Returns the contents of run.json.'''
    if state(folder) == "running":
        raise RuntimeError("A job is already running in " + folder)
    for name in (EXIT, "stopped"):
        if os.path.exists(os.path.join(folder, name)):
            os.remove(os.path.join(folder, name))
    env = {k: v for k, v in os.environ.items() if k not in ("DISPLAY", "XAUTHORITY", "MPLBACKEND")}
    env["MPLBACKEND"] = "Agg"
    with open(os.path.join(folder, log), "w") as out:
        p = subprocess.Popen(["bash", "-c", "( {}\n); echo $? > {}".format(script, EXIT)], cwd=folder, stdout=out,
                             stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, start_new_session=True, env=env)
    _STARTED[p.pid] = p
    data = dict(info or {}, pid=p.pid, created=psutil.Process(p.pid).create_time(), host=socket.gethostname(),
                started=time.time(), log=log)
    write_json(os.path.join(folder, RUN), data)
    return data


def _process(folder):
    data = read_json(os.path.join(folder, RUN))
    if not data or data.get("host") != socket.gethostname():
        return None
    if data["pid"] in _STARTED:
        _STARTED[data["pid"]].poll()
    try:
        p = psutil.Process(data["pid"])
        if abs(p.create_time() - data["created"]) < 1.0 and p.status() != psutil.STATUS_ZOMBIE:
            return p
    except psutil.Error:
        pass
    return None


def state(folder):
    '''"none" | "running" | "finished" | "failed" | "stopped" | "unknown" (runs on another machine).'''
    data = read_json(os.path.join(folder, RUN))
    if not data:
        return "none"
    if os.path.exists(os.path.join(folder, "stopped")):
        return "stopped"
    try:
        with open(os.path.join(folder, EXIT)) as f:
            return "finished" if f.read().strip() == "0" else "failed"
    except OSError:
        pass
    if data.get("host") != socket.gethostname():
        return "unknown"
    return "running" if _process(folder) else "failed"


def processes(folder):
    '''The processes of the job: its session, all descendants, and their descendants.'''
    top = _process(folder)
    if top is None:
        return []
    found = {top.pid: top}
    for p in psutil.process_iter():
        try:
            if os.getsid(p.pid) == top.pid:
                found[p.pid] = p
        except OSError:
            pass
    for p in list(found.values()):
        try:
            found.update({c.pid: c for c in p.children(recursive=True)})
        except psutil.Error:
            pass
    return list(found.values())


def stop(folder):
    '''Stop the job at once, with all its solver processes. Returns the number of processes stopped.'''
    jobs = processes(folder)
    if not jobs:
        return 0
    open(os.path.join(folder, "stopped"), "w").close()
    left = jobs
    for sig in (signal.SIGTERM, signal.SIGKILL):
        for p in left:
            try:
                p.send_signal(sig)
            except psutil.Error:
                pass
        _, left = psutil.wait_procs(left, timeout=5)
        if not left:
            break
    for p in jobs:                          # CoCoNuT's temporary folder; a stop skips its own clean-up
        for d in glob.glob(os.path.join(os.environ.get("TMPDIR", "/tmp"),
                                        "coconut_{}_{}_fluent".format(getuser(), p.pid))):
            shutil.rmtree(d, ignore_errors=True)
    log = (read_json(os.path.join(folder, RUN)) or {}).get("log")
    if log:                                 # a solver that is stopped can print errors, as if it crashed
        with open(os.path.join(folder, log), "a") as f:
            f.write("\n### Stopped from the GUI. Error messages just above come from stopping the solver.\n")
    return len(jobs) - len(left)


def elapsed(folder):
    data = read_json(os.path.join(folder, RUN))
    if not data:
        return None
    end = time.time()
    if os.path.exists(os.path.join(folder, EXIT)):
        end = os.path.getmtime(os.path.join(folder, EXIT))
    return end - data["started"]


def tail(path, lines=200, size=60000):
    '''The last lines of a log.'''
    try:
        with open(path, "rb") as f:
            f.seek(0, 2)
            f.seek(max(0, f.tell() - size))
            text = f.read().decode(errors="replace")
    except OSError:
        return ""
    return "\n".join(text.splitlines()[-lines:])
