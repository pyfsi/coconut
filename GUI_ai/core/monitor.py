'''
monitor.py: reads the logs of a run while it is running (coconut.log, times.csv, CFD/fluent.log)

Each reader remembers where it stopped, so a long log is read only once.
'''
import os
import re

from core import stamp
from core.fluent_setup import ENDED, FORCES, errors

HEADER = re.compile(r"\s*iter\s+(continuity.*?)\s+time/iter")
ROW = re.compile(r"\s*(\d+)\s+((?:[-+\d.]+e[-+]\d+\s+)+)\d+:\d+:\d+")
MARK = re.compile(r"### timestep (\d+), iteration (\d+) ###")
FORCE = re.compile("^" + FORCES.format(r"(\w+)"))


class Reader:
    '''Passes new complete lines of a file to self.line().'''

    def __init__(self, path):
        self.path = path
        self.reset()

    def reset(self):
        self.at, self.rest = 0, b""

    def update(self):
        '''Read what was added; True if there was something new.'''
        try:
            size = os.path.getsize(self.path)
            if size < self.at:
                self.reset()                                # a new file with the same name
            if size == self.at:
                return False
            with open(self.path, "rb") as f:
                f.seek(self.at)
                data = f.read()
        except OSError:
            return False
        self.at += len(data)
        *lines, self.rest = (self.rest + data).split(b"\n")
        for line in lines:
            self.line(line.decode(errors="replace"))
        return True


class FluentLog(Reader):
    '''
    residuals: {equation: [values]} for all flow iterations, starts: [(index of the first iteration, time step,
    coupling iteration)], forces: {time step: {"drag": (pressure, viscous, total), "lift": ...}}. Time step 0 is the
    initial flow. A repeated coupling iteration starts a new block, also when Fluent does not print a new header.
    Every "solve iterate" prints the last iteration once more; it is counted once. ended: how the steady iterations of
    PRE ended (converged, stopped or maximum).
    '''

    def reset(self):
        super().reset()
        self.names, self.residuals, self.starts, self.forces, self.errors = [], {}, [], {}, []
        self.step, self.iteration, self.count, self.force, self.stage = 0, 0, 0, None, None
        self.number, self.ended = None, None                # Fluent's number of the last iteration

    def line(self, line):
        if line.startswith("### GUI stage: "):
            self.stage = line[15:].strip()
            return
        if line.startswith(ENDED):
            self.ended = line[len(ENDED):].strip()
            return
        m = MARK.search(line)
        if m:
            self.step, self.iteration = int(m.group(1)), int(m.group(2))
            if self.iteration:                              # iteration 0: the start of a time step, no solver call
                self.starts.append((self.count, self.step, self.iteration))
            return
        m = FORCE.match(line)
        if m:
            self.force = m.group(1)
            return
        if self.force and line.startswith("Net") and "(" not in line:
            v = [float(a) for a in line.split()[1:4]]
            self.forces.setdefault(self.step, {})[self.force] = tuple(v)
            self.force = None
            return
        m = HEADER.match(line)
        if m:
            self.names = m.group(1).split()
            return
        m = ROW.match(line)
        if m and self.names:
            values = [float(a) for a in m.group(2).split()]
            if len(values) == len(self.names) and m.group(1) != self.number:
                self.number = m.group(1)
                for n, v in zip(self.names, values):
                    self.residuals.setdefault(n, []).append(v)
                self.count += 1
            return
        for e in errors(line):
            if e not in self.errors:
                self.errors.append(e)


class CoconutLog(Reader):
    '''calls: [(time step, coupling iteration, norm 1, norm 2 or None)], one for every solver call.'''

    def reset(self):
        super().reset()
        self.lines, self.calls, self.errors, self.trace = [], [], [], False

    def line(self, line):
        self.lines.append(line)
        if re.match(r"(\w+\.)*\w*(Error|Exception)\b", line):
            self.errors.append(line.strip())

    def update(self):
        new = super().update()
        if new:
            self.calls = list(stamp.rows(self.lines))
        return new

    @property
    def step(self):
        return self.calls[-1][0] if self.calls else 0


def step_times(path):
    '''{time step: time (s) at which its last solver call ended}; step 0 is the start of the run.'''
    out = {}
    try:
        with open(path) as f:
            for line in f:
                v = line.strip().split(",")
                if len(v) == 3:
                    out[int(v[0])] = float(v[2])
    except (OSError, ValueError):
        pass
    return out


def progress(times, n_steps):
    '''(steps done, seconds per step or None, seconds left or None), from the last five steps.'''
    steps = sorted(times)
    done = steps[-1] if steps else 0
    first = [s for s in steps if s >= max(1, done - 5)]
    if len(first) < 2:
        return done, None, None
    per_step = (times[first[-1]] - times[first[0]]) / (first[-1] - first[0])
    return done, per_step, per_step * max(n_steps - done, 0)
