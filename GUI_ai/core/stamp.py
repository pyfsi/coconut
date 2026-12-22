'''
stamp.py: passes the output of CoCoNuT on and writes the time of every solver call to a file (used by core/sim.py)

    python run_simulation.py | python stamp.py times.csv

Rows of the file: time step, coupling iteration, time (s since 1970). CoCoNuT prints one line per solver call:
"<time step> <norm x> <norm y>" for a single solver, "Time step <n>" and "<iteration> <norm residual>" for FSI.
'''
import re
import sys
import time

STEP = re.compile(r"\s*Time step (\d+)\s*$")
ROW = re.compile(r"\s*(\d+)\s+([-+\d.]+e[-+]\d+|nan|inf)(?:\s+([-+\d.]+e[-+]\d+|nan|inf))?\s*$")


def rows(lines):
    '''(time step, iteration, first norm, second norm or None) of every solver call.'''
    step = None
    for line in lines:
        m = STEP.match(line)
        if m:
            step = int(m.group(1))
            continue
        m = ROW.match(line)
        if m and m.group(3) is not None:
            yield int(m.group(1)), 1, float(m.group(2)), float(m.group(3))
        elif m and step is not None:
            yield step, int(m.group(1)), float(m.group(2)), None


def main(path):
    with open(path, "w") as out:
        def lines():
            for line in sys.stdin:
                sys.stdout.write(line)
                sys.stdout.flush()
                yield line
        out.write("0,0,{:.3f}\n".format(time.time()))
        for step, iteration, _, _ in rows(lines()):
            out.write("{},{},{:.3f}\n".format(step, iteration, time.time()))
            out.flush()


if __name__ == "__main__":
    main(sys.argv[1])
