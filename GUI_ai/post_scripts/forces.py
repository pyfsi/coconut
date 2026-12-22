'''Drag and lift of the half wing against time, from the force reports in fluent.log.'''
import matplotlib.pyplot as plt

TITLE = "Drag and lift"
ABOUT = ("Forces on the FSI surfaces after every time step, from `CFD/fluent.log`; step 0 is the steady flow made in PRE. "
         "{link:fluent-loop}")


def options(runs):
    return {"part": ("Force", ["total", "pressure", "viscous"], "total")}


def plot(runs, part):
    index = {"pressure": 0, "viscous": 1, "total": 2}[part]
    figure, axes = plt.subplots(2, 1, sharex=True, figsize=(8, 6))
    for run in runs:
        forces, dt = run.fluent().forces, run.parameters["settings"]["delta_t"]
        for ax, name in zip(axes, ("lift", "drag")):
            steps = [n for n in sorted(forces) if name in forces[n]]
            ax.plot([n * dt for n in steps], [forces[n][name][index] for n in steps], marker=".", label=run.label)
            ax.set_ylabel("{} (N)".format(name))
            ax.grid(alpha=0.3)
    if not any(ax.get_lines() and len(ax.get_lines()[0].get_xdata()) for ax in axes):
        raise ValueError("No force reports in fluent.log")
    axes[0].legend()
    axes[1].set_xlabel("time (s)")
    return figure
