'''A variable along the chord in a strip of the wing (Plot2d of CoCoNuT).'''
import numpy as np

from core import post

TITLE = "Section along the chord"
ABOUT = ("A variable against x, for the points in a strip around a spanwise position (fractions of the span), or "
         "the nearest row of points if the strip has none. "
         "{link:post-plot2d}")


def options(runs):
    first, last = post.steps(runs[0])
    return {"variable": ("Variable", post.variables(runs[0]), "pressure"),
            "component": ("Component", ["magnitude", "x", "y", "z"], "magnitude"),
            "position": ("Position y/b", (0.0, 1.0), 0.5), "width": ("Width of the strip /b", (0.005, 0.2), 0.02),
            "step": ("Time step", (first, last), last)}


def plot(runs, variable, component, position, width, step):
    from coconut.examples.post_processing.post_processing import Plot2d
    subsets, names = [], []
    for run in runs:
        parts = [run.subset(p, variable) for p in run.interface_of(variable)[1]]
        span = max(s.get_all_initial_coordinates()[:, 1].max() for s in parts)
        nearest = min(np.abs(s.get_all_initial_coordinates()[:, 1] / span - position).min() for s in parts)
        for s in parts:
            distance = np.abs(s.get_all_initial_coordinates()[:, 1] / span - position)
            mask = distance <= max(width / 2, nearest + 1e-6)
            if mask.any():
                s.select_points(mask)
                subsets.append(s)
                names.append("{} {}".format(run.label, post.surface(s.model_part_name)))
    scalar = variable == "pressure"
    figure = Plot2d(subsets, "initial_coordinates", variable, x_component="x", time_step=step, name=names,
                    y_component=None if scalar or component == "magnitude" else component)
    for line in figure.get_lines():
        line.set(linestyle="none", marker=".", markersize=4)
    figure.get_ax().set_title("y/b = {:g}".format(position))
    figure.get_ax().grid(alpha=0.3)
    figure.get_ax().legend(markerscale=2)
    return figure.get_figure()
