'''A variable in one point against time (TimeEvolution of CoCoNuT).'''
import numpy as np

from core import post

TITLE = "Point in time"
ABOUT = ("A variable in the point nearest to a chosen position, for all selected runs. The default is the trailing edge at "
         "the tip. {link:post-time}")


def _extents(run):
    points = np.vstack([run.subset(p, "displacement").get_all_initial_coordinates()
                        for p in run.interface_of("displacement")[1]])
    return points.min(axis=0), points.max(axis=0)


def options(runs):
    low, high = _extents(runs[0])
    return {"variable": ("Variable", post.variables(runs[0]), "displacement"),
            "component": ("Component", ["magnitude", "x", "y", "z"], "z"),
            "x": ("x (m)", (float(low[0]), float(high[0])), float(high[0])),
            "y": ("y (m)", (float(low[1]), float(high[1])), float(high[1])),
            "z": ("z (m)", (float(low[2]), float(high[2])), 0.5 * float(low[2] + high[2]))}


def plot(runs, variable, component, x, y, z):
    from coconut.examples.post_processing.post_processing import TimeEvolution
    subsets, names = [], []
    for run in runs:
        parts = [run.subset(p, variable) for p in run.interface_of(variable)[1]]
        distance = [np.linalg.norm(s.get_all_initial_coordinates() - [x, y, z], axis=1) for s in parts]
        best = int(np.argmin([d.min() for d in distance]))
        s = parts[best]
        mask = np.zeros(len(distance[best]), bool)
        mask[np.argmin(distance[best])] = True
        s.select_points(mask)
        subsets.append(s)
        names.append("{} {}".format(run.label, post.surface(s.model_part_name)))
    scalar = variable == "pressure"
    figure = TimeEvolution(subsets, variable, name=names,
                           component=None if scalar or component == "magnitude" else component)
    figure.get_ax().set_xlabel("time (s)")
    figure.get_ax().grid(alpha=0.3)
    figure.get_ax().legend()
    return figure.get_figure()
