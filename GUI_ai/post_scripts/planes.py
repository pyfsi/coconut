'''The flow on an output plane (chosen in PRE - CFD, step 4), from the files Fluent wrote during the run.'''
import os

import numpy as np

from core import outputs
from core.case import read_json

TITLE = "Flow on a plane"
ABOUT = ("Filled contours of a quantity on an output plane at a written time step, with arrows of the velocity in the "
         "plane; one picture per selected run, on the same colour scale. The planes, quantities and interval are chosen "
         "in PRE \u2013 CFD, step 4; the files are in CFD/planes/ of the run. {link:post-planes} \u00b7 {link:outputs}")
ARROWS = {"Arrows: velocity in the plane": True, "No arrows": False}


def _files(run):
    return outputs.files(os.path.join(run.folder, "CFD"))


def _settings(run):
    '''The PRE settings (rho, V) of the Fluent case of the run, as copied to SIM0.'''
    return read_json(os.path.join(run.folder, "CFD", "copied.json"), {}).get("settings") or run.case.pre_cfd


def _wing(run):
    '''(low, high) of the FSI surfaces, from the results of CoCoNuT; None if they cannot be read.'''
    try:
        parts = run.interface_of("displacement")[1]
        points = np.vstack([run.subset(p, "displacement").get_all_initial_coordinates() for p in parts])
        return points.min(axis=0), points.max(axis=0)
    except Exception:  # noqa: BLE001
        return None


def options(runs):
    found = _files(runs[0])
    if not found:
        raise ValueError("{} has no plane data (CFD/planes/): choose output planes in PRE \u2013 CFD, step 4, make the "
                         "case again and copy it to SIM0 before the launch".format(runs[0].name))
    plane = next(iter(found))
    choices = outputs.options(outputs.read(next(iter(found[plane].values()))), _settings(runs[0]))
    steps = sorted({s for p in found.values() for s in p})
    quantity = next((v for v in choices.values() if v == outputs.CP), next(iter(choices.values())))
    return {"plane": ("Plane", list(found), plane), "quantity": ("Quantity", choices, quantity),
            "step": ("Time step (written ones)", steps, steps[-1]),
            "view": ("View", list(outputs.VIEWS), "Around the wing"), "arrows": ("Arrows", ARROWS, True)}


def plot(runs, plane, quantity, step, view, arrows):
    datasets, titles = [], []
    for run in runs:
        found = _files(run).get(plane)
        if not found:
            raise ValueError("{} has no files of the plane {}".format(run.name, plane))
        k = outputs.nearest(list(found), int(step))
        data = outputs.PlaneData(found[k])
        if quantity not in data.data and not (quantity == outputs.CP and "pressure" in data.data):
            raise ValueError("{} was not written in {}".format(quantity, run.name))
        dt = run.parameters.get("settings", {}).get("delta_t")
        titles.append("{}: {}, time step {}{}".format(run.label, plane, k, ", t = {:.4g} s".format(k * dt) if dt else ""))
        datasets.append(data)
    return outputs.picture(datasets, quantity, _settings(runs[0]), arrows, titles, view, _wing(runs[0]))
