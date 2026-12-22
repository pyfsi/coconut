'''Animation of the wing surfaces in 3D (Animation3d of CoCoNuT), as a .gif file.'''
import os

from core import post

TITLE = "Animation (gif)"
ABOUT = "The FSI surfaces in time, coloured by a variable; saved in POST. Takes about a second per frame. {link:post-anim}"


def options(runs):
    return {"variable": ("Colour", post.variables(runs[0]), "displacement"),
            "component": ("Component", ["magnitude", "x", "y", "z"], "z"),
            "frames": ("Most frames", (2, 60), 20)}


def plot(runs, variable, component, frames):
    from coconut.examples.post_processing.post_processing import Animation3d
    run = runs[0]
    parts = run.interface_of(variable)[1]
    n = run.results.time_steps + 1
    figure = Animation3d([run.subset(p, variable) for p in parts], color_by=variable,
                         component=None if component == "magnitude" else component,
                         name=[post.surface(p) for p in parts],
                         func_animation_settings={"skip": max(0, -(-n // frames) - 1)})
    post.signed(figure)
    post.tidy3d(figure)
    folder = os.path.join(run.case.folders.post, run.name)
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, "animation_{}.gif".format(variable))
    figure.save(path)
    return path
