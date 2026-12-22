'''Surfaces of the wing in 3D, coloured by a variable (Plot3d of CoCoNuT).'''
from core import post

TITLE = "Surface in 3D"
ABOUT = "The FSI surfaces at one time step, coloured by a variable. {link:post-plot3d}"


def options(runs):
    first, last = post.steps(runs[0])
    return {"variable": ("Colour", post.variables(runs[0]), "pressure"),
            "component": ("Component", ["magnitude", "x", "y", "z"], "magnitude"),
            "step": ("Time step", (first, last), last)}


def plot(runs, variable, component, step):
    from coconut.examples.post_processing.post_processing import Plot3d
    run = runs[0]
    parts = run.interface_of(variable)[1]
    figure = Plot3d([run.subset(p, variable) for p in parts], color_by=variable, time_step=step,
                    component=None if component == "magnitude" else component, name=[post.surface(p) for p in parts])
    post.signed(figure, step)
    post.tidy3d(figure)
    figure.get_ax().set_title(run.label)
    return figure.get_figure()
