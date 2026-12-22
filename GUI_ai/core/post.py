'''
post.py: results of the runs, and the plot scripts in post_scripts/

A plot script is one Python file with
  TITLE, ABOUT                    texts for the GUI
  options(runs) -> {name: spec}   its inputs, for the selected runs (list of Run). spec is (label, choices, default)
                                  with a list (or {label: value}) of choices, or (label, (low, high), default) for a number
  plot(runs, **options)           returns a matplotlib figure, or the path of a file it wrote (such as a .gif)
Scripts are run one at a time (matplotlib's pyplot, used by CoCoNuT's classes, is not made for threads).
'''
import glob
import importlib.util
import os
import re
import sys
import threading

import matplotlib
import matplotlib.pyplot as plt
import matplotlib.ticker

from core import monitor, paths, runner
from core.case import read_json

matplotlib.use("Agg")
if os.path.dirname(paths.REPO) not in sys.path:
    sys.path.insert(0, os.path.dirname(paths.REPO))         # import coconut
SCRIPTS = os.path.join(paths.GUI, "post_scripts")
LOCK = threading.Lock()


class Run:
    '''A run folder; the results file is read when it is needed first.'''

    def __init__(self, case, name):
        self.case, self.name, self.folder = case, name, case.folders.run(name)
        self.parameters = read_json(os.path.join(self.folder, "parameters.json"), {})
        self._post = None

    @property
    def label(self):
        return self.name[4:]

    def results_file(self):
        files = glob.glob(os.path.join(self.folder, "*_results.pickle"))
        return max(files, key=os.path.getmtime) if files else None

    @property
    def results(self):
        '''CoCoNuT's PostProcess object.'''
        if self._post is None:
            if self.results_file() is None:
                raise FileNotFoundError("{} has no results file yet (*_results.pickle)".format(self.name))
            from coconut.examples.post_processing.post_processing import PostProcess
            self._post = PostProcess(self.results_file())
        return self._post

    def fluent(self):
        log = monitor.FluentLog(os.path.join(self.folder, "CFD", "fluent.log"))
        log.update()
        return log

    def interface_of(self, variable):
        '''(interface, model part names) that hold a variable.'''
        for name, interface in zip(self.results.interface_names, self.results.interfaces):
            parts = [p["model_part"] for p in interface.parameters if variable in p["variables"]]
            if parts:
                return name, parts
        raise ValueError("{} is not in the results of {}".format(variable, self.name))

    def subset(self, model_part, variable):
        return self.results.add_subset(interface=self.interface_of(variable)[0], model_part=model_part)

    def state(self):
        return runner.state(self.folder)


def variables(run):
    return [v for i in run.results.interfaces for v in dict.fromkeys(v for p in i.parameters for v in p["variables"])]


def steps(run):
    return run.results.time_step_start, run.results.time_step_start + run.results.time_steps


def surface(model_part):
    return re.sub(r"_(nodes|faces|load_points)$", "", model_part)


def signed(figure, step=None):
    '''
    Show scalars with their sign in a Plot3d or Animation3d: CoCoNuT colours by the norm, so suction looks like
    pressure. With a step, the colours cover the range of that step only instead of the whole run.
    '''
    for s in figure.subsets:
        if figure.color_by == "pressure":
            s["color"] = s["subset"].get_values("pressure")[..., 0]
            s["color_limits"] = [s["color"].min(), s["color"].max()]
        if step is not None:
            now = s["color"][step - s["subset"].get_steps_selection()[0]]
            s["color_limits"] = [now.min(), now.max()]
            s["scatter"].set_array(now)
    figure.update_color_limits()


def tidy3d(figure):
    ax = figure.get_ax()
    ax.view_init(25, -125)
    ax.locator_params(nbins=4)
    ax.zaxis.set_major_locator(matplotlib.ticker.MaxNLocator(2))


def scripts():
    '''{file name: module} of the plot scripts; a script that cannot be imported gives its error instead.'''
    out = {}
    for path in sorted(glob.glob(os.path.join(SCRIPTS, "*.py"))):
        name = os.path.splitext(os.path.basename(path))[0]
        spec = importlib.util.spec_from_file_location("post_scripts_" + name, path)
        module = importlib.util.module_from_spec(spec)
        try:
            spec.loader.exec_module(module)
            module.TITLE, module.ABOUT, module.options, module.plot
            out[name] = module
        except Exception as e:  # noqa: BLE001
            out[name] = e
    return out


def draw(module, runs, options, save_as=None):
    '''Run a script; returns the path of the picture (save_as is used without its extension).'''
    with LOCK:
        before = set(plt.get_fignums())
        try:
            result = module.plot(runs, **options)
            if isinstance(result, str):
                return result
            path = save_as + ".png"
            os.makedirs(os.path.dirname(path), exist_ok=True)
            result.savefig(path, dpi=150, bbox_inches="tight")
            return path
        finally:
            for n in set(plt.get_fignums()) - before:
                plt.close(n)
