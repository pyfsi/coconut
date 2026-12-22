'''post.py: POST: summary of the runs, and the plot scripts in post_scripts/'''
import os

import panel as pn

from core import links, post
from ui.common import alert, explanation, heading, md


class PostStep:
    title = "POST"
    intro = "Results of the runs, with CoCoNuT's post-processing."

    def __init__(self, app):
        self.app = app
        self.load()

    def load(self):
        self.selected, self.script, self.loaded = None, None, {}

    def poll(self):
        pass

    def view(self):
        runs = self.app.case.folders.runs()
        if not runs:
            return [alert("No runs yet: launch one in SIM.")]
        self.scripts = post.scripts()
        broken = ["`{}.py`: {!r}".format(n, m) for n, m in self.scripts.items() if isinstance(m, Exception)]
        titles = {m.TITLE: n for n, m in self.scripts.items() if not isinstance(m, Exception)}
        if self.script not in titles.values():
            self.script = "surface" if "surface" in titles.values() else next(iter(titles.values()))
        chosen = [r for r in self.selected or [] if r in runs] or runs[:1]
        self.runs = pn.widgets.MultiChoice(name="Runs (the first one counts for plots of one run)", options=runs, value=chosen)
        self.kind = pn.widgets.Select(name="Plot", options=titles, value=self.script)
        self.runs.param.watch(lambda e: self.read(), "value")
        self.kind.param.watch(lambda e: self.read(), "value")
        self.summary = pn.pane.HTML("", sizing_mode="stretch_width")
        self.inputs = pn.Column(sizing_mode="stretch_width")
        self.about = md("")
        self.draw_btn = pn.widgets.Button(name="Draw", button_type="success", width=120, sizing_mode="fixed")
        self.draw_btn.on_click(lambda e: self.draw())
        self.message = md("", align="center")
        self.picture = pn.Column(sizing_mode="stretch_width")
        self.read()
        return ([alert("Plot scripts that cannot be used:  \n" + "  \n".join(broken), "warning")] if broken else []) + [
            pn.Row(self.runs, self.kind, sizing_mode="stretch_width"), self.about, self.inputs,
            pn.Row(self.draw_btn, self.message, sizing_mode="stretch_width"), self.picture, heading("Summary"),
            self.summary, explanation("post", "How it works, adding plots, and CoCoNuT files")]

    def read(self):
        '''Read the results of the selected runs in the background, then show the inputs of the plot.'''
        self.selected, self.script = list(self.runs.value), self.kind.value
        case, names, module = self.app.case, self.selected, self.scripts[self.script]
        self.inputs.objects = []
        self.about.show(links.expand(module.ABOUT))
        if not names:
            self.message.show("Choose a run.")
            return
        self.draw_btn.disabled = True
        self.message.show("Reading the results ...")

        def job():
            runs, texts = [], []
            for n in names:
                run = self.loaded.get(n)
                stamp = run.results_file() and os.path.getmtime(run.results_file()) if run else None
                if run is None or stamp != run.stamp:
                    run = post.Run(case, n)
                    run.stamp = run.results_file() and os.path.getmtime(run.results_file())
                runs.append(run)
                try:
                    texts.append("{}\n{!r}\n{}".format(n, run.results, run.results.get_summary()))
                except FileNotFoundError as e:
                    texts.append(str(e))
            try:
                return runs, texts, module.options(runs), None
            except Exception as e:  # noqa: BLE001
                return runs, texts, None, e

        def done(result, error):
            if (names, module) != (self.selected, self.scripts.get(self.script)):
                return                                      # another choice was made in the meantime
            if error:
                self.message.show("\u2716 {}".format(error))
                return
            runs, texts, options, problem = result
            self.objects, self.loaded = runs, {r.name: r for r in runs}
            self.summary.object = "<pre style='font-size:12px'>{}</pre>".format("\n\n".join(texts).replace("<", "&lt;"))
            self.message.show("\u2716 {}".format(problem) if problem else "")
            if not problem:
                self.show_inputs(options)
                self.draw()
        self.app.run_background(job, done)

    def show_inputs(self, options):
        self.widgets = {}
        for name, (label, choices, default) in options.items():
            if isinstance(choices, (list, dict)):
                w = pn.widgets.Select(name=label, options=choices, value=default)
            elif isinstance(default, int):
                w = pn.widgets.IntSlider(name=label, start=choices[0], end=max(choices[1], choices[0] + 1), value=default)
            else:
                low, high = choices
                high = high if high > low else low + 1e-9
                w = pn.widgets.FloatSlider(name=label, start=low, end=high, value=default, step=(high - low) / 200,
                                           format="0.0000")
            self.widgets[name] = w
        self.inputs.objects = [pn.Row(*self.widgets.values(), sizing_mode="stretch_width")] if self.widgets else []

    def draw(self):
        module, runs = self.scripts[self.script], self.objects
        options = {k: w.value for k, w in self.widgets.items()}
        path = os.path.join(self.app.case.folders.post, runs[0].name, self.script)
        self.draw_btn.disabled = True
        self.message.show("Drawing ...")

        def done(file, error):
            self.draw_btn.disabled = False
            if error:
                self.message.show("\u2716 {}: {}".format(type(error).__name__, error))
                self.picture.objects = []
                return
            self.message.show("Saved as `{}`".format(os.path.relpath(file, self.app.case.folders.root)))
            pane = pn.pane.GIF if file.endswith(".gif") else pn.pane.PNG
            with open(file, "rb") as f:                     # the contents: the same file name is used again
                self.picture.objects = [pane(f.read(), sizing_mode="scale_width", max_width=1000)]
        self.app.run_background(lambda: post.draw(module, runs, options, path), done)
