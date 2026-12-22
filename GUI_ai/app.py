'''
app.py: CoCoNuT AWEsim GUI (Panel, in the browser). Start it with GUI_ai/run_gui.sh.

The left column selects the case, the type of problem and the step (PRE, SIM, POST); the green row the discipline (CFD,
CSM, Coupling), with a quote of the day and Undo / Redo. The app holds what is being edited in memory: the case
(case.json), the simulation settings (SIM0/parameters.json) and the imposed motion (SIM0/dummy_solver.py). "Save" writes
them; Undo and Redo go through every edit since the case was opened.
Pages: ui/pre_cfd.py, ui/pre_csm.py, ui/sim.py, ui/post.py. See PLAN.md and README.md.
'''
import copy
import html
import json
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import panel as pn
from panel.models.mathjax import MathJax

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import dummy, fluent_setup, msh, paths, runner, sim  # noqa: E402
from core import parameters as P  # noqa: E402
from core.case import PROBLEMS, Case, proposal  # noqa: E402
from ui import quotes  # noqa: E402
from ui.common import GREEN, MARKS, alert, md  # noqa: E402
from ui.post import PostStep  # noqa: E402
from ui.pre_cfd import PreCfd  # noqa: E402
from ui.pre_csm import PreCsm  # noqa: E402
from ui.sim import SimStep  # noqa: E402

MathJax.__javascript__ = []         # no copy from the internet: Bokeh serves its own MathJax
pn.extension("mathjax", notifications=True, sizing_mode="stretch_width")
STEPS = ["PRE", "SIM", "POST"]
MARKS_EVERY = 2                     # polls (1 s each): the marks of the steps follow runs that start or end on their own
LOGO = os.path.join(paths.REPO, "docs", "logo.png")
FAVICON = os.path.join(paths.REPO, "docs", "favicon.ico")
TITLE = "CoCoNuT AWEsim"
HEADER_CSS = """
#header .app-header a.title { display: none; }                /* the title is drawn by name() below */
#header { height: auto; min-height: 44px; }
"""


def name():
    return pn.pane.HTML(
        '<a href="./app" style="color:white;text-decoration:none;white-space:nowrap;font-size:26px;font-weight:500">'
        'CoCoNuT<span style="font-size:15px;font-weight:400;margin-left:7px;opacity:0.95">AWEsim</span></a>',
        margin=(0, 18, 0, 6), sizing_mode="fixed", width=200, align="center")


class App:

    def __init__(self):
        self.case, self.params, self.motion, self.saved = None, None, {}, None
        self.params_error, self.motion_error, self.mesh_error = None, None, None
        self.motion_own, self.motion_classes, self.reading = True, [], None
        self.jobs, self.executor = [], ThreadPoolExecutor(max_workers=2)
        self.loading, self.step_labels, self.filled, self.ticks = False, None, False, 0
        self.history, self.future, self.snap = [], [], None  # undo / redo: earlier and undone states

        self.case_select = pn.widgets.Select(name="Case", options=paths.list_cases())
        self.problem_select = pn.widgets.Select(name="Type of problem", options={v: k for k, v in PROBLEMS.items()})
        self.save_btn = pn.widgets.Button(name="Save", button_type="success")
        self.reload_btn = pn.widgets.Button(name="Reload", button_type="light")
        self.status = pn.pane.Markdown("", sizing_mode="stretch_width")
        self.step_select = pn.widgets.RadioBoxGroup(options=STEPS, value="PRE")
        self.new_name = pn.widgets.TextInput(name="Name", placeholder="e.g. my_wing")
        self.create_btn = pn.widgets.Button(name="Create case", button_type="success")
        self.discipline_select = pn.widgets.RadioButtonGroup(options=["CFD"], value="CFD", button_type="default",
                                                             width=110, sizing_mode="fixed", align="center",
                                                             margin=(0, 20))
        self.undo_btn = pn.widgets.Button(name="\u21b6 Undo", button_type="light", disabled=True, width=90,
                                          sizing_mode="fixed", align="end", margin=(0, 4))
        self.redo_btn = pn.widgets.Button(name="Redo \u21b7", button_type="light", disabled=True, width=90,
                                          sizing_mode="fixed", align="end", margin=(0, 4))
        quote = quotes.of_the_day()
        self.quote = pn.pane.HTML(
            '<div title="{0}" style="display:-webkit-box;-webkit-line-clamp:2;-webkit-box-orient:vertical;'
            'overflow:hidden"><i>{0}</i></div>'.format(html.escape(quote)), sizing_mode="stretch_width",
            align="end", margin=(0, 12, 0, 16),            # right and bottom: up against the Undo button
            styles={"color": "white", "font-size": "13px", "line-height": "1.3", "text-align": "right"})
        self.pages = {"pre_cfd": PreCfd(self), "pre_csm": PreCsm(self), "sim": SimStep(self), "post": PostStep(self)}
        self.main = pn.Column(sizing_mode="stretch_width")

        self.case_select.param.watch(lambda e: self.load_case(e.new), "value")
        self.problem_select.param.watch(lambda e: self.set_problem(e.new), "value")
        self.save_btn.on_click(lambda e: self.save(tell=True))
        self.reload_btn.on_click(lambda e: self.reload())
        self.step_select.param.watch(lambda e: self.show_step(), "value")
        self.discipline_select.param.watch(lambda e: self.show_step(), "value")
        self.create_btn.on_click(lambda e: self.create_case())
        self.undo_btn.on_click(lambda e: self.undo())
        self.redo_btn.on_click(lambda e: self.redo())
        pn.state.add_periodic_callback(self.poll, period=1000)

        self.template = pn.template.FastListTemplate(
            title=TITLE, logo=LOGO, favicon=FAVICON, raw_css=[HEADER_CSS],
            header=[pn.Row(name(), self.discipline_select, self.quote, self.undo_btn, self.redo_btn,
                           sizing_mode="stretch_width", align="center")],
            sidebar=[self.case_select, self.problem_select, pn.Row(self.save_btn, self.reload_btn), self.status,
                     pn.layout.Divider(), pn.pane.Markdown("**Step**"), self.step_select, pn.layout.Divider(),
                     pn.pane.Markdown("**New case**"), self.new_name, self.create_btn],
            main=[self.main], accent_base_color=GREEN, header_background=GREEN, sidebar_width=320, theme_toggle=False,
            font="Segoe UI, Helvetica, Arial, sans-serif", font_url="")

        # Optional URL parameters: /app?case=<name>&step=<PRE|SIM|POST>
        args = pn.state.session_args or {}
        case, step = (args.get(k, [b""])[0].decode() for k in ("case", "step"))
        if step in STEPS:
            self.step_select.value = step
        if case in self.case_select.options and case != self.case_select.value:
            self.case_select.value = case                   # loads the case
        elif self.case_select.options:
            self.load_case(self.case_select.value)
        else:
            self.main.objects = [alert("No cases yet: create one on the left, or make a folder in `cases/`.")]

    # ---------------- helpers for the pages ---------------- #
    @property
    def discipline(self):
        return self.discipline_select.value

    def notify(self, kind, text):
        if pn.state.notifications is None:
            print("[{}] {}".format(kind, text))
        else:
            getattr(pn.state.notifications, kind)(text, duration=9000 if kind in ("error", "warning") else 4000)

    def run_background(self, job, done):
        '''Run job() in a thread; done(result, error) is called afterwards in this session.'''
        self.jobs.append((self.executor.submit(job), done))

    def poll(self):
        for item in [j for j in self.jobs if j[0].done()]:
            self.jobs.remove(item)
            error = item[0].exception()
            item[1](None if error else item[0].result(), error)
        if self.case is not None and not self.loading:
            self.page().poll()
            self.ticks += 1
            if self.ticks % MARKS_EVERY == 0:              # about 1 ms; a finished run is a done SIM step
                self.update_status()

    def mesh(self):
        '''The mesh of the case, or None while it is being read (the page is shown again afterwards).'''
        file = self.case.mesh_file()
        if file is None:
            self.mesh_error = "The mesh `{}` is not in PRE/CFD".format(self.case.pre_cfd["mesh"])
            return None
        mesh = msh.cached(file)
        if mesh is None and self.reading != file and self.mesh_error is None:
            self.reading = file

            def done(result, error):
                if self.reading == file:
                    self.reading = None
                if self.case.mesh_file() == file:
                    self.mesh_error = None if error is None else "Cannot read `{}`: {}".format(os.path.basename(file),
                                                                                               error)
                    self.mesh()                             # fills in the settings of a new case
                    self.update_status()
                    self.show_step()
            self.run_background(lambda: msh.load(file), done)
        if mesh is not None and not self.filled:
            self.filled = True
            self.fill_in(mesh)
        return mesh

    def fill_in(self, mesh):
        '''For a case without surfaces and zones: the settings that follow from the mesh (not an edit to undo).'''
        if not self.case.pre_cfd["zones"] and not self.case.pre_cfd["fsi_surfaces"]:
            self.case.pre_cfd.update(proposal(mesh))
            self.snap = self.snapshot()

    # ---------------- state ---------------- #
    def state(self):
        return json.dumps([self.case.to_dict(), self.params, self.motion], sort_keys=True)

    def dirty(self):
        return self.case is not None and self.state() != self.saved

    def changed(self):
        '''Called after every edit: undo history and status.'''
        self.remember()
        self.update_status()

    # ---------------- undo / redo ---------------- #
    def snapshot(self):
        return copy.deepcopy([self.case.to_dict(), self.params, self.motion])

    def remember(self):
        '''Put the state before an edit on the undo stack.'''
        if self.case is None:
            return
        now = self.snapshot()
        if self.snap is not None and now != self.snap:
            self.history = (self.history + [self.snap])[-100:]
            self.future = []
        self.snap = now
        self.undo_btn.disabled, self.redo_btn.disabled = not self.history, not self.future

    def forget(self):
        self.history, self.future, self.snap = [], [], self.snapshot() if self.case else None
        self.undo_btn.disabled = self.redo_btn.disabled = True

    def undo(self):
        if self.history:
            self.future.append(self.snap)
            self.restore(self.history.pop(), "Undone")

    def redo(self):
        if self.future:
            self.history.append(self.snap)
            self.restore(self.future.pop(), "Redone")

    def restore(self, state, verb):
        what = differences(self.snap, state)
        self.snap = state
        data, self.params, self.motion = copy.deepcopy(state)
        self.case.problem, self.case.pre_cfd = data["problem"], data["pre_cfd"]
        self.undo_btn.disabled, self.redo_btn.disabled = not self.history, not self.future
        self.loading = True
        self.problem_select.value = self.case.problem
        self.loading = False
        self.set_disciplines()
        self.update_status()
        self.show_step()
        self.notify("info", "{}: {}".format(verb, what))

    def motion_problems(self):
        '''Problems of the imposed motion, for the checks before a launch.'''
        if self.case.problem != "single_cfd" or self.params is None:
            return []
        if self.motion_error:
            return [("error", self.motion_error)]
        name, m = P.get(self.params, ["coupled_solver", "test_settings", "test_class"]), self.motion
        if name is None:
            return []
        if name == dummy.CLASS and self.motion_own:
            if m["SPAN"] <= 0:
                return [("error", "The half-span of the imposed motion must be larger than 0")]
            return dummy.problems(m, self.fsi_nodes())
        return [] if name in self.motion_classes else [("error", "SIM0/dummy_solver.py has no class " + str(name))]

    def fsi_nodes(self):
        '''Coordinates (n x 3) of the nodes of the FSI surfaces; none while the mesh is read.'''
        mesh = self.mesh() if self.case.problem != "single_csm" else None
        if mesh is None:
            return np.zeros((0, 3))
        names = tuple(n for n in self.case.pre_cfd["fsi_surfaces"] if n in mesh.names())
        if getattr(self, "_fsi_nodes", (None,))[0] != (id(mesh), names):
            nodes = np.unique(np.concatenate([mesh.zone(n).nodes() for n in names])) if names else np.array([], int)
            self._fsi_nodes = ((id(mesh), names), mesh.points[nodes])
        return self._fsi_nodes[1]

    # ---------------- cases ---------------- #
    def load_case(self, name):
        if not name:
            return
        if self.dirty():
            self.notify("warning", "Unsaved changes of {} were discarded".format(self.case.name))
        self.loading = True
        try:
            self.case = Case.load(name)
        except Exception as e:  # noqa: BLE001
            self.case = None
            self.main.objects = [alert("Cannot read case.json of {}: {}".format(name, e), "danger")]
            return
        finally:
            self.loading = False
        self.mesh_error, self.filled = None, False
        self.load_sim()
        self.saved = self.state()
        self.forget()
        self.mesh()                                         # reads it, or fills in the settings of a new case
        for page in self.pages.values():
            page.load()
        self.loading = True
        self.problem_select.value = self.case.problem
        self.loading = False
        self.set_disciplines()
        self.update_status()
        self.show_step()

    def load_sim(self):
        self.params, self.params_error, self.motion_error = None, None, None
        try:
            self.params = P.load(self.case)
        except ValueError as e:
            self.params_error = str(e)
        try:
            self.motion, self.motion_own, self.motion_classes = dummy.read(self.case.folders.sim0)
        except ValueError as e:
            self.motion, self.motion_own, self.motion_classes, self.motion_error = dict(dummy.DEFAULTS), False, [], str(e)

    def reload(self):
        '''Read everything again from the files; changes that were not saved are lost.'''
        name = self.case.name if self.case else self.case_select.value
        self.saved = self.state() if self.case else None    # no warning: this is what the button is for
        cases = paths.list_cases()
        if cases != self.case_select.options:
            self.case_select.options = cases
        self.load_case(name if name in cases else self.case_select.value)

    def create_case(self):
        name = self.new_name.value.strip()
        try:
            Case.create(name)
        except (ValueError, OSError) as e:
            self.notify("warning", str(e))
            return
        self.new_name.value = ""
        self.case_select.options = paths.list_cases()
        self.case_select.value = name
        self.notify("success", "Created cases/{}; put a mesh in PRE/CFD".format(name))

    def save(self, tell=False):
        '''Write case.json and the settings in SIM0. False if something could not be written.'''
        case = self.case
        if case is None:
            return False
        try:
            case.folders.make()
            case.save()
            if self.params is not None and self.params_error is None:
                P.save(case, self.params)
                sim.add_run_script(case)
                test_class = P.get(self.params, ["coupled_solver", "test_settings", "test_class"])
                self.motion["DELTA_T"] = self.params["settings"]["delta_t"]
                if self.motion_own and test_class == dummy.CLASS:
                    dummy.write(case.folders.sim0, self.motion)
                    self.motion_classes = [dummy.CLASS]
        except Exception as e:  # noqa: BLE001
            self.notify("error", "Not saved: {}".format(e))
            return False
        self.saved = self.state()
        self.snap = self.snapshot()                         # DELTA_T of the motion may follow delta_t: not an edit
        self.update_status()
        if tell:
            self.notify("success", "Saved")
        return True

    def create_params(self):
        '''New simulation settings from PRE, in memory; root and span of the motion are those of the FSI surfaces.'''
        case, mesh, nodes = self.case, None, 4
        if case.problem != "single_csm":
            mesh = self.mesh()
            zones = [mesh.zone(n) for n in case.pre_cfd["fsi_surfaces"] if n in mesh.names()]
            nodes = max([z.max_nodes for z in zones], default=4)
            y = self.fsi_nodes()[:, 1]
            if len(y) and self.motion_own and not os.path.exists(dummy.path(case.folders.sim0)):
                self.motion["Y_AXIS"] = float("{:.6g}".format(y.min()))         # root and tip of the FSI surfaces,
                self.motion["SPAN"] = float("{:.6g}".format(y.max() - y.min()))  # with the axis along y
        old, self.params = self.params, P.new(case, nodes)
        if old is None:                                     # new settings are not an edit: undo keeps them
            for state in self.history + self.future + [self.snap]:
                state[1], state[2] = copy.deepcopy(self.params), copy.deepcopy(self.motion)
        self.changed()

    def after_copy(self):
        '''After the copy to SIM0: make the settings if there are none, otherwise only tell what differs.'''
        if self.params is None and self.params_error is None:
            self.create_params()
            self.save()
            self.notify("success", "Made SIM0/parameters.json; continue in SIM")

    def set_problem(self, problem):
        if self.loading or self.case is None or problem == self.case.problem:
            return
        self.case.problem = problem
        self.set_disciplines()
        self.changed()
        self.show_step()

    def set_disciplines(self):
        options, value = self.case.disciplines, self.discipline
        if options != self.discipline_select.options:
            self.loading = True                             # one refresh, by the caller
            self.discipline_select.options = options
            self.discipline_select.value = value if value in options else options[0]
            self.discipline_select.width = 110 * len(options)
            self.loading = False

    # ---------------- status in the left column ---------------- #
    def step_states(self):
        case, mesh = self.case, msh.cached(self.case.mesh_file() or "")
        cfd = fluent_setup.status(case, mesh) if case.problem != "single_csm" else "ok"
        copied = sim.copy_state(case) if case.problem != "single_csm" else "ok"
        pre = {"running": "busy", "failed": "bad", "none": "todo"}.get(cfd)
        if pre is None:
            pre = "ok" if cfd in ("ok", "unknown") and copied == "ok" else "warn"
        if case.problem != "single_cfd" and not self.csm_files():
            pre = "warn" if pre == "ok" else pre
        runs = {r: runner.state(case.folders.run(r)) for r in case.folders.runs()}
        if "running" in runs.values():
            simulation = "busy"
        elif runs:
            simulation = {"finished": "ok", "failed": "bad"}.get(next(iter(runs.values())), "warn")
        else:
            simulation = "todo"
        return {"PRE": pre, "SIM": simulation, "POST": "ok" if self.pictures(runs) else "todo"}

    def pictures(self, runs):
        '''Whether POST has pictures of runs that still exist (in POST/<run>/); those of deleted runs do not count.'''
        for run in runs:
            folder = os.path.join(self.case.folders.post, run)
            if os.path.isdir(folder) and os.listdir(folder):
                return True
        return False

    def csm_files(self):
        folder = self.case.folders.sim0_csm
        return [f for f in os.listdir(folder) if f.endswith(".inp")] if os.path.isdir(folder) else []

    def update_status(self):
        case = self.case
        if case is None:
            self.status.object = ""
            return
        head = "`cases/{}`{}".format(case.name, " \u2013 **unsaved changes**" if self.dirty() else "")
        files = ["{} {}".format(MARKS["ok" if there else "todo"], name) for name, there in self.needed()]
        self.status.object = "\n\n".join([head, "Files:", "  \n".join(files)])     # the marks are the bullets
        labels = {"{}  {}".format(s, MARKS[m]): s for s, m in self.step_states().items()}
        if labels != self.step_labels:
            self.step_labels, value = labels, self.step_select.value
            self.loading = True
            self.step_select.options = labels
            self.step_select.value = value
            self.loading = False

    def needed(self):
        '''[(file, whether it is there)] for the type of problem.'''
        case, f = self.case, self.case.folders
        out = []
        if case.problem != "single_csm":
            out.append(("mesh (PRE/CFD)", case.mesh_file() is not None))
            out.append(("Fluent case (PRE/CFD)", os.path.isfile(os.path.join(f.pre_cfd, case.case_file()))))
            out.append(("Fluent case (SIM0/CFD)", sim.copy_state(case) != "none"))
        if case.problem != "single_cfd":
            out.append(("Abaqus input (SIM0/CSM)", bool(self.csm_files())))
        if case.problem == "fsi_rbm":
            out.append(("six moving zones, motion files", False))
        out.append(("parameters.json (SIM0)", os.path.isfile(P.path(case))))
        return out

    # ---------------- pages ---------------- #
    def page(self):
        step = self.step_select.value
        return self.pages[{"PRE": "pre_csm" if self.discipline == "CSM" else "pre_cfd", "SIM": "sim",
                           "POST": "post"}[step]]

    def show_step(self):
        if self.case is None or self.loading:
            return
        page = self.page()
        if self.step_select.value == "PRE" and self.discipline == "Coupling":
            content = [alert("Nothing to prepare for the coupling; its settings are in SIM.")]
        else:
            try:
                content = page.view()
            except Exception as e:  # noqa: BLE001
                import traceback
                traceback.print_exc()
                content = [alert("Cannot show this page: {!r}".format(e), "danger")]
        self.main.objects = [md("## {}\n\n_{}_".format(page.title, page.intro), margin=(5, 10, 6, 10)),
                             *content]


def differences(old, new, path=""):
    '''Short text of what differs between two states, for the message after Undo or Redo.'''
    found = []

    def walk(a, b, path):
        if isinstance(a, dict) and isinstance(b, dict):
            for k in sorted(set(a) | set(b), key=str):
                walk(a.get(k), b.get(k), "{} {}".format(path, k).strip())
        elif a != b:
            found.append(path.split()[-1] + (" = {}".format(b) if isinstance(b, (int, float, str)) else "") if path
                         else "settings")
    names = ["case", "parameters.json", "motion"]
    for i, (a, b) in enumerate(zip(old, new)):
        walk(a, b, "" if i == 0 else names[i])
    return ", ".join(found[:3]) + (" and {} more".format(len(found) - 3) if len(found) > 3 else "") or "nothing"


if __name__.startswith("bokeh_app"):
    App().template.servable()
