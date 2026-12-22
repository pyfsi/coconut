'''
sim.py: SIM: the settings in SIM0/parameters.json, launching a run, and following it

The settings are shown per discipline (green row). A run is independent of the GUI: this page only reads its files.
'''
import difflib
import json
import os

import numpy as np
import panel as pn

from core import dummy, monitor, runner, sim, solvers
from core import parameters as P
from core.case import read_json
from ui.common import (Code, Lines, LogBox, Real, alert, checks, duration, explanation, heading, md, number,
                       problem_text, size)

STATE = {"none": "\u25cb no run information", "running": "\u25b6 running", "finished": "\u2714 finished",
         "failed": "\u2716 failed", "stopped": "\u25a0 stopped", "unknown": "? started on another machine"}
ZERO = "Zero (the wing does not move)"
GUI_MOTION = "Bending and twist"
LAST, MARKS = 2000, 60                  # residuals of the last LAST flow iterations; at most MARKS time step lines


def point(v):
    return ", ".join("{:.4g}".format(c + 0.0) for c in v)          # + 0.0: no "-0"


class SimStep:
    title = "SIM"
    intro = "Settings of the simulation in SIM0; launching runs a copy, so SIM0 stays clean."

    def __init__(self, app):
        self.app = app
        self.log = LogBox(height=320)
        self.load()

    def load(self):
        self.run_name, self.coconut, self.fluent = None, None, None
        self.launching = False

    # ---------------- page ---------------- #
    def view(self):
        self.live = False
        p, case = self.app.params, self.app.case
        if case.problem == "fsi_rbm":
            return [alert("**FSI + RBM is not available yet.** The wrapper needs six moving cell zones (wing, elevator, two "
                          "rudders, two ailerons) and motion files from AWEbox. See `LIMITATIONS_ai.md`.", "warning")]
        if self.app.params_error:
            return [alert("SIM0/parameters.json cannot be read: {}".format(self.app.params_error), "danger")]
        if p is None or P.is_single(p) != case.problem.startswith("single") or (
                case.problem != "single_csm" and P.wrapper(p, "fluent") is None):
            return self.create_view(p)
        out = [heading("1. General"), *self.general(p), explanation("sim_general")]
        if self.app.discipline == "CFD":
            out += [heading("2. Fluent"), *self.fluent_inputs(p), explanation("sim_cfd")]
            if P.is_single(p):
                out += [heading("3. Imposed motion"), *self.motion_inputs(p), explanation("sim_single")]
        else:
            out += [alert("**{} settings are not in the GUI yet** (milestone M4 of `PLAN.md`). Edit `SIM0/parameters.json` by "
                          "hand; the GUI keeps your changes.".format(self.app.discipline), "warning")]
        self.checks = checks()
        out += [heading("4. Check and launch"), self.checks, *self.launch_inputs(), self.json_card(),
                heading("5. Follow a run"), *self.follow()]
        self.live = True
        self.refresh()
        self.select_run()
        return out

    def create_view(self, p):
        case = self.app.case
        needs_mesh = case.problem != "single_csm"
        button = pn.widgets.Button(name="Create settings", button_type="success", width=180, sizing_mode="fixed")

        def create(event):
            if needs_mesh and self.app.mesh() is None:
                self.app.notify("warning", "The mesh is still being read; try again in a moment")
                return
            self.app.create_params()
            self.app.show_step()
        button.on_click(create)
        if p is None:
            text = "`SIM0/parameters.json` does not exist yet. The GUI fills it in from the choices in PRE."
        else:
            text = ("`SIM0/parameters.json` is for another type of problem (`{}`). Creating new settings replaces it when you "
                    "save.".format(P.get(p, ["coupled_solver", "type"])))
        return [alert(text), button]

    # ---------------- inputs ---------------- #
    def put(self, keys, value, data=None):
        data = self.app.params if data is None else data
        if value is not None and P.get(data, keys) != value:
            P.put(data, keys, value)
            self.changed()

    def changed(self):
        self.app.changed()
        self.refresh()

    def integer(self, name, keys, start=0, default=0, data=None, end=None):
        data = self.app.params if data is None else data
        w = number(name, P.get(data, keys, default), start=start, end=end, integer=True)
        w.param.watch(lambda e: self.put(keys, e.new, data), "value")
        return w

    def general(self, p):
        single = P.is_single(p)
        self.derived = md("")
        row = [Real("Time step delta_t (s)", p["settings"]["delta_t"], lambda v: self.put(["settings", "delta_t"], v)),
               self.integer("Number of time steps", ["settings", "number_of_timesteps"], start=1),
               self.integer("Write results every (steps)", ["coupled_solver", "settings", "write_results"])]
        if not single:
            row.append(self.integer("Save restart every (steps)", ["settings", "save_restart"],
                                    start=None))
        return [pn.Row(*row, sizing_mode="stretch_width"), self.derived]

    def fluent_inputs(self, p):
        w = P.wrapper(p, "fluent")
        s = w["settings"]
        versions = solvers.versions("fluent")
        version = pn.widgets.Select(name="Version", options=versions, value=P.version(w))
        version.param.watch(lambda e: self.put(["type"], "solver_wrappers.fluent." + e.new, w), "value")
        take = pn.widgets.Button(name="Take over from PRE", button_type="light", width=180, sizing_mode="fixed",
                                 align="center")
        take.on_click(lambda e: self.take_over())
        self.surfaces = md("", align="center")
        return [pn.Row(take, self.surfaces, sizing_mode="stretch_width"),
                pn.Row(version, self.integer("Cores", ["cores"], 1, data=s, end=os.cpu_count()),
                       self.integer("Flow iterations (max)", ["flow_iterations"], 1, data=s),
                       self.integer("Nodes per face (max)", ["max_nodes_per_face"], 3, data=s),
                       self.integer("Save Fluent files (steps)", ["save_results"], 0, 1, data=s),
                       sizing_mode="stretch_width")]

    def take_over(self):
        mesh = self.app.mesh()
        if mesh is None:
            self.app.notify("warning", "The mesh is still being read; try again in a moment")
            return
        changed = P.take_over(self.app.case, self.app.params, mesh)
        self.app.notify("success", "Taken over: " + ", ".join(changed) if changed else "Already the same as in PRE")
        self.app.changed()
        self.app.show_step()

    def motion_inputs(self, p):
        if self.app.motion_error:
            return [alert(self.app.motion_error, "danger")]
        m, keys = self.app.motion, ["coupled_solver", "test_settings", "test_class"]
        options = {ZERO: None}
        if self.app.motion_own:
            options[GUI_MOTION] = dummy.CLASS
        options.update({"Own class: " + c: c for c in self.app.motion_classes if c not in options.values()})
        now = P.get(p, keys)
        if now not in options.values():
            options["Own class: {} (not in dummy_solver.py)".format(now)] = now
        kind = pn.widgets.Select(name="Input for the flow solver", options=options, value=now)
        shape = pn.widgets.Select(name="In time", options={"Smooth ramp, then constant": "ramp", "Sine": "sine"},
                                  value=m["SHAPE"])
        steps = number("Steps of the ramp", m["STEPS"], start=1, integer=True)

        def real(name, key):
            return Real(name, m[key], lambda v: self.set_motion(key, v))
        frequency = real("Frequency (Hz)", "FREQUENCY")
        shape.param.watch(lambda e: (self.set_motion("SHAPE", e.new), visible()), "value")
        steps.param.watch(lambda e: self.set_motion("STEPS", e.new) if e.new else None, "value")
        self.preview = Lines("Bending: displacement of the tip in z", "time (s)", "displacement (m)", height=220)
        self.twist = Lines("Twist of the tip, nose up", "time (s)", "twist (deg)", height=220)
        self.motion_text, self.vectors = md(""), {}
        box = pn.Column(pn.Row(real("Bending at the tip (m)", "BENDING"), real("Twist at the tip (deg)", "TWIST"),
                               real("Half-span b (m)", "SPAN"), sizing_mode="stretch_width"),
                        pn.Row(self.vector_input("Twist axis: root point (x, y, z) (m)", dummy.AXIS),
                               self.vector_input("Twist axis: direction from root to tip (x, y, z)", dummy.DIRECTION),
                               sizing_mode="stretch_width"),
                        self.motion_text, pn.Row(shape, steps, frequency, sizing_mode="stretch_width"),
                        pn.Row(self.preview.pane, self.twist.pane, sizing_mode="stretch_width"),
                        sizing_mode="stretch_width")
        note = [] if self.app.motion_own else [
            alert("`SIM0/dummy_solver.py` is your own file; the GUI does not change it. Rename it to use the motion of the "
                  "GUI.")]

        def visible():
            box.visible = kind.value == dummy.CLASS and self.app.motion_own
            steps.visible, frequency.visible = shape.value == "ramp", shape.value == "sine"

        def set_kind(event):
            settings = P.get(self.app.params, keys[:-1])
            if event.new is None:
                settings.pop("test_class", None)
            else:
                settings["test_class"] = event.new
            visible()
            self.changed()
        kind.param.watch(set_kind, "value")
        visible()
        return [kind, *note, box]

    def set_motion(self, key, value):
        if self.app.motion[key] != value:
            self.app.motion[key] = value
            self.changed()

    def vector_input(self, name, keys):
        '''Three numbers x, y, z of the motion: the root point or the direction of the twist axis.'''
        m = self.app.motion
        w = pn.widgets.TextInput(name=name, min_width=200, value=", ".join("{:.8g}".format(m[k]) for k in keys))
        self.vectors[keys] = w

        def change(event):
            try:
                v = [float(a) for a in event.new.replace(";", ",").split(",")]
                if len(v) != 3 or not all(np.isfinite(v)):
                    raise ValueError
            except ValueError:
                self.app.notify("warning", name + ": give three numbers x, y, z, separated by commas")
                w.value = ", ".join("{:.8g}".format(m[k]) for k in keys)
                return
            if [m[k] for k in keys] != v:
                m.update(zip(keys, v))
                self.changed()
        w.param.watch(change, "value")
        return w

    def json_card(self):
        self.json_view = Code("json", height=380)
        self.json_diff = pn.pane.Markdown("", sizing_mode="stretch_width")
        self.card = pn.Card(self.json_diff, self.json_view, title="parameters.json and unsaved changes", collapsed=True,
                            sizing_mode="stretch_width", margin=(5, 10))
        self.card.param.watch(lambda e: self.show_json(), "collapsed")
        return self.card

    def show_json(self):
        if self.card.collapsed:
            return
        new = json.dumps(self.app.params, indent=2)
        old = json.dumps(P.load(self.app.case) or {}, indent=2)
        diff = [d for d in difflib.unified_diff(old.splitlines(), new.splitlines(), lineterm="", n=0)
                if not d.startswith(("---", "+++", "@@"))]
        self.json_diff.object = "```diff\n{}\n```".format("\n".join(diff[:200])) if diff else "No unsaved changes."
        self.json_view.show(new)

    # ---------------- texts that follow the inputs ---------------- #
    def refresh(self):
        p, case, mesh = self.app.params, self.app.case, self.app.mesh()
        n, dt = p["settings"]["number_of_timesteps"], p["settings"]["delta_t"]
        text = "Simulated time {:.4g} s".format(n * dt)
        chord = mesh.references.get("length") if mesh else None
        if chord:
            tc = chord / case.pre_cfd["speed"]
            text += " = {:.3g} convective times c/U (c/U = {:.3g} s, {:.3g} steps each)".format(n * dt / tc, tc, tc / dt)
        self.derived.show(text)
        w = P.wrapper(p, "fluent")
        if self.app.discipline == "CFD" and w:
            s = w["settings"]
            self.surfaces.show("FSI surfaces: **{}**; {} case `{}`".format(
                ", ".join(s["thread_names"]) or "none", "unsteady" if s["unsteady"] else "steady", s["case_file"]))
            if P.is_single(p) and not self.app.motion_error and self.preview.pane is not None:
                self.show_motion(n, dt)
        self.checks.show(problem_text(self.problems(), "Ready to launch."))
        self.launch_info.show(self.disk_text())
        self.show_json()

    def show_motion(self, n, dt):
        '''
        The bending and twist of the tip of the wing (the FSI node farthest along the twist axis), from the displacement
        that dummy_solver.py gives: what the wing gets, also when the root or half-span do not match the wing.
        '''
        m = dict(self.app.motion, DELTA_T=dt)
        f = dummy.frame(m)
        if f is None:
            self.motion_text.show("The twist axis needs a direction that is not zero and not vertical.")
            self.preview.show({})
            self.twist.show({})
            return
        root, along = f[0], f[1]
        text = ("Bending and twist start at the root point ({}) and reach their amplitude a half-span further along the "
                "axis, at ({}). The sections of the wing are perpendicular to the axis; the bending is perpendicular to "
                "it, upward.".format(point(root), point(root + m["SPAN"] * along)))
        extent = dummy.extent(m, self.app.fsi_nodes())
        if extent:
            text += " Along the axis the FSI surfaces run from {:.4g} to {:.4g} m; the charts show their tip.".format(
                *extent)
        self.motion_text.show(text)
        a = extent[1] if extent else m["SPAN"]
        self.preview.figure.title.text = "Bending of the tip, {:.4g} m along the axis".format(a)
        self.twist.figure.title.text = "Twist of the tip, {:.4g} m along the axis, nose up".format(a)
        try:
            steps = np.unique(np.linspace(0, n, min(n + 1, 400)).astype(int))
            bending, twist = dummy.tip(m, steps, a)
        except (ZeroDivisionError, ValueError, OverflowError):
            return
        self.preview.show({"tip": (steps * dt, bending)})
        self.twist.show({"tip": (steps * dt, twist)})

    def problems(self):
        return P.problems(self.app.case, self.app.params, self.app.mesh()) + self.app.motion_problems()

    def disk_text(self):
        '''Disk space of a run: the copy of SIM0 and the saved Fluent files.'''
        case, w = self.app.case, P.wrapper(self.app.params, "fluent")
        if w is None or case.problem == "single_csm":
            return ""
        files = [os.path.join(case.folders.sim0_cfd, f) for f in sim.cfd_files(case)]
        if not all(os.path.isfile(f) for f in files):
            return ""
        one = sum(os.path.getsize(f) for f in files)
        every, n = w["settings"].get("save_results", 1), self.app.params["settings"]["number_of_timesteps"]
        saves = n // every if every else 0
        return "Disk space of a run: about {} (copy of SIM0{})".format(size(one * (1 + saves)), "" if not saves else
                                                                       " + {} x Fluent files".format(saves))

    # ---------------- launch ---------------- #
    def launch_inputs(self):
        self.description = pn.widgets.TextInput(name="Description (the run becomes SIM_<description>)",
                                                placeholder="e.g. zero_displacement")
        self.launch_btn = pn.widgets.Button(name="\u25b6 Launch", button_type="success", width=140, sizing_mode="fixed",
                                            align="end", disabled=self.launching)
        self.launch_btn.on_click(lambda e: self.launch())
        self.launch_info = md("")
        return [pn.Row(self.description, self.launch_btn, sizing_mode="stretch_width"), self.launch_info]

    def launch(self):
        errors = [t for level, t in self.problems() if level == "error"]
        if errors:
            self.app.notify("error", errors[0])
            return
        if not self.app.save():
            return
        case, description = self.app.case, self.description.value.strip()
        self.launch_btn.disabled = self.launching = True
        self.launch_info.show("Copying SIM0 and starting ...")

        def done(name, error):
            self.launching = self.launch_btn.disabled = False
            self.launch_info.show(self.disk_text())
            if error:
                self.app.notify("error", "Not launched: {}".format(error))
                return
            self.app.notify("success", "Launched " + name)
            self.description.value = ""
            if self.app.case is case:
                self.runs.options = case.folders.runs()
                self.runs.value = name
                self.app.update_status()
        self.app.run_background(lambda: sim.launch(case, description), done)

    # ---------------- follow a run ---------------- #
    def follow(self):
        runs = self.app.case.folders.runs()
        if self.run_name not in runs:
            self.run_name = runs[0] if runs else None
        self.runs = pn.widgets.Select(name="Run", options=runs, value=self.run_name)
        self.runs.param.watch(lambda e: self.select_run(), "value")
        self.stop_btn = pn.widgets.Button(name="Stop this run", button_type="danger", width=140, sizing_mode="fixed",
                                          align="end")
        self.confirm = pn.widgets.Checkbox(name="Yes, stop it now", value=False, visible=False, align="end")
        self.stop_btn.on_click(lambda e: self.stop())
        self.state = md("")
        self.bar = pn.indicators.Progress(value=0, max=100, sizing_mode="stretch_width", bar_color="success", height=12)
        self.which = pn.widgets.RadioButtonGroup(options=["CoCoNuT", "Fluent"], value="CoCoNuT", width=220,
                                                 sizing_mode="fixed")
        self.which.param.watch(lambda e: self.update_run(True), "value")
        self.graphs = pn.Column(sizing_mode="stretch_width")
        return [pn.Row(self.runs, self.confirm, self.stop_btn, sizing_mode="stretch_width"), self.state, self.bar,
                self.which, self.log.pane, self.graphs]

    def select_run(self):
        self.run_name = self.runs.value
        self.confirm.value = self.confirm.visible = False
        if not self.run_name:
            self.state.show("No runs yet.")
            self.bar.visible = self.stop_btn.visible = False
            self.graphs.objects = []
            self.log.show("")
            return
        folder = self.app.case.folders.run(self.run_name)
        p = read_json(os.path.join(folder, "parameters.json"), {})
        self.n_steps = P.get(p, ["settings", "number_of_timesteps"], 0)
        self.single = P.is_single(p)
        w = P.wrapper(p, "fluent")
        self.dt = P.get(p, ["settings", "delta_t"], 1.0)
        self.coconut = monitor.CoconutLog(os.path.join(folder, sim.LOG))
        self.fluent = monitor.FluentLog(os.path.join(folder, w["settings"]["working_directory"] if w else "CFD",
                                                     "fluent.log"))
        self.lift = Lines("Lift of the FSI surfaces", "time step", "lift (N)", markers=True)
        self.drag = Lines("Drag of the FSI surfaces", "time step", "drag (N)", markers=True)
        self.residuals = Lines("Residuals of Fluent, last {} iterations".format(LAST), "flow iteration",
                               "scaled residual", log=True, include=1.0)
        if self.single:
            self.norms = [Lines("Input: norm of the displacement", "time step", "norm x (m)", markers=True),
                          Lines("Output: norm of pressure and traction", "time step", "norm y (Pa)", markers=True)]
        else:
            self.norms = [Lines("Coupling residual", "solver call", "norm of the residual", log=True),
                          Lines("Coupling iterations per time step", "time step", "iterations", markers=True)]
        self.graphs.objects = [pn.Row(self.lift.pane, self.drag.pane), pn.Row(*(g.pane for g in self.norms)),
                               self.residuals.pane]
        self.update_run(True)

    def update_run(self, always=False):
        if not self.run_name or self.coconut is None:
            return
        folder = self.app.case.folders.run(self.run_name)
        state = runner.state(folder)
        new = [self.coconut.update(), self.fluent.update()]
        times = monitor.step_times(os.path.join(folder, sim.TIMES))
        done, per_step, left = monitor.progress(times, self.n_steps)
        text = "**{}**: {}, time step {} of {}, {}".format(self.run_name, STATE[state], done, self.n_steps,
                                                           duration(runner.elapsed(folder)))
        if per_step is not None:
            text += "; {} per step".format(duration(per_step))
            if state == "running":
                text += ", about {} left".format(duration(left))
            if per_step > 0.5 * sim.MAX_WAIT:
                text += "  \n\u26a0 A solver call may take at most {:g} s".format(sim.MAX_WAIT)
        errors = (self.coconut.errors + self.fluent.errors)[:3]
        if errors:
            text += "  \n" + "  \n".join("\u2716 " + e.replace("<", "&lt;") for e in errors)
        self.state.show(text)
        self.bar.visible, self.bar.value = True, int(100 * min(done / max(self.n_steps, 1), 1))
        self.stop_btn.visible = state == "running"
        if any(new) or always:
            path = self.coconut.path if self.which.value == "CoCoNuT" else self.fluent.path
            self.log.show(runner.tail(path))
            self.show_graphs()

    def show_graphs(self):
        calls, forces = self.coconut.calls, self.fluent.forces
        for graph, name in ((self.lift, "lift"), (self.drag, "drag")):
            steps = [n for n in sorted(forces) if name in forces[n]]
            graph.show({name: (steps, [forces[n][name][2] for n in steps])} if steps else {})
        if calls and self.single:
            for graph, name, i in zip(self.norms, ("norm x", "norm y"), (2, 3)):
                graph.show({name: ([c[0] for c in calls], [c[i] for c in calls])})
        elif calls:
            self.norms[0].show({"residual": (range(1, len(calls) + 1), [c[2] for c in calls])})
            last = {c[0]: c[1] for c in calls}
            self.norms[1].show({"iterations": (list(last), list(last.values()))})
        if self.fluent.residuals:
            n = self.fluent.count
            first = max(0, n - LAST)
            self.residuals.show({k: (range(first + 1, n + 1), v[first:]) for k, v in self.fluent.residuals.items()})
            self.show_steps(first, n)

    def show_steps(self, first, n):
        '''Dashed lines between the last iteration of a time step and the first of the next; at most MARKS of them.'''
        starts = [(c, step) for c, step, iteration in self.fluent.starts if iteration == 1 and first <= c < n]
        every = next((k for k in (1, 2, 5, 10, 20, 50, 100, 200, 500) if len(starts) <= k * MARKS), 1000)
        starts = [(c, step) for c, step in starts if step % every == 0]
        self.residuals.verticals([c + 0.5 for c, _ in starts], "start of a time step",
                                 ["time step {}".format(step) for _, step in starts])
        self.residuals.figure.title.text = "Residuals of Fluent, last {} iterations{}".format(
            LAST, "" if every == 1 else "; dashed lines every {} time steps".format(every))

    def stop(self):
        if not self.confirm.value:
            self.confirm.visible = True
            self.app.notify("warning", "Stopping ends the run at once and it cannot be continued. Tick the box and press "
                                       "Stop again.")
            return
        folder = self.app.case.folders.run(self.run_name)
        self.confirm.value = self.confirm.visible = False
        self.app.run_background(lambda: runner.stop(folder), lambda n, e: (
            self.app.notify("error" if e else "success", str(e) if e else "Stopped {} processes".format(n)),
            self.update_run(True), self.app.update_status()))

    def poll(self):
        if getattr(self, "live", False):
            self.update_run()
