'''
pre_cfd.py: PRE - CFD: from the mesh to the Fluent case in SIM0

Mesh and surfaces, flow, mesh motion, Fluent run with a live log, output planes for POST, copy to SIM0.
'''
import os

import panel as pn

from core import case as cases
from core import fluent_setup, links, monitor, outputs, runner, sim, solvers
from ui.common import (Code, Lines, LogBox, Real, alert, checks, duration, explanation, fluent_log, heading, md,
                       number, problem_text, table)
from ui.view3d import MeshView

ENDED = {"converged": "converged", "stopped": "stopped from the GUI", "maximum": "the maximum number of iterations"}
KINDS = {"x = constant": "x", "y = constant": "y", "z = constant": "z", "Point and normal": "custom"}
ROLES = {"FSI surface": "fsi", "Deforming in a plane": "plane", "Stationary": "stationary", "Not set": "none"}
STATUS = {"none": "Not made yet.", "running": "Fluent is running ...", "failed": "\u2716 Fluent failed; see the log.",
          "stopped": "\u25a0 Aborted: no Fluent case was written.",
          "outdated": "\u26a0 Outdated: the settings or the mesh changed after it was made.",
          "ok": "\u2714 Up to date.", "unknown": "Made; reading the mesh to compare ..."}
COPY = {"none": "Not copied yet.", "ok": "\u2714 SIM0 has the latest Fluent case.",
        "outdated": "\u26a0 The Fluent case was made again after the copy to SIM0.",
        "changed": "\u26a0 The Fluent files in SIM0 were not copied by the GUI, or were changed by hand."}


def role_of(settings, zone):
    if zone in settings["fsi_surfaces"]:
        return "fsi"
    return settings["zones"].get(zone, {"type": "none"})["type"]


class PreCfd:
    title = "PRE \u2013 CFD"
    intro = "From the mesh to a Fluent case that is ready for CoCoNuT."

    def __init__(self, app):
        self.app = app
        self.view3d = MeshView()
        self.log = LogBox()
        self.load()

    def load(self):
        self.reader, self.shown = None, None

    # ---------------- page ---------------- #
    def view(self):
        case = self.app.case
        s = case.pre_cfd
        meshes = case.meshes()
        if not meshes:
            return [alert("Put a Fluent mesh (`.msh`, ASCII) in `cases/{}/PRE/CFD/`, for example the one in "
                          "`fluentInterface/` of a mshGen case, and press **Reload** on the left.".format(case.name),
                          "warning")]
        mesh = self.app.mesh()
        if mesh is None:
            return [alert(self.app.mesh_error or "Reading `{}` ...".format(s["mesh"]),
                          "danger" if self.app.mesh_error else "light")]
        select = pn.widgets.Select(name="Mesh", options=meshes, value=s["mesh"])
        select.param.watch(lambda e: self.new_mesh(e.new), "value")
        low, high = mesh.extents()
        facts = md("{:,} cells, {:,} nodes; x {:.4g} to {:.4g} m, y {:.4g} to {:.4g} m, z {:.4g} to {:.4g} m".format(
            mesh.n_cells, len(mesh.points), low[0], high[0], low[1], high[1], low[2], high[2]))
        propose = pn.widgets.Button(name="Use proposal from the mesh", button_type="light", width=230,
                                    sizing_mode="fixed")
        propose.on_click(lambda e: self.propose())
        self.checks = checks()
        self.derived = md("")
        left = pn.Column(select, facts, propose, heading("Surfaces"), *self.surface_rows(mesh), sizing_mode="stretch_width")
        right = pn.Column(self.view3d.widget, table([
            {"surface": z.name, "type": z.type, "faces": z.n_faces, "nodes per face (max)": z.max_nodes}
            for z in mesh.zones]), sizing_mode="stretch_width")
        page = [heading("1. Mesh and surfaces"), pn.Row(left, right, sizing_mode="stretch_width"),
                explanation("pre_cfd_mesh"),
                heading("2. Flow"), *self.flow_inputs(), self.derived, explanation("pre_cfd_flow"),
                heading("3. Mesh motion inside the volume"), *self.smoothing_inputs(),
                heading("4. Output planes for POST"), *self.output_section(), explanation("pre_cfd_outputs"),
                heading("5. Initial flow and Fluent case"), *self.make_section(), explanation("pre_cfd_make"),
                heading("6. Copy to SIM0"), *self.copy_section()]
        self.refresh()
        return page

    def surface_rows(self, mesh):
        s, rows = self.app.case.pre_cfd, []
        for z in mesh.zones:
            options = {k: v for k, v in ROLES.items() if v != "fsi" or z.type == "wall"}
            role = pn.widgets.Select(name="{} ({})".format(z.name, z.type), options=options, value=role_of(s, z.name),
                                     min_width=170)
            plane = pn.Row(sizing_mode="stretch_width")

            def fill(plane=plane, name=z.name):
                c = s["zones"].get(name, {})
                plane.objects = [] if c.get("type") != "plane" else [
                    self.vector("Point (m)", c, "point"), self.vector("Normal", c, "normal")]

            def change(event, name=z.name, fill=fill):
                self.set_role(name, event.new)
                fill()
            role.param.watch(change, "value")
            fill()
            rows.append(pn.Row(role, plane, sizing_mode="stretch_width"))
        return rows

    def vector(self, name, data, key):
        w = pn.widgets.TextInput(name=name, value=", ".join("{:.8g}".format(v) for v in data[key]), min_width=110)

        def change(event):
            try:
                v = [float(a) for a in event.new.replace(";", ",").split(",")]
                if len(v) != 3:
                    raise ValueError
            except ValueError:
                self.app.notify("warning", name + ": give three numbers, separated by commas")
                w.value = ", ".join("{:.8g}".format(a) for a in data[key])
                return
            if v != data[key]:
                data[key] = v
                self.changed()
        w.param.watch(change, "value")
        return w

    def flow_inputs(self):
        s = self.app.case.pre_cfd
        self.order = pn.widgets.Select(name="Order in time", options={"First": 1, "Second": 2}, value=s["order"],
                                       disabled=s["time"] == "steady")
        time = pn.widgets.Select(name="Time in the CoCoNuT simulation", value=s["time"],
                                 options={"Unsteady (time steps)": "unsteady", "Steady": "steady"})
        self.time_note = md("")

        def set_time(event):
            self.order.disabled = event.new == "steady"
            self.set("time", event.new)
        time.param.watch(set_time, "value")
        self.watch(self.order, "order")
        turbulence = self.watch(pn.widgets.Select(name="Turbulence model", value=s["turbulence"], options={
            v: k for k, v in fluent_setup.TURBULENCE.items()}), "turbulence")
        return [pn.Row(time, self.order, turbulence, sizing_mode="stretch_width"), self.time_note,
                pn.Row(self.real("Speed V (m/s)", "speed"), self.real("Angle of attack (deg)", "alpha"),
                       self.real("Turbulence intensity (%)", "intensity"),
                       self.real("Viscosity ratio", "viscosity_ratio"), sizing_mode="stretch_width"),
                pn.Row(self.real("Density (kg/m3)", "rho"), self.real("Viscosity mu (Pa s)", "mu"),
                       self.watch(pn.widgets.Select(name="Pressure-velocity coupling", value=s["coupling"], options={
                           "Coupled": "coupled", "SIMPLE": "simple", "SIMPLEC": "simplec", "PISO": "piso"}), "coupling"),
                       self.watch(pn.widgets.Select(name="Pressure scheme", value=s["pressure_scheme"], options={
                           "Second order": "second-order", "Standard": "standard", "PRESTO!": "presto"}),
                           "pressure_scheme"), sizing_mode="stretch_width"),
                pn.Row(self.watch(pn.widgets.Select(name="Momentum and turbulence schemes", value=s["upwind"], options={
                    "Second-order upwind": 2, "First-order upwind": 1}), "upwind"),
                    self.real("Residual criterion", "residual"), sizing_mode="stretch_width")]

    def smoothing_inputs(self):
        s = self.app.case.pre_cfd["smoothing"]
        method = pn.widgets.Select(name="Smoothing", value=s["method"], options={"Diffusion": "diffusion",
                                                                                "Spring": "spring"})
        function = pn.widgets.Select(name="Diffusion coefficient from", value=s["function"], options={
            "Boundary distance": "boundary-distance", "Cell volume": "cell-volume"})
        parameter = Real("Diffusion parameter alpha", s["parameter"], lambda v: self.set("parameter", v, s))
        spring = Real("Spring constant factor", s["spring_factor"], lambda v: self.set("spring_factor", v, s))
        iterations = number("Most iterations", s["max_iter"], start=1, step=10, integer=True)

        def visible():
            function.visible = parameter.visible = method.value == "diffusion"
            spring.visible = method.value == "spring"
        method.param.watch(lambda e: (self.set("method", e.new, s), visible()), "value")
        self.watch(function, "function", s)
        self.watch(iterations, "max_iter", s)
        visible()
        return [pn.Row(method, function, parameter, spring, iterations, sizing_mode="stretch_width")]

    def make_section(self):
        s = self.app.case.pre_cfd
        self.make_btn = pn.widgets.Button(name="Make Fluent case", button_type="success", width=170, sizing_mode="fixed")
        self.enough_btn = pn.widgets.Button(name="Stop iterating", button_type="warning", width=130, sizing_mode="fixed")
        self.abort_btn = pn.widgets.Button(name="Abort", button_type="danger", width=80, sizing_mode="fixed")
        self.make_btn.on_click(lambda e: self.make())
        self.enough_btn.on_click(lambda e: self.enough())
        self.abort_btn.on_click(lambda e: self.abort())
        self.steps_text = md("")
        self.make_status = md("", align="center")
        self.residuals = Lines("Residuals of the steady flow", "iteration", "scaled residual", log=True, include=1.0)
        self.forces = md("")
        self.preview_box = pn.Column(sizing_mode="stretch_width")             # the flow on the output planes
        self.preview_key = None
        self.journal = Code("scheme")
        self.added = Code("scheme", height=260)
        card = pn.Card(self.journal, title="Fluent journal of this step", collapsed=True, sizing_mode="stretch_width",
                       margin=(5, 10))
        added = pn.Card(md(
            "Not in the case made here: at the start of every simulation, CoCoNuT compiles its functions and makes the "
            "dynamic mesh zones of the FSI surfaces, which follow the displacement it gets from the structure (or the "
            "imposed motion). " + links.markdown("fluent-dyn") + ", " + links.markdown("fluent-udf")), self.added,
            title="Added by CoCoNuT for the FSI surfaces", collapsed=True, sizing_mode="stretch_width", margin=(5, 10))
        card.param.watch(lambda e: self.show_journal(), "collapsed")
        added.param.watch(lambda e: self.show_journal(), "collapsed")
        self.journal_card, self.added_card = card, added
        self.shown = None
        return [self.steps_text,
                pn.Row(self.watch(number("Steady iterations (most)", s["steady_iterations"], start=0, step=50,
                                         integer=True), "steady_iterations"),
                       self.watch(pn.widgets.Select(name="Fluent version", options=solvers.versions("fluent"),
                                                    value=s["version"]), "version"),
                       self.watch(number("Cores", s["cores"], start=1, end=os.cpu_count(), integer=True), "cores"),
                       sizing_mode="stretch_width"),
                self.checks, pn.Row(self.make_btn, self.enough_btn, self.abort_btn, self.make_status,
                                    sizing_mode="stretch_width"),
                self.log.pane, self.residuals.pane, self.forces, self.preview_box, card, added]

    def output_section(self):
        s = self.app.case.pre_cfd
        intro = md(
            "During the CoCoNuT simulation Fluent writes the flow on these planes every chosen number of time steps, in "
            "`CFD/planes/<plane>_timestep<k>.csv` of the run (one row per point: coordinates and quantities), for "
            "**POST \u2013 Flow on a plane** or your own scripts. The planes are part of the Fluent case made in step 5, "
            "which also writes the initial flow on them, with the same quantities: choose the planes before making the "
            "case, or make it again after a change.")
        self.planes_box = pn.Column(sizing_mode="stretch_width")
        self.fill_planes()
        add = pn.widgets.Button(name="Add plane", button_type="light", width=120, sizing_mode="fixed")
        add.on_click(lambda e: self.add_plane())
        self.quantities = pn.widgets.MultiChoice(name="Quantities", options=self.quantity_options(),
                                                 value=list(s["output"]["quantities"]), sizing_mode="stretch_width")
        self.quantities.param.watch(lambda e: self.set("quantities", list(e.new), s["output"]), "value")
        every = self.watch(number("Every (time steps)", s["output"]["every"], start=1, integer=True, width=170,
                                  sizing_mode="fixed"), "every", s["output"])
        self.output_info = md("")
        return [intro, self.planes_box, add, pn.Row(self.quantities, every, sizing_mode="stretch_width"),
                self.output_info]

    def quantity_options(self):
        s = self.app.case.pre_cfd
        names = [q for q in outputs.QUANTITIES if q in outputs.available(s["turbulence"]) or q in s["output"]["quantities"]]
        names += [q for q in s["output"]["quantities"] if q not in names]
        return {"{} ({})".format(*outputs.QUANTITIES[q]) if q in outputs.QUANTITIES else q: q for q in names}

    def fill_planes(self):
        planes = self.app.case.pre_cfd["planes"]
        self.planes_box.objects = [self.plane_row(p) for p in planes] or [md(
            "No output planes: Fluent writes no flow fields during the simulation. (The forces and the data on the FSI "
            "surfaces are always saved.)")]

    def plane_row(self, plane):
        k = outputs.axis(plane["normal"])
        name = pn.widgets.TextInput(name="Name", value=plane["name"], width=150, sizing_mode="fixed")
        kind = pn.widgets.Select(name="Plane", options=KINDS, value="xyz"[k] if k is not None else "custom", width=170,
                                 sizing_mode="fixed")
        details = pn.Row(sizing_mode="stretch_width")
        remove = pn.widgets.Button(name="Remove", button_type="light", width=90, sizing_mode="fixed", align="end")

        def fill():
            if kind.value == "custom":
                details.objects = [self.vector("Point (m)", plane, "point"), self.vector("Normal", plane, "normal")]
            else:
                j = "xyz".index(kind.value)
                details.objects = [Real("{} (m)".format(kind.value), plane["point"][j],
                                        lambda v: self.set_point(plane, j, v), width=150, sizing_mode="fixed")]

        def rename(event):
            new = event.new.strip().lower().replace(" ", "_")
            if new != plane["name"]:
                plane["name"] = new
                self.changed()

        def change_kind(event):
            if event.new != "custom":
                j = "xyz".index(event.new)
                plane["normal"] = [1.0 if i == j else 0.0 for i in range(3)]
                self.changed()
            fill()
        name.param.watch(rename, "value")
        kind.param.watch(change_kind, "value")
        remove.on_click(lambda e: self.remove_plane(plane))
        fill()
        return pn.Row(name, kind, details, remove, sizing_mode="stretch_width")

    def set_point(self, plane, j, value):
        if plane["point"][j] != value:
            plane["point"][j] = value
            self.changed()

    def add_plane(self):
        planes = self.app.case.pre_cfd["planes"]
        planes.append(outputs.default_plane(self.app.case, self.app.mesh(), len(planes)))
        self.changed()
        self.fill_planes()

    def remove_plane(self, plane):
        planes = self.app.case.pre_cfd["planes"]
        planes[:] = [p for p in planes if p is not plane]
        self.changed()
        self.fill_planes()

    def output_text(self):
        case = self.app.case
        s = case.pre_cfd
        if not s["planes"]:
            return ""
        text = "Fluent writes {} on {} every {} time steps.".format(
            ", ".join(outputs.chosen(case)) or "nothing",
            "; ".join("**{}** ({})".format(p["name"], outputs.describe(p)) for p in s["planes"]),
            s["output"]["every"])
        initial = outputs.initial_files(case)
        if all(p["name"] in initial for p in s["planes"]):
            one = sum(outputs.export_bytes(outputs.rows(initial[p["name"]]), len(outputs.chosen(case)))
                      for p in s["planes"])
            text += " Points: {}; about {} per export".format(", ".join(
                "{} {:,}".format(p["name"], outputs.rows(initial[p["name"]])) for p in s["planes"]),
                outputs.size_text(one))
            p = self.app.params
            if p and p.get("settings", {}).get("number_of_timesteps"):
                total, exports = outputs.estimate(case, p["settings"]["number_of_timesteps"])
                text += ", about {} for the {} time steps of SIM0 ({} exports)".format(
                    outputs.size_text(total), p["settings"]["number_of_timesteps"], exports)
            text += "."
        return text

    def show_preview(self):
        '''The initial flow on the output planes, written with the case, under the residuals and forces.'''
        initial = outputs.initial_files(self.app.case)
        key = (tuple((n, os.path.getmtime(f)) for n, f in initial.items() if os.path.isfile(f)),
               tuple(outputs.chosen(self.app.case)))
        if key == self.preview_key:
            return
        self.preview_key = key
        if not initial:
            self.preview_box.objects = []
            return
        title = md("**Initial flow on the output planes**", margin=(15, 10, 5, 10))
        first = outputs.PlaneData(next(iter(initial.values())))
        choices = outputs.options(first.data, self.app.case.pre_cfd)
        if not choices:
            self.preview_box.objects = [title, md("No quantities in `{}`: choose them in step 4 and make the case "
                                                  "again.".format(os.path.basename(first.path)))]
            return
        written = [q for q in outputs.QUANTITIES if q in first.data]
        if written != outputs.chosen(self.app.case):
            title.show("**Initial flow on the output planes** – written with {}; make the case again for the quantities "
                       "chosen now ({})".format(", ".join(written) or "no quantities",
                                                ", ".join(outputs.chosen(self.app.case)) or "none"))
        wing = outputs.wing_box(self.app.case, self.app.mesh())
        plane = pn.widgets.Select(name="Plane", options=list(initial), width=170, sizing_mode="fixed")
        quantity = pn.widgets.Select(name="Quantity", options=choices, value=next(
            (v for v in choices.values() if v == outputs.CP), next(iter(choices.values()))), width=300,
            sizing_mode="fixed")
        view = pn.widgets.Select(name="View", options=list(outputs.VIEWS), width=170, sizing_mode="fixed")
        can = outputs.has_arrows(first)
        arrows = pn.widgets.Checkbox(name="Arrows: velocity in the plane" if can else
                                     "Arrows: need the velocity components in the plane", value=can, disabled=not can,
                                     align="end")
        picture = pn.Column(sizing_mode="stretch_width")
        message = md("")

        def draw(*_):
            path, settings = initial.get(plane.value), dict(self.app.case.pre_cfd)
            message.show("Drawing ...")

            def job():
                data = outputs.PlaneData(path)
                if quantity.value not in data.data and quantity.value != outputs.CP:
                    raise ValueError("{} is not in {}".format(quantity.value, os.path.basename(path)))
                return outputs.picture([data], quantity.value, settings, arrows.value,
                                       ["{}: initial flow".format(plane.value)], view.value, wing)

            def done(fig, error):
                message.show("✖ {}".format(error) if error else "From `{}`".format(
                    os.path.relpath(path, self.app.case.folders.root)))
                picture.objects = [] if error else [pn.pane.Matplotlib(fig, dpi=110, tight=True, format="png",
                                                                       sizing_mode="scale_width", max_width=900)]
            self.app.run_background(job, done)
        for w in (plane, quantity, view, arrows):
            w.param.watch(draw, "value")
        self.preview_box.objects = [title, pn.Row(plane, quantity, view, arrows, sizing_mode="stretch_width"), message,
                                    picture]
        draw()

    def copy_section(self):
        self.copy_btn = pn.widgets.Button(name="Copy to SIM0", button_type="success", width=180, sizing_mode="fixed")
        self.copy_btn.on_click(lambda e: self.copy())
        self.overwrite = pn.widgets.Checkbox(name="Overwrite the files in SIM0", value=False, visible=False)
        self.copy_status = md("", align="center")
        self.update_status()
        return [pn.Row(self.copy_btn, self.copy_status, sizing_mode="stretch_width"), self.overwrite]

    # ---------------- edits ---------------- #
    def watch(self, widget, key, data=None):
        widget.param.watch(lambda e: self.set(key, e.new, data) if e.new is not None else None, "value")
        return widget

    def real(self, name, key):
        return Real(name, self.app.case.pre_cfd[key], lambda v: self.set(key, v))

    def set(self, key, value, data=None):
        data = self.app.case.pre_cfd if data is None else data
        if data[key] != value:
            data[key] = value
            self.changed()

    def set_role(self, name, role):
        s, mesh = self.app.case.pre_cfd, self.app.mesh()
        s["fsi_surfaces"] = [n for n in mesh.names() if n in s["fsi_surfaces"] and n != name or n == name and role == "fsi"]
        s["zones"].pop(name, None)
        if role == "plane":
            plane = mesh.plane(name)
            if plane is None:
                self.app.notify("warning", name + " is not flat; give a point and a normal yourself")
                plane = [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]
            s["zones"][name] = {"type": "plane", "point": plane[0], "normal": plane[1]}
        elif role != "fsi":
            s["zones"][name] = {"type": role}
        self.changed()

    def new_mesh(self, name):
        self.app.case.pre_cfd["mesh"] = name
        self.app.changed()
        self.app.show_step()

    def propose(self):
        self.app.case.pre_cfd.update(cases.proposal(self.app.mesh()))
        self.app.changed()
        self.app.show_step()

    def changed(self):
        self.app.changed()
        self.refresh()
        self.update_status()

    # ---------------- texts that follow the inputs ---------------- #
    def refresh(self):
        case, mesh = self.app.case, self.app.mesh()
        s = case.pre_cfd
        self.checks.show(problem_text(fluent_setup.problems(case, mesh), "The settings are complete."))
        self.view3d.show(mesh, {z.name: role_of(s, z.name) for z in mesh.zones}, s["planes"])
        q = 0.5 * s["rho"] * s["speed"] ** 2
        text = "Kinematic viscosity {:.3g} m\u00b2/s, dynamic pressure {:.4g} Pa".format(s["mu"] / s["rho"], q)
        chord = mesh.references.get("length")
        if chord:
            text += ", Re = {:,.0f} (chord {:g} m)".format(s["rho"] * s["speed"] * chord / s["mu"], chord)
            nu = mesh.references.get("viscosity", 0) / mesh.references.get("density", 1)
            if nu and abs(nu * s["rho"] / s["mu"] - 1) > 0.01:
                text += ". mshGen made the mesh for \u03bd = {:.3g} m\u00b2/s (Re = {:,.0f}).".format(
                    nu, s["speed"] * chord / nu)
        self.derived.show(text)
        unsteady = s["time"] == "unsteady"
        self.time_note.show(
            "The CoCoNuT simulation runs this case **{}**. The steady calculation of step 5 only gives the flow at the "
            "start.".format("unsteady, {} order in time".format("first" if s["order"] == 1 else "second")) if unsteady
            else "The CoCoNuT simulation runs this case **steady**: every coupling iteration continues the steady "
                 "iterations.")
        n = s["steady_iterations"]
        first = ("computes a **steady** flow with the settings above (at most {} iterations; fewer if the residuals "
                 "drop below {:g})".format(n, s["residual"]) if n else "starts from a **uniform** flow (no steady "
                                                                         "iterations)")
        self.steps_text.show(
            "Fluent reads the mesh, sets the flow, {}, {}adds the dynamic mesh of the other surfaces, {}writes the case "
            "and data file. CoCoNuT starts from this flow.".format(
                first, "switches the case to **unsteady**, " if unsteady else "",
                "makes the output planes of step 4 and writes this flow on them, " if s["planes"] else "and "))
        if hasattr(self, "quantities"):
            self.quantities.options = self.quantity_options()
            self.output_info.show(self.output_text())

    def show_journal(self):
        if not self.journal_card.collapsed:
            self.journal.show(fluent_setup.journal(self.app.case, self.app.mesh()))
        if not self.added_card.collapsed:
            p = self.app.params
            self.added.show(fluent_setup.coconut_part(self.app.case, p["settings"]["delta_t"] if p else None))

    # ---------------- Fluent run and copy ---------------- #
    def make(self):
        case, mesh = self.app.case, self.app.mesh()
        errors = [t for level, t in fluent_setup.problems(case, mesh) if level == "error"]
        if errors:
            self.app.notify("error", errors[0])
            return
        self.app.save()
        try:
            fluent_setup.start(case, mesh)
        except Exception as e:  # noqa: BLE001
            self.app.notify("error", "Fluent was not started: {}".format(e))
            return
        self.reader = None
        self.update_status()
        self.app.update_status()

    def enough(self):
        if fluent_setup.status(self.app.case) == "running":
            fluent_setup.stop_iterating(self.app.case)
        self.update_status()

    def abort(self):
        runner.stop(fluent_setup.setup_folder(self.app.case))
        self.update_status()
        self.app.update_status()

    def copy(self):
        case, overwrite = self.app.case, self.overwrite.value
        if fluent_setup.status(case, self.app.mesh()) != "ok":
            self.app.notify("error", "Make the Fluent case first (step 5)")
            return
        self.copy_btn.disabled = True
        self.copy_status.show("Copying ...")

        def done(_, error):
            self.copy_btn.disabled = False
            self.overwrite.value = False
            self.app.notify("error" if error else "success", str(error) if error else "Copied to SIM0")
            if not error:
                self.app.after_copy()
            self.update_status()
            self.app.update_status()
        self.app.run_background(lambda: sim.copy_cfd(case, overwrite), done)

    def update_status(self):
        case = self.app.case
        state = fluent_setup.status(case, self.app.mesh())
        folder = fluent_setup.setup_folder(case)
        text = STATUS[state]
        if self.reader is None:
            self.reader = monitor.FluentLog(os.path.join(folder, "setup.log"))
        self.reader.update()
        steady = self.reader.stage == "initial flow" and self.reader.ended is None
        stopping = fluent_setup.stop_requested(case)
        if state == "running":
            text = "\u25b6 Fluent is running: {}, {}".format(self.reader.stage or "starting",
                                                             duration(runner.elapsed(folder)))
            if self.reader.count:
                text += ", iteration {} of at most {}".format(self.reader.count, case.pre_cfd["steady_iterations"])
            if stopping and steady:
                text += ". Stopping the iterations after this block of {}; then the case is written.".format(
                    fluent_setup.BLOCK)
        elif state == "failed" and self.reader.errors:
            text += " " + "; ".join(self.reader.errors[:3])
        elif runner.state(folder) in ("failed", "stopped") and state != "failed":
            text += " This case is from before: the last attempt {}.".format(
                "was aborted" if runner.state(folder) == "stopped" else "failed")
        self.make_status.show(text)
        self.make_btn.disabled, self.abort_btn.disabled = state == "running", state != "running"
        self.enough_btn.disabled = not (state == "running" and steady and self.reader.count and not stopping)
        self.log.show(fluent_log(runner.tail(os.path.join(folder, "setup.log"), 400)))
        if self.reader.residuals:
            self.residuals.show({n: (range(1, len(v) + 1), v) for n, v in self.reader.residuals.items()})
        self.forces.show(self.force_text())
        if hasattr(self, "preview_box") and state != "running":
            self.show_preview()
        if not self.copy_btn.disabled:
            copied = sim.copy_state(case)
            self.copy_status.show(COPY[copied])
            self.overwrite.visible = copied == "changed"

    def force_text(self):
        f = self.reader.forces.get(0, {})
        if not {"lift", "drag"} <= set(f):
            return ""
        lift, drag = f["lift"][2], f["drag"][2]
        text = "Steady flow{}, FSI surfaces: lift {:.4g} N, drag {:.4g} N".format(
            " ({} iterations, {})".format(self.reader.count, ENDED[self.reader.ended]) if self.reader.ended in ENDED
            else "", lift, drag)
        s, area = self.app.case.pre_cfd, self.app.mesh().references.get("area")
        if area:
            q = 0.5 * s["rho"] * s["speed"] ** 2
            text += "; C<sub>L</sub> = {:.4g}, C<sub>D</sub> = {:.4g} (area {:g} m\u00b2, of the mesh file)".format(
                lift / q / area, drag / q / area, area)
        return text

    def poll(self):
        folder = fluent_setup.setup_folder(self.app.case)
        running = runner.state(folder) == "running"
        if running or self.shown != runner.state(folder):
            self.shown = runner.state(folder)
            if self.app.mesh() is not None and hasattr(self, "copy_btn"):
                self.update_status()
                if not running:
                    self.app.update_status()
