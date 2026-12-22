'''
test_core.py: tests of core/ and the help texts, on a tiny mesh in a temporary folder (never in cases/)

    python tests/test_core.py                       a few seconds, without solvers
    COCONUT_GUI_FLUENT=1 python tests/test_core.py  also makes the Fluent case and runs CoCoNuT, about 75 s
'''
import datetime
import glob
import json
import math
import os
import re
import shutil
import sys
import tempfile
import time
import unittest

import numpy as np

GUI = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TMP = tempfile.TemporaryDirectory(prefix="coconut_gui_test_")
os.environ["COCONUT_GUI_CASES"] = TMP.name                  # before core.paths is imported
sys.path[:0] = [GUI, os.path.join(GUI, "tests")]
import box_mesh  # noqa: E402

from core import case as C  # noqa: E402
from core import dummy, fluent_setup, links, monitor, msh, outputs, paths, post, runner, sim, stamp  # noqa: E402
from core import parameters as P  # noqa: E402

WING = ["wingdown", "wingtip", "wingup"]


def new_case(name, **settings):
    '''Case with the tiny mesh and the proposed settings.'''
    case = C.Case.create(name)
    box_mesh.write(os.path.join(case.folders.pre_cfd, "box.msh"))
    case = C.Case.load(name)
    mesh = msh.load(case.mesh_file())
    case.pre_cfd.update(C.proposal(mesh))
    case.pre_cfd.update(settings)
    case.save()
    return case, mesh


def contents(folder):
    '''{file: (contents, time of change)} of a folder.'''
    out = {}
    for d, _, files in os.walk(folder):
        for f in files:
            with open(os.path.join(d, f), "rb") as g:
                out[os.path.relpath(os.path.join(d, f), folder)] = (g.read(), os.stat(g.name).st_mtime_ns)
    return out


def wait(folder, seconds):
    end = time.time() + seconds
    while runner.state(folder) == "running" and time.time() < end:
        time.sleep(0.2)
    return runner.state(folder)


class TestLinks(unittest.TestCase):

    def test_text_is_found(self):
        missing = [key for key in links.LINKS if links.line_of(key) is None]
        self.assertEqual(missing, [], "text of these links is no longer in the CoCoNuT file")

    def test_keys_in_texts(self):
        for f in glob.glob(os.path.join(GUI, "help", "*.md")) + glob.glob(os.path.join(GUI, "*", "*.py")):
            if os.path.basename(f) in ("links.py", "test_core.py"):
                continue
            with open(f) as g:
                for key in re.findall(r"\{link:([\w-]+)\}", g.read()):
                    self.assertIn(key, links.LINKS, f)

    def test_only_sources(self):
        self.assertIn("class", links.source("coupling_components/solver_wrappers/fluent/fluent.py")[1])
        private = os.path.join(TMP.name, "link.json")
        os.symlink(os.path.join(GUI, ".private", "users.json"), private)
        for bad in ("../../../../../etc/passwd", "/etc/passwd", "GUI_ai/.private/users.json", ".git/config", private,
                    "GUI_ai/../GUI_ai/.private/users.json", "cases/Pazi/case.json", "examples", None, ""):
            with self.assertRaises(ValueError, msg=bad):
                links.source(bad)


class TestMeshAndCase(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.case, cls.mesh = new_case("Mesh")

    def test_zones(self):
        types = {z.name: z.type for z in self.mesh.zones}
        self.assertEqual(types, {"inlet": "velocity-inlet", "outlet": "pressure-outlet", "symroot": "symmetry",
                                 "symtip": "symmetry", "wingup": "wall", "wingdown": "wall", "wingtip": "wall"})
        self.assertEqual(self.mesh.dimensions, 3)

    def test_plane(self):
        point, normal = self.mesh.plane("symroot")
        self.assertAlmostEqual(point[1], 0.0)
        self.assertAlmostEqual(abs(normal[1]), 1.0)
        self.assertIsNone(self.mesh.plane("inlet"))
        self.assertEqual(self.mesh.touching(WING), ["symroot"])

    def test_proposal(self):
        s = self.case.pre_cfd
        self.assertAlmostEqual(s["speed"], 50.0, 3)
        self.assertAlmostEqual(s["alpha"], 4.0, 3)
        self.assertEqual(sorted(s["fsi_surfaces"]), WING)
        self.assertEqual({k: v["type"] for k, v in s["zones"].items()},
                         {"symroot": "plane", "symtip": "stationary", "inlet": "stationary", "outlet": "stationary"})

    def test_names(self):
        for bad in ("", "..", "../x", "a b", "a/b", "a;b", "$(x)"):
            self.assertFalse(paths.valid_name(bad), bad)
        self.assertTrue(paths.valid_name("bending_0.02-m"))


class TestFluentSetup(unittest.TestCase):

    def test_journal(self):
        case, mesh = new_case("Journal")
        for turbulence in fluent_setup.EQUATIONS:
            for method in ("diffusion", "spring"):
                case.pre_cfd["turbulence"] = turbulence
                case.pre_cfd["smoothing"]["method"] = method
                self.assertEqual([p for p in fluent_setup.problems(case, mesh) if p[0] == "error"], [])
                text = fluent_setup.journal(case, mesh)
                self.assertIn("zones/create symroot deforming plane", text)
                self.assertNotIn("zones/create wing", text)             # CoCoNuT makes the zones of the FSI surfaces
                self.assertIn("/define/models/viscous/{} y".format(turbulence), text)
                self.assertIn('(file-exists? "{}")'.format(fluent_setup.STOP), text)    # steady iterations in blocks
        u = re.search(r"velocity-inlet inlet no yes yes no 0 yes no (\S+) no (\S+) no (\S+)", text).groups()
        for a, b in zip(u, (50 * math.cos(math.radians(4)), 0, 50 * math.sin(math.radians(4)))):
            self.assertAlmostEqual(float(a), b, 6)

    def test_coconut_part(self):
        '''The commands CoCoNuT adds, read from its fluent.jou: one dynamic mesh zone per FSI surface.'''
        case, _ = new_case("Added")
        text = fluent_setup.coconut_part(case, 2e-4)
        for name in WING:
            self.assertIn("zones create {} user-defined".format(name), text)
        self.assertIn("compiled-functions compile", text)
        self.assertIn("time-step 0.0002", text)
        case.pre_cfd["time"] = "steady"
        self.assertNotIn("time-step", fluent_setup.coconut_part(case))

    def test_problems(self):
        case, mesh = new_case("Problems")
        case.pre_cfd["zones"]["symroot"] = {"type": "stationary"}
        self.assertIn("warning", [p[0] for p in fluent_setup.problems(case, mesh)])
        case.pre_cfd["fsi_surfaces"] = ["inlet"]
        self.assertIn("error", [p[0] for p in fluent_setup.problems(case, mesh)])


class TestOutputs(unittest.TestCase):
    '''The output planes: Fluent commands, checks, files and pictures.'''

    def planes(self, case, mesh):
        for n in range(2):
            case.pre_cfd["planes"].append(outputs.default_plane(case, mesh, n))
        case.pre_cfd["planes"].append({"name": "tilted", "point": [0.05, 0.25, 0.0], "normal": [0.0, 1.0, 1.0]})

    def test_commands(self):
        case, mesh = new_case("Outputs")
        before = fluent_setup.request(case, mesh)
        self.assertNotIn("planes", before["settings"])                # cases made before the planes stay up to date
        self.assertNotIn("output planes", fluent_setup.journal(case, mesh))
        self.planes(case, mesh)
        self.assertEqual([(p["name"], p["normal"]) for p in case.pre_cfd["planes"]],
                         [("section", [0.0, 1.0, 0.0]), ("wake", [1.0, 0.0, 0.0]), ("tilted", [0.0, 1.0, 1.0])])
        self.assertAlmostEqual(case.pre_cfd["planes"][1]["point"][0], 0.125)   # a quarter chord behind the wing
        self.assertNotEqual(fluent_setup.request(case, mesh), before)
        made = fluent_setup.request(case, mesh)
        case.pre_cfd["output"].update(every=3, quantities=["pressure", "q-criterion"])
        self.assertEqual(fluent_setup.request(case, mesh), made)          # quantities: parameters.json, not the case
        text = fluent_setup.journal(case, mesh)
        for line in ("/surface/plane-surface section zx-plane 0.25", "/surface/plane-surface wake yz-plane 0.125",
                     "/surface/iso-surface y-coordinate section_wall wingdown wingtip wingup () () 0.25 ()",
                     '/file/export/ascii "planes/wall/section_initial.csv" section_wall () yes ()',   # coordinates
                     "/surface/plane-surface tilted point-and-normal 0.05 0.25 0 normal 0 1 1",
                     '/file/export/ascii "planes/wake_initial.csv" wake () yes pressure q-criterion () no'):  # as chosen
            self.assertIn(line + "\n", text)
        self.assertLess(text.index("output planes"), text.index("/file/write-case-data"))
        commands = P.timestep_commands(case)
        self.assertIn("(modulo (%rpgetvar 'udf/timestep) 3)", commands)
        self.assertIn('\\"planes/tilted_timestep~a.csv\\" tilted () yes pressure q-criterion () no', commands)
        self.assertIn('\\"planes/wall/wake_timestep~a.csv\\" wake_wall () yes ()', commands)
        self.assertNotIn("tilted_wall", commands)                       # no cut with the wing for tilted planes
        self.assertEqual(outputs.in_commands(commands), (["section", "wake", "tilted"], 3))
        self.assertEqual(commands.count("("), commands.count(")"))
        self.assertEqual(outputs.in_commands(P.force_commands(WING, 0.0)), ([], None))
        self.assertEqual([p for p in fluent_setup.problems(case, mesh) if p[0] == "error"], [])

    def test_problems(self):
        case, mesh = new_case("OutputProblems", turbulence="spalart-allmaras")
        self.planes(case, mesh)
        case.pre_cfd["planes"] += [{"name": "inlet", "point": [5.0, 0, 0], "normal": [1.0, 0, 0]},
                                   {"name": "Bad name", "point": [0.0, 0, 0], "normal": [0.0, 0, 0]},
                                   {"name": "wake", "point": [0.2, 0, 0], "normal": [1.0, 0, 0]}]
        case.pre_cfd["output"]["quantities"] = ["pressure", "turb-kinetic-energy"]
        text = " ".join(m for level, m in fluent_setup.problems(case, mesh) if level == "error")
        for part in ("has a zone with this name", "lower-case letters", "does not cut the mesh", "normal is zero",
                     "Two output planes are called wake", "so not written: turb-kinetic-energy"):
            self.assertIn(part, text)
        self.assertEqual(outputs.chosen(case), ["pressure"])           # the unknown name is never sent to Fluent
        self.assertNotIn("turb-kinetic-energy", P.timestep_commands(case))
        for model, names in outputs.TURBULENT.items():               # checked with Fluent 2025R2
            self.assertEqual(set(names) - set(outputs.QUANTITIES), set(), model)

    def test_files_and_picture(self):
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, "planes"))
            # a plane y = 0.3 with a hole like the section of a wing; points close together near the wall
            g = np.linspace(-1, 1, 61)
            x, z = (a.ravel() for a in np.meshgrid(g, 0.6 * g))
            keep = (x / 0.7) ** 2 + (z / 0.25) ** 2 > 1
            t = np.linspace(0, 2 * np.pi, 200, endpoint=False)
            rings = [(0.4 * r * np.cos(t), 0.06 * r * (1 + 3 * (r - 1)) * np.sin(t)) for r in np.linspace(1, 1.6, 10)]
            x = np.concatenate([x[keep]] + [r[0] for r in rings])
            z = np.concatenate([z[keep]] + [r[1] for r in rings])
            header = "nodenumber,    x-coordinate,    y-coordinate,    z-coordinate,        pressure,      x-velocity," \
                     "      y-velocity,      z-velocity"
            for step in (0, 4, 8):
                data = np.column_stack((np.arange(1, len(x) + 1), x, np.full(len(x), 0.3), z, -100 * np.exp(-x * x) + step,
                                        50 + 0 * x, 0 * x, np.sin(3 * x)))
                np.savetxt(os.path.join(d, "planes", "mid_timestep{}.csv".format(step)), data, delimiter=",",
                           header=header, comments="", fmt="%16.9E")
            found = outputs.files(d)
            self.assertEqual({k: list(v) for k, v in found.items()}, {"mid": [0, 4, 8]})
            self.assertEqual(outputs.nearest(list(found["mid"]), 5), 4)
            wall = np.column_stack((rings[0][0], np.full(len(t), 0.3), rings[0][1]))  # the cut with the wing
            os.makedirs(os.path.join(d, "planes", "wall"))
            np.savetxt(os.path.join(d, "planes", "wall", "mid_timestep8.csv"),
                       np.column_stack((np.arange(1, len(t) + 1), wall, 0 * t)), delimiter=",", comments="",
                       header="nodenumber,    x-coordinate,    y-coordinate,    z-coordinate,        pressure",
                       fmt="%16.9E")
            plane = outputs.PlaneData(found["mid"][8])
            self.assertEqual(len(plane.data["pressure"]), len(x))
            self.assertEqual(plane.wall.shape, (len(t), 3))
            self.assertIsNone(outputs.PlaneData(found["mid"][0]).wall)
            to_plane, texts, axes = outputs.project(plane.points())
            self.assertEqual((texts, axes), (("x (m)", "z (m)"), (0, 2)))
            uv = to_plane(plane.points())
            walls = outputs.on_wall(plane.points(), plane.wall)
            self.assertEqual(walls.sum(), len(t))
            finder = outputs.triangulation(uv[:, 0], uv[:, 1], walls).get_trifinder()
            self.assertEqual(finder(0.0, 0.0), -1)                     # the inside of the wing is left out
            self.assertNotEqual(finder(0.0, 0.08), -1)                 # the flow just above it is not
            self.assertNotEqual(finder(0.9, 0.5), -1)
            close = outputs.prepare(plane, "pressure", margin=0.25)["window"]
            self.assertAlmostEqual(close[0][0], -0.6)                  # chord 0.8 and a quarter of it
            self.assertGreater(close[1][1] - close[1][0], 0.4 * 1.2 - 1e-9)    # not flatter than 2.5 : 1
            fig = outputs.picture([plane, outputs.PlaneData(found["mid"][0])], outputs.CP, {"rho": 1.2, "speed": 10.0})
            self.assertEqual(len(fig.axes), 3)                         # two planes and one colour bar
            self.assertEqual(outputs.size_text(1234567), "1.23 MB")

    def test_polygon(self):
        square = outputs.polygon({"point": [0.5, 0.2, 0.5], "normal": [0.0, 1.0, 0.0]}, np.zeros(3), np.ones(3))
        self.assertEqual(len(square), 4)
        self.assertTrue(np.allclose(square[:, 1], 0.2))
        hexagon = outputs.polygon({"point": [0.5, 0.5, 0.5], "normal": [1.0, 1.0, 1.0]}, np.zeros(3), np.ones(3))
        self.assertEqual(len(hexagon), 6)
        self.assertEqual(len(outputs.polygon({"point": [2.0, 0, 0], "normal": [1.0, 0, 0]}, np.zeros(3), np.ones(3))), 0)


class TestParameters(unittest.TestCase):

    def test_from_pre(self):
        case, mesh = new_case("Parameters")
        p = P.new(case)
        self.assertEqual(P.differs_from_pre(case, p, mesh), [])
        p["my_key"] = 1                                                 # unknown keys and own values stay
        P.save(case, p)
        self.assertEqual(P.load(case), p)
        case.pre_cfd["fsi_surfaces"] = ["wingup"]
        self.assertIn("thread_names", P.differs_from_pre(case, p, mesh))
        P.take_over(case, p, mesh)
        s = P.wrapper(p, "fluent")["settings"]
        self.assertEqual([i["model_part"] for i in s["interface_input"]], ["wingup_nodes"])
        self.assertEqual(p["my_key"], 1)

    def test_checks(self):
        case, mesh = new_case("Checks")
        p = P.new(case)
        text = " ".join(m for _, m in P.problems(case, p, mesh))
        self.assertIn("missing", text)
        P.put(p, ["coupled_solver", "test_settings", "delta_t"], 0.05)
        P.wrapper(p, "fluent")["settings"].update(max_nodes_per_face=3, thread_names=["wingUp"])
        text = " ".join(m for _, m in P.problems(case, p, mesh))
        for part in ("given twice", "lower case", "not in the mesh"):
            self.assertIn(part, text)
        P.wrapper(p, "fluent")["settings"]["thread_names"] = WING
        self.assertIn("max_nodes_per_face", " ".join(m for _, m in P.problems(case, p, mesh)))

    def test_planes_in_the_copied_case(self):
        '''The exports name planes; the Fluent case in SIM0 must have them.'''
        case, mesh = new_case("PlaneChecks")
        case.pre_cfd["planes"].append(outputs.default_plane(case, mesh, 0))
        case.pre_cfd["output"]["every"] = 3
        p = P.new(case)
        self.assertIn("section_timestep~a.csv", P.wrapper(p, "fluent")["settings"]["end_of_timestep_commands"])
        os.makedirs(case.folders.sim0_cfd, exist_ok=True)
        C.write_json(os.path.join(case.folders.sim0_cfd, sim.COPIED), {"settings": {"time": "unsteady"}})
        text = " ".join(m for _, m in P.problems(case, p, mesh))
        self.assertIn("has no output plane section", text)
        self.assertIn("every 3 time steps, so not at the last one (20)", text)
        C.write_json(os.path.join(case.folders.sim0_cfd, sim.COPIED),
                     {"settings": {"time": "unsteady", "planes": case.pre_cfd["planes"]}})
        self.assertNotIn("has no output plane", " ".join(m for _, m in P.problems(case, p, mesh)))
        case.pre_cfd["output"]["every"] = 5
        self.assertIn("end_of_timestep_commands", P.differs_from_pre(case, p, mesh))
        P.take_over(case, p, mesh)
        self.assertEqual(outputs.in_commands(P.wrapper(p, "fluent")["settings"]["end_of_timestep_commands"])[1], 5)

    def test_same_structure_as_the_examples(self):
        '''Every key the GUI writes for FSI also exists in the tube example.'''
        with open(os.path.join(paths.REPO, "examples", "tube", "fluent3d_abaqus3d", "parameters.json")) as f:
            tube = json.load(f)
        case, _ = new_case("Tube")
        case.problem = "fsi"
        p = P.new(case)
        for kind in ("fluent", "abaqus"):
            extra = set(P.wrapper(p, kind)["settings"]) - set(P.wrapper(tube, kind)["settings"])
            self.assertLessEqual(extra, {"end_of_timestep_commands", "fluent_gui", "save_results"}, kind)


class TestMotion(unittest.TestCase):

    def test_motion(self):
        settings = dict(dummy.DEFAULTS, BENDING=0.02, TWIST=2.0, SPAN=0.5, STEPS=10)
        w = dummy.load(settings)["WingMotion"]()
        self.assertEqual(w.calculate_displacement(0.0, 0.0, 0.0, 10), [0.0, 0.0, 0.0])
        self.assertAlmostEqual(w.calculate_displacement(0.0, 0.5, 0.0, 10)[2], 0.02)
        self.assertAlmostEqual(w.calculate_displacement(0.0, 0.25, 0.0, 99)[2], 0.005)
        self.assertAlmostEqual(w.calculate_displacement(0.1, 0.5, 0.0, 10)[2], 0.02 - 0.1 * math.sin(math.radians(2)))
        x, z = 0.1, 0.01                                                # a rotation keeps the chord length
        d = w.calculate_displacement(x, 0.5, z, 10)
        self.assertAlmostEqual(math.hypot(x + d[0], z + d[2] - 0.02), math.hypot(x, z))
        bending, twist = dummy.tip(settings, [0, 5, 10, 20])
        np.testing.assert_allclose(bending, [0.0, 0.01, 0.02, 0.02], atol=1e-12)
        np.testing.assert_allclose(twist, [0.0, 1.0, 2.0, 2.0], atol=1e-9)

    def test_axis(self):
        '''The point of the twist axis: x and z place the axis, y is the root, where bending and twist start.'''
        settings = dict(dummy.DEFAULTS, BENDING=0.02, TWIST=3.0, SPAN=0.4, X_AXIS=0.05, Y_AXIS=0.1, Z_AXIS=0.01)
        w = dummy.load(settings)["WingMotion"]()
        self.assertEqual(w.calculate_displacement(0.3, 0.05, 0.0, 10), [0.0, 0.0, 0.0])     # inboard of the root
        self.assertAlmostEqual(w.calculate_displacement(0.05, 0.5, 0.01, 10)[2], 0.02)       # the axis at the tip
        self.assertAlmostEqual(w.calculate_displacement(0.05, 0.3, 0.01, 10)[2], 0.005)
        d = w.calculate_displacement(0.15, 0.5, 0.01, 10)                                  # 0.1 m behind the axis
        self.assertAlmostEqual(d[2], 0.02 - 0.1 * math.sin(math.radians(3.0)))
        bending, twist = dummy.tip(settings, [10])
        self.assertAlmostEqual(bending[0], 0.02)
        self.assertAlmostEqual(twist[0], 3.0)

    def test_swept_axis(self):
        '''An axis that is not along y: sections perpendicular to it, bending perpendicular to it and upward.'''
        sweep = math.radians(20)
        along = np.array([math.sin(sweep), math.cos(sweep), 0.0])
        settings = dict(dummy.DEFAULTS, BENDING=0.02, TWIST=3.0, SPAN=0.4, X_AXIS=0.05, Y_AXIS=0.0, Z_AXIS=0.01,
                        DX_AXIS=2 * along[0], DY_AXIS=2 * along[1], DZ_AXIS=0.0)       # any length
        w = dummy.load(settings)["WingMotion"]()
        root = np.array([0.05, 0.0, 0.01])
        tip = root + 0.4 * along
        np.testing.assert_allclose(w.calculate_displacement(*tip, 10), [0, 0, 0.02], atol=1e-12)
        np.testing.assert_allclose(w.calculate_displacement(*(root + 0.2 * along), 10), [0, 0, 0.005], atol=1e-12)
        chord = np.array([-math.cos(sweep), math.sin(sweep), 0.0])     # perpendicular to the axis, towards the nose
        p = tip + 0.1 * chord
        moved = p + np.array(w.calculate_displacement(*p, 10)) - tip - [0, 0, 0.02]
        self.assertAlmostEqual(np.linalg.norm(moved), 0.1)                       # a rotation of the section
        self.assertAlmostEqual(moved @ along, 0.0)
        self.assertAlmostEqual(math.degrees(math.asin(moved[2] / 0.1)), 3.0)    # nose up
        self.assertEqual(w.calculate_displacement(*(root - 0.1 * along + 0.05 * chord), 10), [0.0, 0.0, 0.0])
        bending, twist = dummy.tip(settings, [5, 10])
        np.testing.assert_allclose(bending, [0.01, 0.02], atol=1e-12)
        np.testing.assert_allclose(twist, [1.5, 3.0], atol=1e-9)
        tilted = dict(settings, DZ_AXIS=0.5)                                        # dihedral: bending tilts
        _, along, up, _ = dummy.frame(tilted)
        self.assertAlmostEqual(up @ along, 0.0)
        self.assertGreater(up[2], 0.9)

    def test_problems(self):
        '''The motion against the nodes of the FSI surfaces: Pazi from y = 0 to 0.55 m.'''
        nodes = np.array([[x, y, 0.0] for x in (0.0, 0.2) for y in np.linspace(0, 0.55, 12)])
        m = dict(dummy.DEFAULTS, BENDING=0.05, TWIST=5.0, SPAN=0.55)
        self.assertEqual(dummy.problems(m, nodes), [])
        self.assertEqual(dummy.problems(dict(m, BENDING=0.0, TWIST=0.0, Y_AXIS=1.0), nodes), [])
        (level, text), = dummy.problems(dict(m, Y_AXIS=1.0), nodes)              # the root point "0, 1, 0"
        self.assertEqual(level, "error")
        self.assertIn("No node of the FSI surfaces moves", text)
        self.assertEqual(dummy.tip(dict(m, Y_AXIS=1.0), [25], 0.55 - 1.0), ([0.0], [0.0]))
        (level, text), = dummy.problems(dict(m, DY_AXIS=-1.0), nodes)            # from the tip to the root
        self.assertEqual(level, "error")
        (level, text), = dummy.problems(dict(m, SPAN=0.5), nodes)
        self.assertEqual(level, "warning")
        self.assertIn("1.21 times the bending and 1.1 times the twist", text)
        self.assertEqual([p[0] for p in dummy.problems(dict(m, Y_AXIS=-0.1, SPAN=0.65), nodes)], ["warning"])
        self.assertIn("also the root of the wing moves", dummy.problems(dict(m, Y_AXIS=-0.1, SPAN=0.65), nodes)[0][1])
        self.assertIn("does not move", dummy.problems(dict(m, Y_AXIS=0.1, SPAN=0.45), nodes)[0][1])
        for direction, words in (((0, 0, 0), "is (0, 0, 0)"), ((0, 0.01, 1), "vertical")):
            (level, text), = dummy.problems(dict(m, BENDING=0.0, TWIST=0.0, **dict(zip(dummy.DIRECTION, direction))),
                                            nodes)                                 # the file would not even load
            self.assertEqual(level, "error")
            self.assertIn(words, text)

    def test_file_from_before_the_axis(self):
        '''Files written before the root (Y_AXIS) and the direction: root at y = 0, axis along y.'''
        with tempfile.TemporaryDirectory() as d:
            with open(dummy.path(d), "w") as f:
                f.write(dummy.MARK + "\nBENDING = 0.03\nTWIST = 1.0\nSPAN = 0.55\nX_AXIS = 0.02\nZ_AXIS = 0.0\n"
                        "class WingMotion:\n    pass\n")
            settings, own, classes = dummy.read(d)
            self.assertTrue(own)
            self.assertEqual([settings[k] for k in dummy.AXIS + dummy.DIRECTION], [0.02, 0.0, 0.0, 0.0, 1.0, 0.0])
            self.assertEqual(settings["BENDING"], 0.03)

    def test_file(self):
        with tempfile.TemporaryDirectory() as d:
            settings = dict(dummy.DEFAULTS, BENDING=0.03, SHAPE="sine")
            dummy.write(d, settings)
            self.assertEqual(dummy.read(d), (settings, True, ["WingMotion"]))
            with open(dummy.path(d), "w") as f:
                f.write("class Mine:\n    pass\n")
            self.assertEqual(dummy.read(d)[1:], (False, ["Mine"]))
            with self.assertRaises(RuntimeError):
                dummy.write(d, settings)


class TestMonitor(unittest.TestCase):

    def test_coconut_output(self):
        single = ["Time step   Norm x    Norm y", "1    0.0000e+00    2.3e+05     ", "2   1.0e-02   2.4e+05"]
        self.assertEqual(list(stamp.rows(single)), [(1, 1, 0.0, 2.3e5), (2, 1, 0.01, 2.4e5)])
        fsi = ["\tTime step 3", "1            1.5e-02", "2            1.0e-05"]
        self.assertEqual(list(stamp.rows(fsi)), [(3, 1, 0.015, None), (3, 2, 1e-5, None)])

    def test_fluent_log(self):
        text = "\n".join([
            "### timestep 1, iteration 1 ###",
            "  iter  continuity  x-velocity     time/iter",
            "    41  8.1151e-01  1.5410e-08  0:00:01   19", "    42  4.1190e-01  5.7554e-05  0:00:01   18",
            "### GUI forces drag", "Net   1.0 0.5 1.5 0.1 0.05 0.15",
            "WARNING: negative cell volume detected.", ""])
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "fluent.log")
            log = monitor.FluentLog(path)
            self.assertFalse(log.update())
            half = len(text) // 2
            for part, mode in ((text[:half], "w"), (text[half:], "a")):  # a log that grows in the middle of a line
                with open(path, mode) as f:
                    f.write(part)
                self.assertTrue(log.update())
            self.assertEqual(log.residuals, {"continuity": [0.81151, 0.4119], "x-velocity": [1.541e-08, 5.7554e-05]})
            with open(path, "a") as f:                                  # a new "solve iterate" repeats the last row
                f.write("  iter  continuity  x-velocity     time/iter\n"
                        "    42  4.1190e-01  5.7554e-05  0:00:01   18\n    43  2.0e-01  2.0e-05  0:00:01   17\n"
                        "### GUI steady flow: stopped\n")
            log.update()
            self.assertEqual(log.residuals["continuity"], [0.81151, 0.4119, 0.2])
            self.assertEqual((log.count, log.ended), (3, "stopped"))
            self.assertEqual(log.starts, [(0, 1, 1)])
            self.assertEqual(log.forces, {1: {"drag": (1.0, 0.5, 1.5)}})
            self.assertEqual(len(log.errors), 1)

    def test_progress(self):
        self.assertEqual(monitor.progress({0: 0.0, 1: 30.0, 2: 40.0, 3: 50.0}, 10), (3, 10.0, 70.0))
        self.assertEqual(monitor.progress({}, 10), (0, None, None))


class TestRun(unittest.TestCase):
    '''Launch and stop with a small script instead of CoCoNuT.'''

    def make(self, name, script):
        case, _ = new_case(name)
        P.save(case, P.new(case))
        with open(os.path.join(case.folders.sim0, "run_simulation.py"), "w") as f:
            f.write(script)
        return case

    def test_launch_keeps_sim0(self):
        case = self.make("Launch", "open('result', 'w').close()\nprint('1   0.0e+00   2.0e+05')\n")
        before = contents(case.folders.sim0)
        run = sim.launch(case, "first")
        folder = case.folders.run(run)
        self.assertEqual(wait(folder, 20), "finished")
        self.assertTrue(os.path.exists(os.path.join(folder, "result")))
        self.assertIn(1, monitor.step_times(os.path.join(folder, sim.TIMES)))
        self.assertEqual(contents(case.folders.sim0), before)
        self.assertEqual(case.folders.runs(), ["SIM_first"])
        with self.assertRaises(FileExistsError):
            sim.launch(case, "first")
        with self.assertRaises(ValueError):
            sim.launch(case, "../x")

    def test_failed(self):
        case = self.make("Failed", "raise RuntimeError('no')\n")
        folder = case.folders.run(sim.launch(case, "a"))
        self.assertEqual(wait(folder, 20), "failed")
        log = monitor.CoconutLog(os.path.join(folder, sim.LOG))
        log.update()
        self.assertEqual(log.errors, ["RuntimeError: no"])

    def test_stop(self):
        case = self.make("Stop", "import subprocess\nsubprocess.run(['sleep', '60'])\n")
        folder = case.folders.run(sim.launch(case, "a"))
        time.sleep(1)
        self.assertGreaterEqual(runner.stop(folder), 3)
        self.assertEqual(runner.state(folder), "stopped")
        self.assertEqual(runner.processes(folder), [])
        self.assertIn("Stopped from the GUI", runner.tail(os.path.join(folder, sim.LOG)))


def app_module():
    import app
    return app


class TestQuotes(unittest.TestCase):

    def test_quotes(self):
        from ui import quotes
        self.assertEqual(len(quotes.QUOTES), len(set(quotes.QUOTES)))
        self.assertLessEqual(max(len(q) for q in quotes.QUOTES), 170)                # two lines in the header
        days = {quotes.of_the_day(datetime.date(2027, 1, 1) + datetime.timedelta(d)) for d in range(len(quotes.QUOTES))}
        self.assertEqual(len(days), len(quotes.QUOTES))                              # each once, before any repeats


class TestApp(unittest.TestCase):
    '''The window without a browser.'''

    def open(self, name):
        a = app_module().App()
        a.case_select.value = name
        end = time.time() + 20
        while a.jobs and time.time() < end:
            time.sleep(0.05)
            a.poll()
        return a

    def test_new_case_is_filled_in(self):
        '''Also when the server has read the mesh before (page opened again before saving).'''
        case = C.Case.create("Aa_new")
        box_mesh.write(os.path.join(case.folders.pre_cfd, "box.msh"))
        for _ in range(2):
            a = self.open("Aa_new")
            self.assertAlmostEqual(a.case.pre_cfd["alpha"], 4.0, 3)
            self.assertEqual(sorted(a.case.pre_cfd["fsi_surfaces"]), WING)
            self.assertTrue(a.dirty())
            self.assertIn("unsaved", a.status.object)
        a.reload()
        self.assertEqual(sorted(a.case.pre_cfd["fsi_surfaces"]), WING)

    def test_undo_redo(self):
        new_case("Ad_undo", alpha=1.0)
        a = self.open("Ad_undo")
        self.assertTrue(a.undo_btn.disabled)
        for alpha in (2.0, 3.0):
            a.case.pre_cfd["alpha"] = alpha
            a.changed()
        a.case.problem = "fsi"
        a.changed()
        a.undo()
        self.assertEqual((a.case.problem, a.case.pre_cfd["alpha"]), ("single_cfd", 3.0))
        a.undo()
        a.undo()
        self.assertEqual(a.case.pre_cfd["alpha"], 1.0)
        self.assertTrue(a.undo_btn.disabled)
        self.assertFalse(a.dirty())
        a.redo()
        self.assertEqual(a.case.pre_cfd["alpha"], 2.0)
        a.case.pre_cfd["alpha"] = 5.0                                           # a new edit ends the redo list
        a.changed()
        self.assertTrue(a.redo_btn.disabled)
        a.create_params()                                                      # new settings: not an edit to undo
        a.undo()
        self.assertIsNotNone(a.params)
        self.assertEqual(a.case.pre_cfd["alpha"], 2.0)
        self.assertEqual(app_module().differences(a.snapshot(), a.history[-1]), "alpha = 1.0")

    def test_output_planes(self):
        '''Add and remove planes on the page of PRE, with undo.'''
        new_case("Ae_planes")
        a = self.open("Ae_planes")
        a.step_select.value = "PRE"
        page = a.page()
        page.add_plane()
        page.add_plane()
        self.assertEqual([p["name"] for p in a.case.pre_cfd["planes"]], ["section", "wake"])
        self.assertEqual(len(page.planes_box.objects), 2)
        self.assertIn("(x = 0.125 m)", page.output_info.object)
        a.undo()
        self.assertEqual([p["name"] for p in a.case.pre_cfd["planes"]], ["section"])
        page = a.page()
        page.remove_plane(a.case.pre_cfd["planes"][0])
        self.assertEqual(a.case.pre_cfd["planes"], [])
        self.assertIn("No output planes", page.planes_box.objects[0].object)
        a.undo()
        self.assertEqual(len(a.case.pre_cfd["planes"]), 1)

    def test_sim_page(self):
        '''The twist axis and the charts of the imposed motion; the time steps in the residuals of Fluent.'''
        from types import SimpleNamespace
        from ui.common import Lines
        new_case("Af_sim")
        a = self.open("Af_sim")
        a.create_params()
        a.step_select.value = "SIM"
        page = a.page()
        P.get(a.params, ["coupled_solver", "test_settings"])["test_class"] = dummy.CLASS     # "Bending and twist"
        page.changed()
        y = a.fsi_nodes()[:, 1]                                                 # the FSI surfaces of the box mesh
        low, high = float(y.min()), float(y.max())
        self.assertEqual((a.motion["Y_AXIS"], a.motion["SPAN"]), (low, high - low))   # proposed from the mesh
        page.set_motion("TWIST", 2.0)
        self.assertAlmostEqual(page.twist.sources["tip"].data["y"][-1], 2.0)
        self.assertAlmostEqual(page.preview.sources["tip"].data["y"][-1], a.motion["BENDING"])
        self.assertNotIn("\u26a0", page.checks.text)                                # root and tip match the wing
        self.assertIn("Along the axis the FSI surfaces run from 0 to {:.4g} m".format(high - low),
                      page.motion_text.text)
        point, direction = page.vectors[dummy.AXIS], page.vectors[dummy.DIRECTION]
        root = low + 0.1 * (high - low)                                        # the tip gets 0.9 of the twist
        point.value = "0.1, {:g}; 0".format(root)
        self.assertEqual([a.motion[k] for k in dummy.AXIS], [0.1, root, 0.0])
        self.assertAlmostEqual(page.twist.sources["tip"].data["y"][-1], 1.8)
        self.assertAlmostEqual(page.preview.sources["tip"].data["y"][-1], 0.81 * a.motion["BENDING"])
        self.assertIn("the tip gets 0.81 times the bending and 0.9 times the twist", page.checks.text)
        point.value = "1, 2"                                                    # not three numbers: unchanged
        self.assertEqual(point.value, "0.1, {:g}, 0".format(root))
        point.value = "0, 1, 0"                                                 # a direction given as the root
        self.assertIn("No node of the FSI surfaces moves", page.checks.text)
        self.assertEqual(max(map(abs, page.twist.sources["tip"].data["y"])), 0.0)
        a.undo()
        page = a.page()
        point, direction = page.vectors[dummy.AXIS], page.vectors[dummy.DIRECTION]
        self.assertEqual(a.motion["Y_AXIS"], root)
        direction.value = "0, 0, 1"
        self.assertIn("is vertical", page.checks.text)
        self.assertIn("not zero and not vertical", page.motion_text.text)
        direction.value = "0.2, 1, 0"                                           # swept back
        self.assertEqual([a.motion[k] for k in dummy.DIRECTION], [0.2, 1.0, 0.0])
        self.assertEqual([t for level, t in a.motion_problems() if level == "error"], [])
        self.assertAlmostEqual(page.twist.sources["tip"].data["y"][-1], 2.0 * dummy.extent(a.motion, a.fsi_nodes())[1]
                               / a.motion["SPAN"])
        page.residuals = Lines("r", "flow iteration", "scaled residual", log=True, include=1.0)
        page.fluent = SimpleNamespace(starts=[(10 * k, k, 1) for k in range(1, 10)] + [(15, 1, 2)])
        page.residuals.show({"continuity": (range(1, 91), [1e-3] * 90)})
        self.assertEqual(dict(page.residuals.anchor.data), {"x": [1], "y": [1.0]})
        page.show_steps(0, 90)                                                  # not the start at 90: no iterations yet
        self.assertEqual(page.residuals.marks.data["x"], [10.5 + 10 * k for k in range(8)])
        self.assertEqual(page.residuals.marks.data["tip"][0], "time step 1")
        page.fluent.starts = [(k, k, 1) for k in range(1, 200)]
        page.show_steps(0, 200)
        self.assertEqual(len(page.residuals.marks.data["x"]), 39)
        self.assertIn("every 5 time steps", page.residuals.figure.title.text)

    def test_step_marks_follow_a_run(self):
        '''A run that ends on its own marks SIM as done, without an edit or a new page.'''
        import psutil
        import socket
        new_case("Ag_marks")
        a = self.open("Ag_marks")
        a.step_select.value = "POST"                                           # any page: the app itself polls
        folder = a.case.folders.run("SIM_x")
        os.makedirs(folder)
        with open(os.path.join(folder, runner.RUN), "w") as f:                 # this process plays the run
            json.dump({"host": socket.gethostname(), "pid": os.getpid(), "created": psutil.Process().create_time()}, f)

        def mark(name="SIM"):
            for _ in range(app_module().MARKS_EVERY):
                a.poll()
            return [label for label, step in a.step_select.options.items() if step == name][0]
        marks = app_module().MARKS
        self.assertIn(marks["busy"], mark())
        with open(os.path.join(folder, runner.EXIT), "w") as f:
            f.write("0")
        self.assertIn(marks["ok"], mark())
        self.assertEqual(a.step_select.value, "POST")

        self.assertIn(marks["todo"], mark("POST"))                              # no pictures yet
        pictures = os.path.join(a.case.folders.post, "SIM_x")
        os.makedirs(pictures)
        open(os.path.join(pictures, "surface.png"), "w").close()
        self.assertIn(marks["ok"], mark("POST"))
        shutil.rmtree(folder)                                                   # the run deleted, its pictures kept
        self.assertIn(marks["todo"], mark("POST"))
        self.assertIn(marks["todo"], mark())

    def test_saved_settings_stay(self):
        case, _ = new_case("Ab_saved", alpha=1.0)
        a = self.open("Ab_saved")
        self.assertEqual(a.case.pre_cfd["alpha"], 1.0)
        self.assertFalse(a.dirty())

    def test_all_pages(self):
        new_case("Ac_pages")
        a = self.open("Ac_pages")
        for problem in C.PROBLEMS:
            a.problem_select.value = problem
            for step in ("PRE", "SIM", "POST"):
                a.step_select.value = step
                for discipline in a.discipline_select.options:
                    a.discipline_select.value = discipline
                    texts = [str(getattr(o, "object", "")) for o in a.main.objects]
                    self.assertFalse([t for t in texts if "Cannot show this page" in t], (problem, step, discipline))


@unittest.skipUnless(os.environ.get("COCONUT_GUI_FLUENT"), "set COCONUT_GUI_FLUENT=1 to run Fluent")
class TestFluent(unittest.TestCase):
    '''From the mesh to a finished CoCoNuT run with an imposed bending.'''

    def test_all(self):
        case, mesh = new_case("Fluent", cores=4, steady_iterations=300, residual=1e-12)
        case.pre_cfd["planes"] = [outputs.default_plane(case, mesh, 0), outputs.default_plane(case, mesh, 1)]
        case.pre_cfd["output"].update(every=2, quantities=["pressure", "x-velocity", "y-velocity", "z-velocity",
                                                           "q-criterion", "turb-kinetic-energy"])
        fluent_setup.start(case, mesh)
        folder = fluent_setup.setup_folder(case)
        log = monitor.FluentLog(os.path.join(folder, "setup.log"))
        end = time.time() + 120
        while log.count < 12 and time.time() < end:                            # "Stop iterating" after 12 iterations
            time.sleep(0.5)
            log.update()
        fluent_setup.stop_iterating(case)
        wait(folder, 240)
        log.update()
        self.assertEqual(fluent_setup.status(case, mesh), "ok", runner.tail(os.path.join(folder, "setup.log")))
        self.assertEqual(log.ended, "stopped")
        self.assertLess(log.count, 100)                     # the log runs behind Fluent, so not exactly 15
        self.assertEqual(log.count % fluent_setup.BLOCK, 0)                 # stopped between two blocks
        self.assertEqual(sorted(log.forces[0]), ["drag", "lift"])
        initial = outputs.initial_files(case)
        self.assertEqual(sorted(initial), ["section", "wake"])
        for path in initial.values():
            data = outputs.read(path)
            self.assertGreater(len(data["pressure"]), 50)
            self.assertEqual(set(data) - {"nodenumber"} - set(outputs.COORDINATES), set(outputs.chosen(case)))
            self.assertEqual(set(outputs.read(outputs.wall_file(path))) - {"nodenumber"}, set(outputs.COORDINATES))
        sim.copy_cfd(case)
        self.assertEqual(sim.copy_state(case), "ok")
        p = P.new(case, 4)
        p["settings"]["number_of_timesteps"] = 3
        P.wrapper(p, "fluent")["settings"].update(cores=4, flow_iterations=20, save_results=0)
        P.put(p, ["coupled_solver", "test_settings", "test_class"], dummy.CLASS)
        dummy.write(case.folders.sim0, dict(dummy.DEFAULTS, BENDING=0.005, STEPS=3))
        P.save(case, p)
        sim.add_run_script(case)
        self.assertEqual([x for x in P.problems(case, p, mesh) if x[0] == "error"], [])
        self.assertIn("not at the last one (3)", " ".join(x[1] for x in P.problems(case, p, mesh)))
        before = contents(case.folders.sim0)
        folder = case.folders.run(sim.launch(case, "bend"))
        self.assertEqual(wait(folder, 240), "finished", runner.tail(os.path.join(folder, sim.LOG)))
        self.assertEqual(contents(case.folders.sim0), before)
        fluent, coconut = (monitor.FluentLog(os.path.join(folder, "CFD", "fluent.log")),
                           monitor.CoconutLog(os.path.join(folder, sim.LOG)))
        fluent.update(), coconut.update()
        self.assertEqual((fluent.errors, coconut.errors), ([], []))
        self.assertEqual([c[0] for c in coconut.calls], [1, 2, 3])
        self.assertEqual(sorted(fluent.forces), [0, 1, 2, 3])               # 0: the initial flow
        written = outputs.files(os.path.join(folder, "CFD"))
        self.assertEqual({k: list(v) for k, v in written.items()}, {"section": [0, 2], "wake": [0, 2]})
        first, second = (outputs.read(written["section"][k]) for k in (0, 2))
        walls = [outputs.PlaneData(written["section"][k]) for k in (0, 2)]
        self.assertTrue(all(outputs.on_wall(w.points(), w.wall).sum() > 10 for w in walls))   # the cut with the wing
        self.assertEqual(len(outputs.PlaneData(written["wake"][2]).wall), 0)                  # behind it: empty
        self.assertEqual(sorted(first), sorted(["nodenumber"] + outputs.COORDINATES + case.pre_cfd["output"]["quantities"]))
        self.assertFalse(np.allclose(first["pressure"], second["pressure"]))
        self.assertTrue(np.allclose(first["y-coordinate"], 0.25))             # the plane stays where it is ...
        moved = [np.sort(d["z-coordinate"][(d["x-coordinate"] > 0.0) & (d["x-coordinate"] < 0.1)]) for d in (first, second)]
        self.assertFalse(len(moved[0]) == len(moved[1]) and np.allclose(*moved))   # ... and cuts the bent mesh
        run = post.Run(case, "SIM_bend")
        for name, module in post.scripts().items():                     # the plots of POST with this result
            options = {k: v[2] for k, v in module.options([run]).items()}
            picture = post.draw(module, [run], options, os.path.join(case.folders.post, "test", name))
            self.assertGreater(os.path.getsize(picture), 10000, name)


if __name__ == "__main__":
    unittest.main(verbosity=1)
