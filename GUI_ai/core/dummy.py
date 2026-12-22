'''
dummy.py: SIM0/dummy_solver.py, the motion imposed on the wing when only the flow solver is tested

The GUI writes a class WingMotion with its settings as constants at the top, and reads them back from there. A file
without the first line below was written by the user: it is never overwritten, only its classes are listed.

The motion follows a straight twist axis, from a root point in a direction: a section of the wing is a plane
perpendicular to the axis, at a distance a along it from the root. Bending and twist start at the root and grow to
their amplitude at a = SPAN.
'''
import ast
import math
import os

import numpy as np

FILE = "dummy_solver.py"
MARK = "# written by the CoCoNuT-AWEsim GUI"                # keep: files written earlier are recognised by it
CLASS = "WingMotion"
DEFAULTS = {"BENDING": 0.01, "TWIST": 0.0, "SPAN": 0.5, "X_AXIS": 0.0, "Y_AXIS": 0.0, "Z_AXIS": 0.0,
            "DX_AXIS": 0.0, "DY_AXIS": 1.0, "DZ_AXIS": 0.0, "SHAPE": "ramp", "STEPS": 10, "FREQUENCY": 25.0,
            "DELTA_T": 1e-4}
AXIS = ("X_AXIS", "Y_AXIS", "Z_AXIS")       # the root point; files from before Y_AXIS have the root at y = 0
DIRECTION = ("DX_AXIS", "DY_AXIS", "DZ_AXIS")       # from the root to the tip; older files: along y
VERTICAL = 0.999                            # |cosine| of the angle with z above which the axis counts as vertical

TEMPLATE = MARK + '''
"""
Imposed motion of the wing, used by coupled_solvers.test_single_solver (test_class "{cls}")

The twist axis starts at the root point (X_AXIS, Y_AXIS, Z_AXIS) and runs in the direction (DX_AXIS, DY_AXIS, DZ_AXIS),
from the root to the tip. A point at a distance a along the axis from the root, eta = a / SPAN (0 before the root):

w(a, t)     = BENDING s(t) eta^2              displacement perpendicular to the axis, upward (z for an axis along y)
theta(a, t) = TWIST s(t) eta                  rotation around the axis, nose up for x downstream
s(t)        = "ramp": smooth from 0 to 1 in STEPS time steps, then constant; "sine": sin(2 pi FREQUENCY t)
"""
import math

BENDING = {BENDING!r}  # m, at the tip
TWIST = {TWIST!r}  # degrees, at the tip
SPAN = {SPAN!r}  # m, from the root to the tip, along the axis
X_AXIS = {X_AXIS!r}  # m, the root point of the twist axis
Y_AXIS = {Y_AXIS!r}  # m
Z_AXIS = {Z_AXIS!r}  # m
DX_AXIS = {DX_AXIS!r}  # the direction of the twist axis, from the root to the tip (any length)
DY_AXIS = {DY_AXIS!r}
DZ_AXIS = {DZ_AXIS!r}
SHAPE = {SHAPE!r}
STEPS = {STEPS!r}
FREQUENCY = {FREQUENCY!r}  # Hz
DELTA_T = {DELTA_T!r}  # s, equal to delta_t in parameters.json

_N = math.sqrt(DX_AXIS ** 2 + DY_AXIS ** 2 + DZ_AXIS ** 2)
D = [DX_AXIS / _N, DY_AXIS / _N, DZ_AXIS / _N]  # unit vector along the axis
_U = math.sqrt(1 - D[2] ** 2)
UP = [-D[2] * D[0] / _U, -D[2] * D[1] / _U, _U]  # unit vector of the bending: z without its part along the axis


def amplitude(n):
    """ s(t) at time step n """
    if SHAPE == "sine":
        return math.sin(2 * math.pi * FREQUENCY * n * DELTA_T)
    return 0.5 * (1 - math.cos(math.pi * min(n / STEPS, 1.0)))


class {cls}:
    def calculate_displacement(self, x, y, z, n):
        """ Displacement of a point relative to its original position """
        r = [x - X_AXIS, y - Y_AXIS, z - Z_AXIS]
        a = r[0] * D[0] + r[1] * D[1] + r[2] * D[2]  # distance along the axis from the root
        s, eta = amplitude(n), max(a / SPAN, 0.0)
        theta, w = math.radians(TWIST) * s * eta, BENDING * s * eta ** 2
        q = [r[i] - a * D[i] for i in range(3)]  # from the axis to the point
        c = [D[1] * q[2] - D[2] * q[1], D[2] * q[0] - D[0] * q[2], D[0] * q[1] - D[1] * q[0]]  # D x q
        return [q[i] * (math.cos(theta) - 1) + c[i] * math.sin(theta) + w * UP[i] for i in range(3)]
'''


def text(settings):
    return TEMPLATE.format(cls=CLASS, **dict(DEFAULTS, **settings))


def path(folder):
    return os.path.join(folder, FILE)


def read(folder):
    '''(settings, own, classes): the constants, whether the GUI wrote the file, and the names of its classes.'''
    try:
        with open(path(folder)) as f:
            source = f.read()
    except OSError:
        return dict(DEFAULTS), True, []
    own = source.startswith(MARK)
    try:
        tree = ast.parse(source)
    except SyntaxError as e:
        raise ValueError("dummy_solver.py has a syntax error in line {}".format(e.lineno))
    settings = dict(DEFAULTS)
    if own:
        for node in tree.body:
            if isinstance(node, ast.Assign) and getattr(node.targets[0], "id", None) in settings:
                settings[node.targets[0].id] = ast.literal_eval(node.value)
    return settings, own, [n.name for n in tree.body if isinstance(n, ast.ClassDef)]


def write(folder, settings):
    if not read(folder)[1]:
        raise RuntimeError("dummy_solver.py is your own file; the GUI does not overwrite it")
    with open(path(folder), "w") as f:
        f.write(text(settings))


def load(settings):
    '''The functions of the file for these settings, for the preview in the GUI.'''
    space = {}
    exec(compile(text(settings), FILE, "exec"), space)
    return space


def frame(settings):
    '''
    (root, along, up, chord): the root point and unit vectors along the axis, of the bending (z without its part along
    the axis) and along the chord (up x along: -x for an axis along y). None if the direction is zero or vertical.
    '''
    along = np.array([settings[k] for k in DIRECTION], float)
    n = np.linalg.norm(along)
    if not n or abs(along[2] / n) > VERTICAL:
        return None
    along /= n
    up = np.array([0.0, 0.0, 1.0]) - along[2] * along
    up /= np.linalg.norm(up)
    return np.array([settings[k] for k in AXIS], float), along, up, np.cross(up, along)


def extent(settings, nodes):
    '''(nearest, farthest) distance along the twist axis from the root point, of the nodes (n x 3); None: see frame.'''
    f = frame(settings)
    if f is None or not len(nodes):
        return None
    a = (np.asarray(nodes) - f[0]) @ f[1]
    return float(a.min()), float(a.max())


def tip(settings, steps, a=None):
    '''
    (bending, twist) of the section at a distance a along the axis (default: SPAN) at these time steps, from the
    displacement of two points of that section: its point on the axis and a point 1 m along the chord. Bending in m
    (perpendicular to the axis, upward), twist in degrees (nose up).
    '''
    root, along, up, chord = frame(settings)
    move = load(settings)[CLASS]().calculate_displacement
    point = root + (settings["SPAN"] if a is None else a) * along
    normal = np.cross(along, chord)
    bending, twist = [], []
    for n in steps:
        d0 = np.array(move(*point, n))
        v = chord + np.array(move(*(point + chord), n)) - d0          # the chord after the motion, without the bending
        bending.append(float(d0 @ up))
        twist.append(math.degrees(math.atan2(v @ normal, v @ chord)))
    return bending, twist


def problems(settings, nodes):
    '''
    [(level, text)]: the motion against the nodes of the FSI surfaces (n x 3). Bending and twist start at the root point
    and reach their amplitude at SPAN along the axis, which should be the tip of the wing.
    '''
    direction = ", ".join("{:g}".format(settings[k]) for k in DIRECTION)
    if not any(settings[k] for k in DIRECTION):
        return [("error", "The direction of the twist axis is ({}): give the direction from the root to the tip, "
                          "e.g. 0, 1, 0".format(direction))]
    if frame(settings) is None:
        return [("error", "The twist axis ({}) is vertical: the bending is perpendicular to it, upward".format(direction))]
    span = settings["SPAN"]
    if span <= 0 or not (settings["BENDING"] or settings["TWIST"]) or not len(nodes):
        return []
    low, high = extent(settings, nodes)
    if high <= 0:
        return [("error", "No node of the FSI surfaces moves: along the twist axis they lie at or before the root point "
                          "({:.4g} to {:.4g} m from it). Check the root point and the direction, from the root to the "
                          "tip".format(low, high))]
    out = []
    if low > 0.01 * span:
        out.append(("warning", "The wing starts {:.4g} m beyond the root point, along the twist axis: also the root of the "
                               "wing moves".format(low)))
    if low < -0.01 * span:
        out.append(("warning", "Part of the wing lies before the root point (down to {:.4g} m along the twist axis) and "
                               "does not move".format(low)))
    eta = high / span
    if abs(eta - 1) > 0.01:
        out.append(("warning", "The imposed motion reaches its amplitude {:.4g} m along the twist axis (the half-span), but "
                               "the tip of the wing is {:.4g} m along it: the tip gets {:.3g} times the bending and {:.3g} "
                               "times the twist".format(span, high, eta ** 2, eta)))
    return out
