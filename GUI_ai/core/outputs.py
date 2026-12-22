'''
outputs.py: flow data on planes, written by Fluent during the simulation (chosen in PRE - CFD, step 4)

The planes are surfaces of the Fluent case made in PRE (fluent_setup.journal, step 5), which also writes the initial flow
on them (PRE/CFD/setup/planes/<plane>_initial.csv), with the same quantities as during the simulation. During the
simulation, CoCoNuT's fluent.jou runs the end_of_timestep_commands of parameters.json at the end of every time step;
the GUI adds an ASCII export there, every
`every` time steps: CFD/planes/<plane>_timestep<k>.csv in the run, with the coordinates and the chosen quantities in the
nodes of the plane. The names of the quantities were checked with Fluent 2025R2: an unknown name stops Fluent's journal,
so only the names of the turbulence model are offered.

The files have no connectivity. For the pictures the points are connected by Delaunay triangles; the triangles inside
the wing are found with the line where a plane x, y or z = constant cuts the FSI surfaces (an iso-surface on those walls,
<plane>_wall), written next to the plane in planes/wall/ (coordinates only): a triangle with its three corners on that
line is inside.
'''
import glob
import math
import os
import re

import numpy as np

FOLDER = "planes"
WALL = "wall"                                               # subfolder for the cut with the FSI surfaces
# Fluent field function: (label, unit)
QUANTITIES = {
    "pressure": ("Static pressure", "Pa"), "total-pressure": ("Total pressure", "Pa"),
    "velocity-magnitude": ("Velocity magnitude", "m/s"), "x-velocity": ("x velocity", "m/s"),
    "y-velocity": ("y velocity", "m/s"), "z-velocity": ("z velocity", "m/s"),
    "vorticity-mag": ("Vorticity magnitude", "1/s"), "x-vorticity": ("x vorticity", "1/s"),
    "y-vorticity": ("y vorticity", "1/s"), "z-vorticity": ("z vorticity", "1/s"),
    "q-criterion": ("Q criterion (normalised by Fluent)", "-"),
    "turb-kinetic-energy": ("Turbulent kinetic energy k", "m\u00b2/s\u00b2"),
    "specific-diss-rate": ("Specific dissipation rate \u03c9", "1/s"),
    "turb-diss-rate": ("Turbulent dissipation rate \u03b5", "m\u00b2/s\u00b3"),
    "viscosity-turb": ("Turbulent viscosity", "Pa s"), "viscosity-ratio": ("Turbulent viscosity ratio", "-")}
TURBULENT = {"kw-sst": ["turb-kinetic-energy", "specific-diss-rate", "viscosity-turb", "viscosity-ratio"],
             "ke-realizable": ["turb-kinetic-energy", "turb-diss-rate", "viscosity-turb", "viscosity-ratio"],
             "spalart-allmaras": ["viscosity-turb", "viscosity-ratio"], "laminar": []}
COMMON = list(QUANTITIES)[:11]
VELOCITY = ["x-velocity", "y-velocity", "z-velocity"]
CP = "pressure coefficient"                                 # derived from the pressure: p / (rho V^2 / 2)
COORDINATES = ["x-coordinate", "y-coordinate", "z-coordinate"]
VIEWS = {"Around the wing": 1.0, "Close to the wing": 0.25, "Whole plane": None}   # margin / size of the wing
METHODS = ("yz-plane", "zx-plane", "xy-plane")              # Fluent's names of the planes x, y, z = constant
NAME = re.compile(r"[a-z][a-z0-9_]*")
FILE = re.compile(r"^(.+)_timestep(\d+)\.csv$")
BYTES = 17                                                  # per number in the file ("-1.234567890E-01,")


def available(turbulence):
    '''Fluent field functions that can be written with this turbulence model.'''
    return COMMON + TURBULENT.get(turbulence, [])


def chosen(case):
    '''The chosen quantities that exist for the turbulence model, in the order of QUANTITIES.'''
    ok = available(case.pre_cfd["turbulence"])
    return [q for q in QUANTITIES if q in case.pre_cfd["output"]["quantities"] and q in ok]


def axis(normal):
    '''0, 1 or 2 if the normal is along x, y or z; None otherwise.'''
    nonzero = [k for k, c in enumerate(normal) if abs(c) > 1e-12]
    return nonzero[0] if len(nonzero) == 1 else None


def describe(plane):
    k = axis(plane["normal"])
    if k is not None:
        return "{} = {:g} m".format("xyz"[k], plane["point"][k])
    return "through ({}) with normal ({})".format(", ".join("{:g}".format(c) for c in plane["point"]),
                                                  ", ".join("{:g}".format(c) for c in plane["normal"]))


def _num(v):
    return "{:.10g}".format(float(v))


def has_wall(plane):
    '''Planes x, y or z = constant also get their cut with the FSI surfaces (Fluent's iso-surface on walls).'''
    return axis(plane["normal"]) is not None


def create_commands(plane, walls):
    k = axis(plane["normal"])
    if k is None:
        return ["/surface/plane-surface {} point-and-normal {} normal {}".format(
            plane["name"], " ".join(_num(c) for c in plane["point"]), " ".join(_num(c) for c in plane["normal"]))]
    out = ["/surface/plane-surface {} {} {}".format(plane["name"], METHODS[k], _num(plane["point"][k]))]
    if walls:                                               # an empty cut is fine: its file has only the header
        out.append("/surface/iso-surface {}-coordinate {}_{} {} () () {} ()".format(
            "xyz"[k], plane["name"], WALL, " ".join(walls), _num(plane["point"][k])))
    return out


def export_command(name, path, quantities):
    '''
    Fluent text command: node values (not cell centred), separated by commas. Without quantities (only the coordinates)
    Fluent does not ask for node values: an answer "no" would be a wrong command, which stops the journal.
    '''
    if not quantities:
        return '/file/export/ascii "{}" {} () yes ()'.format(path, name)
    return '/file/export/ascii "{}" {} () yes {} () no'.format(path, name, " ".join(quantities))


def exports(case, plane, suffix):
    '''
    Export commands of a plane, with the chosen quantities (also for the initial flow), and of its cut with the FSI
    surfaces, with only the coordinates (all the pictures need).
    '''
    out = [export_command(plane["name"], "{}/{}_{}.csv".format(FOLDER, plane["name"], suffix), chosen(case))]
    if has_wall(plane) and case.pre_cfd["fsi_surfaces"]:
        out.append(export_command("{}_{}".format(plane["name"], WALL),
                                  "{}/{}/{}_{}.csv".format(FOLDER, WALL, plane["name"], suffix), []))
    return out


def journal_part(case):
    '''Lines of the journal of PRE: make the planes and write the initial flow on them.'''
    planes = case.pre_cfd["planes"]
    if not planes:
        return []
    out = ['(system "mkdir -p {}/{}")'.format(FOLDER, WALL)]
    for p in planes:
        out += create_commands(p, case.pre_cfd["fsi_surfaces"])
    for p in planes:
        out += exports(case, p, "initial")
    return out


def timestep_commands(case):
    '''Scheme for end_of_timestep_commands: export the planes when the time step is a multiple of `every`.'''
    planes, quantities = case.pre_cfd["planes"], chosen(case)
    if not planes or not quantities:
        return ""
    every = max(1, int(case.pre_cfd["output"]["every"]))
    commands = []
    for p in planes:
        for command in exports(case, p, "timestep~a"):
            commands.append("(ti-menu-load-string (format #f \"{}\" (%rpgetvar 'udf/timestep)))".format(
                command.replace('"', '\\"')))
    return "(if (= 0 (modulo (%rpgetvar 'udf/timestep) {})) (begin (system \"mkdir -p {}/{}\") {}))".format(
        every, FOLDER, WALL, " ".join(commands))


def in_commands(commands):
    '''(plane names, every) of the exports in end_of_timestep_commands; every is None without exports.'''
    names = re.findall(r'/file/export/ascii \\"{}/(\w+)_timestep~a\.csv'.format(FOLDER), commands or "")
    every = re.search(r"modulo \(%rpgetvar 'udf/timestep\) (\d+)\)", commands or "")
    return names, int(every.group(1)) if every and names else None


def problems(case, mesh):
    '''[(level, message)] of the output planes.'''
    s, out = case.pre_cfd, []
    planes = s["planes"]
    if not planes:
        return out
    taken = {n.lower() for n in mesh.names() + mesh.cell_zones}
    names = [p["name"] for p in planes]
    for n in sorted({n for n in names if names.count(n) > 1}):
        out.append(("error", "Two output planes are called {}".format(n)))
    for n in names:
        if not NAME.fullmatch(n) or n.endswith("_" + WALL):
            out.append(("error", "Output plane \"{}\": use lower-case letters, digits and _, starting with a letter "
                                 "(not ending in _{})".format(n, WALL)))
        elif n in taken or n.startswith("interior") or n.startswith("default"):
            out.append(("error", "Output plane {}: the mesh has a zone with this name; choose another".format(n)))
    low, high = mesh.extents()
    for p in planes:
        normal = np.array(p["normal"], float)
        if not normal.any():
            out.append(("error", "Output plane {}: the normal is zero".format(p["name"])))
            continue
        corners = np.array([[low[0] if i & 1 else high[0], low[1] if i & 2 else high[1], low[2] if i & 4 else high[2]]
                            for i in range(8)])
        side = (corners - np.array(p["point"], float)) @ normal
        if side.min() > 0 or side.max() < 0:
            out.append(("error", "Output plane {} ({}) does not cut the mesh".format(p["name"], describe(p))))
    if not chosen(case):
        out.append(("error", "Choose at least one quantity for the output planes"))
    wrong = [q for q in s["output"]["quantities"] if q not in available(s["turbulence"])]
    if wrong:
        out.append(("error", "Not available with this turbulence model, so not written: " + ", ".join(wrong)))
    if int(s["output"]["every"]) < 1:
        out.append(("error", "Write the planes every 1 time step or more"))
    return out


# ---------------------------------------------------------------------------------------------- #
# The files
# ---------------------------------------------------------------------------------------------- #

def files(cfd_folder):
    '''{plane: {time step: path}} of the files written during a run.'''
    out = {}
    for path in glob.glob(os.path.join(cfd_folder, FOLDER, "*_timestep*.csv")):
        m = FILE.match(os.path.basename(path))
        if m:
            out.setdefault(m.group(1), {})[int(m.group(2))] = path
    return {k: dict(sorted(v.items())) for k, v in sorted(out.items())}


def initial_files(case):
    '''{plane: path} of the initial flow written in PRE.'''
    folder = os.path.join(case.folders.pre_cfd, "setup", FOLDER)
    paths = sorted(glob.glob(os.path.join(folder, "*_initial.csv")))
    return {os.path.basename(p)[:-len("_initial.csv")]: p for p in paths}


def read(path):
    '''{column: array} of a file of Fluent's ASCII export.'''
    with open(path) as f:
        names = [n.strip() for n in f.readline().split(",")]
    try:
        import pandas as pd
        data = pd.read_csv(path, skipinitialspace=True).to_numpy(float)
    except ImportError:
        data = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    return {n: data[:, k] for k, n in enumerate(names)}


def rows(path):
    with open(path, "rb") as f:
        return max(0, sum(1 for _ in f) - 1)


def export_bytes(points, n_quantities):
    '''Size of one file: node number, 3 coordinates and the quantities.'''
    return points * (4 + n_quantities) * BYTES


def estimate(case, n_steps):
    '''(bytes for the whole run, number of exports) from the files of the initial flow; None if there are none.'''
    initial = initial_files(case)
    names = [p["name"] for p in case.pre_cfd["planes"]]
    if not names or not set(names) <= set(initial):
        return None
    n_exports = n_steps // max(1, int(case.pre_cfd["output"]["every"])) + 1
    one = sum(export_bytes(rows(initial[n]), len(chosen(case))) for n in names)
    return one * n_exports, n_exports


# ---------------------------------------------------------------------------------------------- #
# Drawing
# ---------------------------------------------------------------------------------------------- #

def wall_file(path):
    '''The file of the cut with the FSI surfaces that belongs to a file of a plane; None if there is none.'''
    other = os.path.join(os.path.dirname(path), WALL, os.path.basename(path))
    return other if os.path.isfile(other) else None


class PlaneData:
    '''One file of a plane: data {column: array}, and wall: the points of its cut with the FSI surfaces (or None).'''

    def __init__(self, path):
        self.path = path
        self.data = unique(read(path))
        other = wall_file(path)
        self.wall = None if other is None else np.column_stack([read(other)[c] for c in COORDINATES]).reshape(-1, 3)

    def points(self):
        return np.column_stack([self.data[c] for c in COORDINATES])


def options(data, settings=None):
    '''{label: column} of the quantities in a file, plus the pressure coefficient if rho and V are known.'''
    out = {}
    for name in data:
        if name in QUANTITIES:
            out["{} ({})".format(*QUANTITIES[name])] = name
        elif name not in COORDINATES + ["nodenumber"]:
            out[name] = name
    if "pressure" in data and settings and settings.get("rho") and settings.get("speed"):
        out["Pressure coefficient Cp = p / (\u03c1V\u00b2/2)"] = CP
    return out


def values(data, quantity, settings=None):
    if quantity == CP:
        return data["pressure"] / (0.5 * settings["rho"] * settings["speed"] ** 2)
    return data[quantity]


def label(quantity):
    if quantity == CP:
        return "Cp (-)"
    name, unit = QUANTITIES.get(quantity, (quantity, ""))
    return "{} ({})".format(name, unit) if unit else name


def project(points):
    '''
    (to_plane, labels, directions): to_plane maps points (n x 3) to coordinates in the plane. Planes x, y, z = constant
    keep two of x, y, z (directions: their indices); other planes use two directions in the plane (a 2 x 3 array).
    '''
    spread = points.max(axis=0) - points.min(axis=0)
    k = int(np.argmin(spread))
    if spread[k] <= 1e-6 * max(spread.max(), 1e-300):
        k1, k2 = {0: (1, 2), 1: (0, 2), 2: (0, 1)}[k]
        return (lambda p: p[:, [k1, k2]]), ("{} (m)".format("xyz"[k1]), "{} (m)".format("xyz"[k2])), (k1, k2)
    centre = points.mean(axis=0)
    basis = np.linalg.svd(points - centre, full_matrices=False)[2][:2]
    texts = tuple("s{} along ({}) (m)".format(i + 1, ", ".join("{:.2f}".format(c) for c in b))
                  for i, b in enumerate(basis))
    return (lambda p: (p - centre) @ basis.T), texts, basis


def on_wall(points, wall):
    '''Which points of a plane are on its cut with the FSI surfaces (the same cuts of the same edges).'''
    if wall is None or not len(wall) or not len(points):
        return np.zeros(len(points), bool)
    from scipy.spatial import cKDTree
    size = max(float((points.max(axis=0) - points.min(axis=0)).max()), 1e-300)
    return cKDTree(wall).query(points, distance_upper_bound=1e-7 * size)[0] < np.inf


def triangulation(u, v, wall=None):
    '''
    Delaunay triangles of the points. The files have no connectivity, so the triangles that have their three corners on
    the wall (the cut with the FSI surfaces) are left out: they are inside the wing.
    '''
    from matplotlib.tri import Triangulation
    tri = Triangulation(u, v)
    if wall is not None and wall.any():
        tri.set_mask(wall[tri.triangles].all(axis=1))
    return tri


def unique(data):
    '''Without repeated points (the same coordinates twice), which would stop the triangulation.'''
    if not len(data[COORDINATES[0]]):
        return data
    p = np.round(np.column_stack([data[c] for c in COORDINATES]), 12)
    keep = np.sort(np.unique(p, axis=0, return_index=True)[1])
    return {k: v[keep] for k, v in data.items()}


def window(u, v, reference, margin):
    '''((u0, u1), (v0, v1)): the part of the plane to show: around reference (n x 2), or all of it.'''
    whole = np.array([[u.min(), v.min()], [u.max(), v.max()]])
    if margin is None or reference is None or not len(reference):
        return tuple(map(tuple, whole.T))
    low, high = reference.min(axis=0), reference.max(axis=0)
    size = max(float((high - low).max()), 1e-12)
    low, high = low - margin * size, high + margin * size
    for i in range(2):                                      # not much flatter than 2.5 : 1
        short = 0.4 * (high - low)[1 - i] - (high - low)[i]
        if short > 0:
            low[i], high[i] = low[i] - short / 2, high[i] + short / 2
    low, high = np.maximum(low, whole[0]), np.minimum(high, whole[1])
    return (low[0], high[0]), (low[1], high[1])


def prepare(plane, quantity, settings=None, margin=None, wing=None):
    '''What a picture of a plane needs. wing: (low, high) corners of the FSI surfaces, used without a wall cut.'''
    points = plane.points()
    to_plane, texts, directions = project(points)
    uv = to_plane(points)
    walls = on_wall(points, plane.wall)
    if walls.any():
        reference = uv[walls]
    elif wing is not None:
        corners = np.array([[(wing[0], wing[1])[(i >> j) & 1][j] for j in range(3)] for i in range(8)])
        reference = to_plane(corners)
    else:
        reference = None
    u, v = uv[:, 0], uv[:, 1]
    (u0, u1), (v0, v1) = window(u, v, reference, margin)
    z = values(plane.data, quantity, settings)
    inside = (u >= u0) & (u <= u1) & (v >= v0) & (v <= v1)
    velocity = in_plane(plane.data, directions)
    return {"u": u, "v": v, "z": z, "tri": triangulation(u, v, walls), "window": ((u0, u1), (v0, v1)),
            "texts": texts, "directions": directions, "velocity": velocity,
            "range": (float(np.nanmin(z[inside])), float(np.nanmax(z[inside]))) if inside.any() else None}


def color_scale(lowest, highest):
    '''
    A diverging scale around 0 (white) for quantities with both signs, otherwise a sequential one. Each side of the
    diverging scale covers at least 30 % of the other, so values just above or below 0 stay pale.
    '''
    from matplotlib.colors import Normalize, TwoSlopeNorm
    if highest <= lowest:
        highest = lowest + max(abs(lowest), 1.0) * 1e-6
    if lowest < 0 < highest:
        lowest, highest = min(lowest, -0.3 * highest), max(highest, -0.3 * lowest)
        return _colors("RdBu_r", 0.08, 0.92), TwoSlopeNorm(0.0, lowest, highest)
    return _colors("Blues", 0.05, 0.8), Normalize(lowest, highest)


def _colors(name, start, end):
    '''Part of a matplotlib colour map, without the darkest ends, so the arrows stay visible.'''
    from matplotlib import colormaps
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list(name + "_part", colormaps[name](np.linspace(start, end, 256)))


def draw(ax, p, limits, arrows=True, title=None):
    '''Filled contours of a prepared plane, with arrows of the velocity in the plane; returns the contours.'''
    from matplotlib.ticker import MaxNLocator
    cmap, norm = color_scale(*limits)
    levels = MaxNLocator(24).tick_values(norm.vmin, norm.vmax)
    filled = ax.tricontourf(p["tri"], p["z"], levels=levels, cmap=cmap, norm=norm)
    if arrows and p["velocity"] is not None:
        _arrows(ax, p)
    (u0, u1), (v0, v1) = p["window"]
    ax.set_facecolor("#d9d9d9")                             # inside the wing: no triangles
    ax.set_aspect("equal")
    ax.set(xlabel=p["texts"][0], ylabel=p["texts"][1], xlim=(u0, u1), ylim=(v0, v1))
    if title:
        ax.set_title(title, fontsize=10)
    return filled


def in_plane(data, directions):
    '''
    The velocity in the plane (n x 2) for the arrows, or None if the file does not have the components: a plane x, y or
    z = constant needs its two, another plane all three.
    '''
    if isinstance(directions, tuple):
        names = [VELOCITY[k] for k in directions]
        return np.column_stack([data[c] for c in names]) if all(c in data for c in names) else None
    if not all(c in data for c in VELOCITY):
        return None
    velocity = np.column_stack([data[c] for c in VELOCITY])
    return np.column_stack([velocity @ directions[0], velocity @ directions[1]])


def has_arrows(plane):
    '''Whether a PlaneData has the velocity components for arrows.'''
    return len(plane.data[COORDINATES[0]]) > 0 and in_plane(plane.data, project(plane.points())[2]) is not None


def _arrows(ax, p):
    from matplotlib.tri import LinearTriInterpolator
    a, b = p["velocity"][:, 0], p["velocity"][:, 1]
    (u0, u1), (v0, v1) = p["window"]
    n, width, height = 28, u1 - u0, v1 - v0
    nu, nv = (n, max(4, int(n * height / width))) if width >= height else (max(4, int(n * width / height)), n)
    gu, gv = np.meshgrid(np.linspace(u0, u1, nu + 2)[1:-1], np.linspace(v0, v1, nv + 2)[1:-1])
    ga, gb = (LinearTriInterpolator(p["tri"], c)(gu, gv) for c in (a, b))
    ax.quiver(gu, gv, ga, gb, color="#222222", alpha=0.75, width=0.0025, headwidth=4, pivot="mid")


def picture(planes, quantity, settings=None, arrows=True, titles=None, view="Around the wing", wing=None):
    '''A matplotlib Figure with one picture per PlaneData, on the same colour scale.'''
    from matplotlib.figure import Figure
    prepared = [prepare(p, quantity, settings, VIEWS.get(view), wing) for p in planes]
    ranges = [p["range"] for p in prepared if p["range"]]
    if not ranges:
        raise ValueError("No points of the plane in this view")
    limits = (min(r[0] for r in ranges), max(r[1] for r in ranges))
    (u0, u1), (v0, v1) = prepared[0]["window"]
    aspect = (v1 - v0) / max(u1 - u0, 1e-300)
    n = len(prepared)
    stacked = aspect < 0.8
    rows_, columns = (n, 1) if stacked else (1, n)
    width = 9.0 if stacked else min(14.0, 5.0 * n)
    height = rows_ * max(2.2, min(7.0, width / columns * aspect)) + 0.6
    fig = Figure(figsize=(width + 1.2, height))
    axes = fig.subplots(rows_, columns, squeeze=False).ravel()
    filled = None
    for ax, p, t in zip(axes, prepared, titles or [None] * n):
        filled = draw(ax, p, limits, arrows, t)
    fig.colorbar(filled, ax=list(axes), label=label(quantity), shrink=0.9)
    return fig


def wing_box(case, mesh):
    '''(low, high) corners of the FSI surfaces of the mesh; None without FSI surfaces.'''
    surfaces = [z for z in mesh.zones if z.name in case.pre_cfd["fsi_surfaces"]]
    if not surfaces:
        return None
    used = np.unique(np.concatenate([np.unique(f) for z in surfaces for f in z.faces]))
    return mesh.points[used].min(axis=0), mesh.points[used].max(axis=0)


def nearest(steps, step):
    '''The saved time step closest to the chosen one.'''
    return min(steps, key=lambda s: (abs(s - step), -s))


def size_text(n_bytes):
    for unit in ("B", "kB", "MB", "GB", "TB"):
        if n_bytes < 1000 or unit == "TB":
            return "{:.3g} {}".format(n_bytes, unit)
        n_bytes /= 1000.0
    return ""


def default_plane(case, mesh, n):
    '''A new plane: first a section at half the span, then a plane in the wake, then more sections.'''
    names = {p["name"] for p in case.pre_cfd["planes"]}
    box = wing_box(case, mesh)
    low, high = box if box is not None else mesh.extents()
    middle = 0.5 * (low + high)
    if n == 1 and box is not None:
        chord = high[0] - low[0]
        name, point, normal = "wake", [float(high[0] + 0.25 * chord), float(middle[1]), float(middle[2])], [1.0, 0.0, 0.0]
    else:
        name, point, normal = "section", [float(middle[0]), float(middle[1]), float(middle[2])], [0.0, 1.0, 0.0]
    base, k = name, 2
    while name in names:
        name, k = "{}_{}".format(base, k), k + 1
    return {"name": name, "point": point, "normal": normal}


def polygon(plane, low, high):
    '''Corners of the cut of a plane with the box low-high, in order around the plane; empty if it misses the box.'''
    n = np.array(plane["normal"], float)
    if not n.any():
        return np.empty((0, 3))
    n /= np.linalg.norm(n)
    p0 = np.array(plane["point"], float)
    corners = np.array([[(low, high)[(i >> j) & 1][j] for j in range(3)] for i in range(8)])
    out = []
    for i in range(8):
        for j in range(3):
            k = i | (1 << j)
            if k == i:
                continue
            a, b = corners[i], corners[k]
            da, db = (a - p0) @ n, (b - p0) @ n
            if da == 0:
                out.append(a)
            if db == 0:
                out.append(b)
            if da * db < 0:
                out.append(a + (b - a) * da / (da - db))
    if len(out) < 3:
        return np.empty((0, 3))
    pts = np.unique(np.round(np.array(out), 12), axis=0)
    centre = pts.mean(axis=0)
    e1 = np.cross(n, [1.0, 0, 0] if abs(n[0]) < 0.9 else [0, 1.0, 0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(n, e1)
    angle = [math.atan2((q - centre) @ e2, (q - centre) @ e1) for q in pts]
    return pts[np.argsort(angle)]
