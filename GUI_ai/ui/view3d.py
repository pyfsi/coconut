'''
view3d.py: the boundary surfaces of a mesh in 3D

Drawn on the server (matplotlib), so it works in every browser, also without WebGL.
'''
import numpy as np
import panel as pn
from matplotlib.figure import Figure
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

from core import outputs
from ui.common import Md

COLORS = {"fsi": "#257de0", "plane": "#f47230", "stationary": "#9e9e9e", "none": "#ec4647"}
NAMES = {"fsi": "FSI surface", "plane": "deforming in a plane", "stationary": "stationary", "none": "not set"}
PLANE = "#7b3fa0"                                          # output planes
MAX_FACES = 40000


def triangles(zone):
    '''Fans of triangles for the faces of a zone; large zones are thinned out.'''
    out = []
    for f in zone.faces:
        f = f[::max(1, zone.n_faces // MAX_FACES + 1)] if zone.n_faces > MAX_FACES else f
        for k in range(1, f.shape[1] - 1):
            out.append(np.column_stack((f[:, 0], f[:, k], f[:, k + 1])))
    return np.vstack(out)


def compact(points, faces):
    used, index = np.unique(faces, return_inverse=True)
    return points[used], index.reshape(faces.shape)


class MeshView:

    def __init__(self):
        self.which = pn.widgets.RadioButtonGroup(options=["FSI surfaces", "All surfaces"], value="FSI surfaces",
                                                 width=230, sizing_mode="fixed")
        self.box = pn.Column(sizing_mode="stretch_width")
        self.widget = pn.Column(self.which, self.box, sizing_mode="stretch_width")
        self.data = None
        self.which.param.watch(lambda e: self.draw(), "value")

    def show(self, mesh, roles, planes=()):
        '''roles: {zone name: "fsi" | "plane" | "stationary" | "none"}; planes: the output planes'''
        key = (id(mesh), dict(roles), repr(list(planes)))
        if self.data != key:
            self.data = key
            self.mesh, self.roles, self.planes = mesh, dict(roles), [dict(p) for p in planes]
            self.draw()

    def draw(self):
        if self.data is None:
            return
        zones = [z for z in self.mesh.zones if self.which.value == "All surfaces" or self.roles[z.name] == "fsi"]
        if not zones:
            self.box.objects = [Md("No FSI surfaces chosen.")]
        else:
            self.box.objects = [self.image(zones)]

    def image(self, zones):
        fig = Figure(figsize=(9, 5))
        ax = fig.add_subplot(111, projection="3d", proj_type="ortho")
        light = np.array([-0.4, 0.5, 1.0]) / np.linalg.norm([-0.4, 0.5, 1.0])
        low, high = np.full(3, np.inf), np.full(3, -np.inf)
        for z in zones:
            role = self.roles[z.name]
            p, t = compact(self.mesh.points, triangles(z))
            corners = p[t]
            normal = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
            normal /= np.maximum(np.linalg.norm(normal, axis=1, keepdims=True), 1e-300)
            shade = (0.55 + 0.45 * np.abs(normal @ light))[:, None]
            rgb = np.array([int(COLORS[role][i:i + 2], 16) / 255 for i in (1, 3, 5)])
            alpha = np.full((len(t), 1), 1.0 if role == "fsi" else 0.15)
            ax.add_collection3d(Poly3DCollection(corners, facecolors=np.hstack((np.clip(rgb * shade, 0, 1), alpha)),
                                                 linewidths=0))
            low, high = np.minimum(low, p.min(axis=0)), np.maximum(high, p.max(axis=0))
        low, high = self.add_planes(ax, low, high)
        ax.set(xlim=(low[0], high[0]), ylim=(low[1], high[1]), zlim=(low[2], high[2]), xlabel="x (m)", ylabel="y (m)")
        ax.set_box_aspect(np.maximum(high - low, 1e-9), zoom=1.2)
        for axis, length in zip((ax.xaxis, ax.yaxis, ax.zaxis), (high - low) / (high - low).max()):
            axis.set_major_locator(MaxNLocator(max(1, int(5 * length))))
        ax.view_init(25, 130)
        shown = [r for r in NAMES if r in {self.roles[z.name] for z in zones}]
        handles = [Patch(color=COLORS[r], alpha=1.0 if r == "fsi" else 0.4, label=NAMES[r]) for r in shown]
        if self.planes:
            handles.append(Patch(facecolor=PLANE, alpha=0.35, edgecolor=PLANE, label="output plane"))
        ax.legend(handles=handles, loc="upper left", frameon=False)
        return pn.pane.Matplotlib(fig, dpi=120, tight=True, format="png", sizing_mode="scale_width", max_width=900)

    def add_planes(self, ax, low, high):
        '''
        The output planes, cut off at the box of the surfaces shown; a plane along an axis outside that box makes the
        box longer in that direction (such as a plane in the wake).
        '''
        if not self.planes:
            return low, high
        domain = self.mesh.extents()
        pad = 0.5 * float(np.median(high - low))           # a wing is thin: make the planes large enough to see
        low, high = np.maximum(low - pad, domain[0]), np.minimum(high + pad, domain[1])
        for p in self.planes:
            k = outputs.axis(p["normal"])
            if k is not None and domain[0][k] <= p["point"][k] <= domain[1][k]:
                low[k], high[k] = min(low[k], p["point"][k]), max(high[k], p["point"][k])
        for p in self.planes:
            corners = outputs.polygon(p, low, high)
            if len(corners) < 3:
                continue
            ax.add_collection3d(Poly3DCollection([corners], facecolors=PLANE, edgecolors=PLANE, alpha=0.3,
                                                 linewidths=1.0))
            top = corners[np.argmax(corners[:, 2] - 1e-3 * corners[:, 0])]
            ax.text(*top, " " + p["name"], color="#3d1f50", fontsize=9, ha="left", va="bottom", zorder=1000)
        return low, high
