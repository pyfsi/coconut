'''
msh.py: reads a Fluent mesh (.msh, ASCII) without Fluent: zones, boundary conditions, nodes per face, surfaces

Only the boundary faces are read, not the interior, so a mesh of a million cells takes a few seconds. Fluent
converts all zone names to lower case (checked with Fluent 2025R2), so Zone.name is lower case; Zone.original is the
name in the file.
'''
import mmap
import os
import re
from dataclasses import dataclass, field

import numpy as np

HEADER = re.compile(rb"^\s*\((\d+)\s*\(([0-9a-fA-F ]+)\)", re.M)
ZONE = re.compile(rb"^\((?:39|45) \((\d+) ([\w-]+) ([^\s()]+)[^()]*\)\((.*)\)\)[ \t]*\r?$", re.M)
CONSTANT = re.compile(r"\(([\w?-]+) \(constant \. ([-+\d.eE]+)\)")
PLAIN = re.compile(r"\(([\w?-]+) \. ([-+\d.eE]+)\)")
REFERENCE = re.compile(rb"\(reference-(\w+) ([-+\d.eE]+)\)")
INTERIOR = 2                                        # Fluent's boundary type of interior faces


@dataclass
class Zone:
    id: int
    original: str
    type: str
    values: dict = field(default_factory=dict)      # numbers in the zone's conditions (u, w, turb-intensity, ...)
    faces: list = field(default_factory=list)       # arrays (n x k) of node indices (0-based), one per face size k
    n_faces: int = 0
    max_nodes: int = 0

    @property
    def name(self):
        return self.original.lower()

    def nodes(self):
        return np.unique(np.concatenate([f.ravel() for f in self.faces])) if self.faces else np.array([], int)

    def polygons(self):
        return [list(row) for f in self.faces for row in f]


@dataclass
class Mesh:
    file: str
    dimensions: int
    n_cells: int
    points: np.ndarray                              # nodes on the boundaries only are used; all are kept
    zones: list
    cell_zones: list
    references: dict

    def zone(self, name):
        return next(z for z in self.zones if z.name == name)

    def names(self, type_=None):
        return [z.name for z in self.zones if type_ is None or z.type == type_]

    def extents(self):
        return self.points.min(axis=0), self.points.max(axis=0)

    def plane(self, name, tol=1e-6):
        '''(point, normal) if the zone lies in a plane, otherwise None. The normal points along the positive axis.'''
        pts = self.points[self.zone(name).nodes()]
        if len(pts) < 3:
            return None
        centre = pts.mean(axis=0)
        size, vectors = np.linalg.eigh((pts - centre).T @ (pts - centre))
        normal = vectors[:, 0]
        scale = np.ptp(pts, axis=0).max()
        if np.abs((pts - centre) @ normal).max() > tol * scale:
            return None
        normal = normal * np.sign(normal[np.argmax(np.abs(normal))])
        normal[np.abs(normal) < 1e-9] = 0.0
        normal = normal / np.linalg.norm(normal)
        point = normal * float(centre @ normal)
        point[np.abs(point) < 1e-9 * max(scale, 1.0)] = 0.0
        return [float(v) for v in point + 0.0], [float(v) for v in normal + 0.0]

    def touching(self, names):
        '''Zones that share nodes with one of the given zones.'''
        nodes = set()
        for n in names:
            nodes.update(self.zone(n).nodes().tolist())
        return [z.name for z in self.zones if z.name not in names and nodes.intersection(z.nodes().tolist())]


def _faces(text, kind):
    '''{number of nodes: array of node indices (0-based)} of a face section; kind 0 or 5: number of nodes per line.'''
    rows = {}
    for line in text.split(b"\n"):
        v = line.split()
        if len(v) < 4:
            continue
        if kind in (0, 5):
            n = int(v[0], 16)
            v = v[1:]
        else:
            n = len(v) - 2                          # the last two numbers are the cells on both sides
        rows.setdefault(n, []).append([int(a, 16) - 1 for a in v[:n]])
    return {n: np.array(r) for n, r in rows.items()}


def read(path):
    with open(path, "rb") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as mm:
        if re.search(rb"^\s*\((?:20|30)(?:10|12|13) \(", mm[:2000000], re.M) or mm[:4] == b"\x89HDF":
            raise ValueError("Binary mesh file: write the mesh as ASCII (.msh)")
        dim = re.search(rb"^\s*\(2 (\d)\)", mm, re.M)
        dim = int(dim.group(1)) if dim else None
        cells, points, faces = 0, None, {}
        at = 0
        while True:
            m = HEADER.search(mm, at)
            if m is None:
                break
            at = m.end()
            section, head = int(m.group(1)), [int(v, 16) for v in m.group(2).split()]
            if section == 12 and head[0] == 0:
                cells = head[2]
            if section not in (10, 13) or head[0] == 0:
                continue
            start = mm.find(b"(", m.end()) + 1
            end = mm.find(b")", start)
            at = end
            if section == 10:
                block = np.fromstring(mm[start:end], sep=" ").reshape(head[2] - head[1] + 1, -1)
                if points is None:
                    points = np.zeros((0, block.shape[1]))
                if len(points) < head[2]:
                    points = np.vstack((points, np.zeros((head[2] - len(points), block.shape[1]))))
                points[head[1] - 1:head[2]] = block
            elif head[3] != INTERIOR:
                faces[head[0]] = _faces(mm[start:end], head[4] if len(head) > 4 else 0)
        zones, cell_zones = [], []
        for m in ZONE.finditer(mm):
            i, type_, name, text = int(m.group(1)), m.group(2).decode(), m.group(3).decode(), m.group(4).decode()
            if type_ in ("fluid", "solid"):
                cell_zones.append(name.lower())
            elif i in faces:
                values = {k: float(v) for k, v in PLAIN.findall(text)}
                values.update({k: float(v) for k, v in CONSTANT.findall(text)})
                f = [a for _, a in sorted(faces[i].items())]
                zones.append(Zone(i, name, type_, values, f, sum(len(a) for a in f), max(a.shape[1] for a in f)))
        tail = mm[max(0, len(mm) - 100000):]
        references = {k.decode(): float(v) for k, v in REFERENCE.findall(tail)}
    if points is None or not zones:
        raise ValueError("No nodes or boundary zones found: is this a Fluent mesh?")
    return Mesh(path, dim or points.shape[1], cells, points, zones, cell_zones, references)


_CACHE = {}


def stamp(path):
    s = os.stat(path)
    return [s.st_size, int(s.st_mtime)]


def cached(path):
    '''The mesh if it was read before and the file did not change, otherwise None.'''
    hit = _CACHE.get(path)
    return hit[1] if hit and os.path.isfile(path) and hit[0] == stamp(path) else None


def load(path):
    mesh = cached(path)
    if mesh is None:
        key = stamp(path)
        mesh = read(path)
        _CACHE[path] = (key, mesh)
    return mesh
