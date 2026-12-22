'''
box_mesh.py: writes a tiny Fluent mesh with the same zone names as a mshGen wing mesh, for tests

A structured box of hexahedra with a rectangular wing cut out of it, attached to the root plane y = 0. Zones: inlet,
outlet, symRoot, symTip, wingUp, wingDown, wingTip (as mshGen, with capital letters); the top and bottom of the box
belong to the inlet. The far sides are the inlet conditions of mshGen: a velocity-inlet with components.
'''
import math

import numpy as np

WING = {"x": (0.0, 0.1), "y": (0.0, 0.5), "z": (-0.01, 0.01)}      # chord 0.1 m, half-span 0.5 m


def _axis(parts):
    '''Coordinates from (start, end, number of cells) parts.'''
    out = []
    for a, b, n in parts:
        out += list(np.linspace(a, b, n + 1)[(1 if out else 0):])
    return np.array(out)


def write(path, refine=1, speed=50.0, alpha=4.0):
    r = refine
    x = _axis([(-0.3, 0.0, 5 * r), (0.0, 0.1, 6 * r), (0.1, 0.6, 7 * r)])
    y = _axis([(0.0, 0.5, 8 * r), (0.5, 1.0, 5 * r)])
    z = _axis([(-0.3, -0.01, 5 * r), (-0.01, 0.01, 2 * r), (0.01, 0.3, 5 * r)])
    nx, ny, nz = len(x) - 1, len(y) - 1, len(z) - 1
    mid = lambda a: 0.5 * (a[1:] + a[:-1])  # noqa: E731
    solid = np.zeros((nx, ny, nz), bool)
    solid[np.ix_((mid(x) > 0) & (mid(x) < 0.1), mid(y) < 0.5, abs(mid(z)) < 0.01)] = True
    cell = np.zeros((nx, ny, nz), int)
    cell[~solid] = np.arange(1, (~solid).sum() + 1)

    used = np.zeros((nx + 1, ny + 1, nz + 1), bool)
    faces = {}

    def node_ids(*corners):
        for c in corners:
            used[c] = True
        return corners

    def add(zone, corners, c0, c1):
        faces.setdefault(zone, []).append((node_ids(*corners), c0, c1))

    def cid(i, j, k):
        return cell[i, j, k] if 0 <= i < nx and 0 <= j < ny and 0 <= k < nz else 0

    def zone_of(axis, i, j, k):
        '''Boundary zone of a face normal to an axis, with index i, j, k of its first corner.'''
        if axis == 0:
            return {0: "inlet", nx: "outlet"}.get(i, "wingTip" if y[j] < 0.5 else None)
        if axis == 1:
            return {0: "symRoot", ny: "symTip"}.get(j, "wingTip")
        if k in (0, nz):
            return "inlet"
        return "wingUp" if z[k] > 0 else "wingDown"

    for i in range(nx + 1):
        for j in range(ny + 1):
            for k in range(nz + 1):
                for axis in range(3):
                    d = [(0, 1, 1), (1, 0, 1), (1, 1, 0)][axis]
                    if i + d[0] > nx or j + d[1] > ny or k + d[2] > nz:
                        continue
                    lo = cid(i - (axis == 0), j - (axis == 1), k - (axis == 2))
                    hi = cid(i, j, k)
                    if lo == 0 and hi == 0:
                        continue
                    corners = [[(i, j, k), (i, j + 1, k), (i, j + 1, k + 1), (i, j, k + 1)],
                               [(i, j, k), (i, j, k + 1), (i + 1, j, k + 1), (i + 1, j, k)],
                               [(i, j, k), (i + 1, j, k), (i + 1, j + 1, k), (i, j + 1, k)]][axis]
                    # Fluent: the normal by the right-hand rule points from c1 to c0
                    if lo and hi:
                        add("interior-1", corners, hi, lo)
                    elif hi:
                        add(zone_of(axis, i, j, k), corners, hi, 0)
                    else:
                        add(zone_of(axis, i, j, k), corners[::-1], lo, 0)

    number = np.zeros(used.shape, int)
    number[used] = np.arange(1, used.sum() + 1)
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    pts = np.column_stack((X[used], Y[used], Z[used]))
    n_cells, n_faces = int((~solid).sum()), sum(len(f) for f in faces.values())
    ids = {"interior-1": 2, "inlet": 10, "outlet": 11, "symRoot": 12, "symTip": 13, "wingDown": 14, "wingTip": 15,
           "wingUp": 16}
    bc = {"interior-1": 2, "inlet": 10, "outlet": 5, "symRoot": 7, "symTip": 7, "wingDown": 3, "wingTip": 3,
          "wingUp": 3}
    types = {2: "interior", 10: "velocity-inlet", 5: "pressure-outlet", 7: "symmetry", 3: "wall"}
    a = math.radians(alpha)
    u, w = speed * math.cos(a), speed * math.sin(a)
    out = ['(0 "test mesh: wing in a box")\n(2 3)\n', "(10 (0 1 {:x} 0 3))\n(12 (0 1 {:x} 0 0))\n(13 (0 1 {:x} 0 0))\n"
           .format(len(pts), n_cells, n_faces), "(10 (1 1 {:x} 1 3)\n(\n".format(len(pts))]
    out += ["{:.10e} {:.10e} {:.10e}\n".format(*p) for p in pts] + ["))\n"]
    first = 1
    for zone in ids:
        f = faces[zone]
        out.append("(13 ({:x} {:x} {:x} {:x} 0)\n(\n".format(ids[zone], first, first + len(f) - 1, bc[zone]))
        out += ["4 " + " ".join("{:x}".format(number[c]) for c in corners) + " {:x} {:x}\n".format(c0, c1)
                for corners, c0, c1 in f]
        out.append("))\n")
        first += len(f)
    out.append("(12 (1 1 {:x} 1 4))\n(39 (1 fluid fluid-1)())\n".format(n_cells))
    for zone, i in ids.items():
        text = ""
        if zone == "inlet":
            text = ('(velocity-spec . 1) (coordinate-system . 0) (u (constant . {:.10g}) (profile "" "")) '
                    '(v (constant . 0) (profile "" "")) (w (constant . {:.10g}) (profile "" "")) '
                    '(ke-spec . 2) (turb-intensity . 0.05) (turb-viscosity-ratio . 10)').format(u, w)
        out.append("(39 ({} {} {})({}))\n".format(i, types[bc[zone]], zone, text))
    with open(path, "w") as f:
        f.write("".join(out))
    return {"cells": n_cells, "nodes": len(pts), "faces": {z: len(f) for z, f in faces.items()}}


if __name__ == "__main__":
    import sys
    print(write(sys.argv[1], *(int(a) for a in sys.argv[2:3])))
