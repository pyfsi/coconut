'''
case.py: the case and its case.json

case.json holds only what has no other home: the type of problem and the choices of PRE. The settings of the
simulation are in SIM0/parameters.json (core/parameters.py), the imposed motion in SIM0/dummy_solver.py (core/dummy.py).
'''
import copy
import glob
import json
import math
import os

from core import paths, solvers

PROBLEMS = {"single_cfd": "Single solver: CFD", "single_csm": "Single solver: CSM", "fsi": "FSI",
            "fsi_rbm": "FSI + RBM"}
DISCIPLINES = {"single_cfd": ["CFD"], "single_csm": ["CSM"], "fsi": ["CFD", "CSM", "Coupling"],
               "fsi_rbm": ["CFD", "CSM", "Coupling"]}
AIR = {"rho": 1.225, "mu": 1.7894e-05}                      # Fluent's air (nu = 1.46e-5 m2/s)

PRE_CFD = {
    "mesh": None, "version": None, "cores": 16,
    "time": "unsteady", "order": 1,
    "rho": AIR["rho"], "mu": AIR["mu"], "turbulence": "kw-sst",
    "speed": 50.0, "alpha": 0.0, "intensity": 5.0, "viscosity_ratio": 10.0,
    "coupling": "coupled", "pressure_scheme": "second-order", "upwind": 2, "residual": 1e-4,
    "fsi_surfaces": [],
    "zones": {},                                            # {zone: {"type": stationary | plane | none, point, normal}}
    "smoothing": {"method": "diffusion", "function": "boundary-distance", "parameter": 1.5, "max_iter": 50,
                  "spring_factor": 1.0},
    "steady_iterations": 300,
    "planes": [],                                           # output planes: [{name, point, normal}] (core/outputs.py)
    "output": {"quantities": ["pressure", "velocity-magnitude", "x-velocity", "y-velocity", "z-velocity",
                              "vorticity-mag"], "every": 10}}


def write_json(path, data):
    '''Write a JSON file in one step, so a reader never sees half a file.'''
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(data, f, indent=2)
        f.write("\n")
    os.replace(tmp, path)


def read_json(path, default=None):
    try:
        with open(path) as f:
            return json.load(f)
    except (OSError, ValueError):
        return default


def _merge(defaults, data):
    out = copy.deepcopy(defaults)
    for k, v in (data or {}).items():
        out[k] = _merge(out[k], v) if isinstance(out.get(k), dict) and isinstance(v, dict) and k != "zones" else v
    return out


class Case:

    def __init__(self, name, problem="single_cfd", pre_cfd=None):
        self.folders = paths.Folders(name)
        self.problem = problem if problem in PROBLEMS else "single_cfd"
        self.pre_cfd = _merge(PRE_CFD, pre_cfd)
        if self.pre_cfd["version"] not in solvers.versions("fluent"):
            self.pre_cfd["version"] = solvers.versions("fluent")[0]
        if not self.pre_cfd["mesh"]:
            meshes = self.meshes()
            self.pre_cfd["mesh"] = meshes[0] if meshes else None

    @property
    def name(self):
        return self.folders.name

    @property
    def disciplines(self):
        return DISCIPLINES[self.problem]

    def meshes(self):
        return sorted(os.path.basename(f) for f in glob.glob(os.path.join(self.folders.pre_cfd, "*.msh")))

    def mesh_file(self):
        m = self.pre_cfd["mesh"]
        path = os.path.join(self.folders.pre_cfd, m) if m else None
        return path if path and os.path.isfile(path) else None

    def case_file(self):
        '''Name of the Fluent case made in PRE.'''
        return "case_{}.cas.h5".format(self.name.lower())

    def to_dict(self):
        return {"problem": self.problem, "pre_cfd": self.pre_cfd}

    def save(self):
        write_json(self.folders.case_json, self.to_dict())

    @classmethod
    def load(cls, name):
        '''The case; one without case.json (such as a folder with only a mesh) gets the defaults.'''
        folders = paths.Folders(name)
        data = {}
        if os.path.isfile(folders.case_json):
            with open(folders.case_json) as f:
                data = json.load(f)
        return cls(name, data.get("problem", "single_cfd"), data.get("pre_cfd"))

    @classmethod
    def create(cls, name):
        if os.path.exists(paths.Folders(name).root):
            raise FileExistsError("cases/{} already exists".format(name))
        case = cls(name)
        case.folders.make()
        case.save()
        return case


def proposal(mesh):
    '''PRE settings read from the mesh: inflow, FSI surfaces and dynamic mesh zones.'''
    out = {}
    inlets = [z for z in mesh.zones if z.type == "velocity-inlet" and "u" in z.values]
    if inlets:
        v = inlets[0].values
        u = [v.get(k, 0.0) for k in ("u", "v", "w")]
        out["speed"] = float("{:.6g}".format(math.sqrt(sum(c * c for c in u))))
        out["alpha"] = round(math.degrees(math.atan2(u[2], u[0])), 4) + 0.0
        if "turb-intensity" in v:
            out["intensity"] = round(100 * v["turb-intensity"], 6)
        if "turb-viscosity-ratio" in v:
            out["viscosity_ratio"] = v["turb-viscosity-ratio"]
    out["fsi_surfaces"] = mesh.names("wall")
    out["zones"] = zone_proposal(mesh, out["fsi_surfaces"])
    return out


def zone_proposal(mesh, fsi_surfaces):
    '''
    Dynamic mesh zones of the other surfaces: flat zones that touch an FSI surface deform in their plane, because
    their nodes have to follow the wing; all others stay where they are.
    '''
    touching = mesh.touching(fsi_surfaces) if fsi_surfaces else []
    zones = {}
    for z in mesh.zones:
        if z.name in fsi_surfaces:
            continue
        plane = mesh.plane(z.name) if z.name in touching else None
        zones[z.name] = {"type": "plane", "point": plane[0], "normal": plane[1]} if plane else {"type": "stationary"}
    return zones
