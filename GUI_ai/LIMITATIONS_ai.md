# Limitations and future work

Of the CoCoNuT AWEsim GUI, on 22.12.2026. Update this file when something changes.

## Limitations

**What the GUI covers**
- Only the type *Single solver: CFD* works from mesh to plots.
- *FSI* and *Single solver: CSM*: the GUI writes a first `parameters.json` (from the tube example) and checks files. The
  coupling, mapping and Abaqus settings have to be edited in that file by hand, and this has not been run yet.
- *FSI + RBM* cannot be launched. The Fluent wrapper needs six moving cell zones (Pazi has one), and CoCoNuT couples it
  one way only.
- The structure is not made in the GUI; an existing Abaqus `.inp` is needed.

**PRE with Fluent**
- 3D meshes only, starting from an ASCII `.msh`; the mesh itself cannot be changed.
- Boundary conditions are set for velocity inlets and pressure outlets only. Other types keep what is in the mesh.
- One inflow for all inlets, in the x-z plane (x downstream, z up): no sideslip.
- Incompressible, single phase, constant properties; four turbulence models.
- Smoothing only (diffusion or spring), no layering or remeshing. Very large displacements can give negative volumes.
- The 3D view of the surfaces is a picture from one direction; it cannot be turned.
- **Stop iterating** acts after the current block of 5 steady iterations. The steady flow cannot be continued later:
  making the case again starts from the beginning.
- Tested with Fluent 2025R2 only. The journal answers Fluent's questions in a fixed order, so another version may need
  changes in `core/fluent_setup.py`.
- **Output planes** are part of the Fluent case: after adding, moving or removing one, the case has to be made again,
  steady iterations included (a few minutes for Pazi). The quantities and the interval are not part of the case.
- Output planes are flat and fixed in space, and the values are node values (interpolated by Fluent from the cells).
  They are written every N time steps; the last step only when the number of steps is a multiple of N.
- Only the planes x, y or z = constant get their cut with the wing, which the pictures need to leave out the inside of
  the wing. On a tilted plane the pictures fill the inside of the wing with interpolated values (the files are right).
- The text files take about 17 bytes per number: a plane of 15,000 points with 7 quantities is about 3 MB per export.

**SIM**
- Runs on the machine of the GUI: no queue, no multi-node.
- No restart from the GUI; `test_single_solver` cannot restart at all.
- *Stop this run* ends a simulation at once. CoCoNuT has no "finish this time step and stop", so the current step is
  lost.
- One solver call may take at most 10,000 s (`max_wait_time` in CoCoNuT's `tools.py`).
- The imposed motion follows one straight twist axis (any direction, not vertical), with sections perpendicular to it and
  the bending perpendicular to it, upward: no curved axis, no chordwise bending. With an axis that is not along y, nodes
  of the root section beyond the root point move, also out of the symmetry plane.

**POST**
- The data on the FSI surfaces (the results file of CoCoNuT) and the flow on the output planes, one time step at a
  time. No animation of a plane yet. For the full flow field, open the saved Fluent files.
- CoCoNuT's `Plot3d` colours by the norm, so suction looks like positive pressure. The GUI corrects this in its own
  plots (`signed` in `core/post.py`); the CoCoNuT scripts still have it.
- `plot_residuals.py`, `compare.py` and `animate_example.py` of CoCoNuT have fixed paths and run on import, so the GUI
  cannot use them.

## To know when judging results

- **Drag of Pazi.** Steady, 50 m/s, 4°, SST, 300 iterations: C_L 0.288 and C_D 0.0233. The OpenFOAM test run of mshGen on
  the same mesh gave C_L 0.297 and C_D 0.0163. The lift agrees within 3 %, but the drag is 40 % higher. The lower Reynolds
  number (342,000 instead of 500,000) explains only a part. Not investigated further (numerical schemes, convergence, wall
  treatment); do this before using the drag.
- **Fast imposed motions give large forces.** Pazi with 20 mm of tip bending in 1 ms gave a lift between -117 and 147 N,
  against 24 N at rest. The tip then moves at up to about 30 m/s. This run was made to test the moving mesh, not as a
  physical case.
- **A jump in the forces at time step 1** with zero displacement means that the steady flow was not converged.
- **The residuals of Pazi level off** at a continuity residual of about 1.3e-4, just above the default criterion of 1e-4,
  so the steady calculation runs to its maximum number of iterations unless you stop it. Lift and drag are settled after
  about 45 iterations.

## Future work

1. FSI: Coupling tab (algorithm, model, predictor, convergence, mapping) and Abaqus settings, tested on the tube example.
2. Structure of the Pazi wing (geometry, material, mesh, surfaces), then FSI for Pazi.
3. More plots: spanwise loads, pressure coefficient, coupling residuals, animation of a plane, AWEsim scripts.
4. Outputs of the structure, chosen in PRE – CSM (with M5): displacement in time of the tip nodes (leading and trailing
   edge) and stress at the root, see PLAN.md, PRE – CSM.
5. Output planes: change a plane without the steady iterations (read the case and data, make the planes, write them);
   lines and points (probes) besides planes.
6. Restart, queue, multi-node, series of runs.
7. OpenFOAM and Kratos; 2D and axisymmetric cases.
8. FSI + RBM, control and dynamics as disciplines.
