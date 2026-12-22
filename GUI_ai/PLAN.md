# CoCoNuT AWEsim GUI – plan

Status (22.12.2026): **M0 to M3 are done, and three rounds of your comments are in (section 10): the second added output
planes for the flow field, the third the twist axis and charts in SIM and the same spacing on all pages. M4 (FSI) comes
next.** All proposals of draft 1 were agreed.
How to use the GUI is in [README.md](README.md), what is missing in [LIMITATIONS_ai.md](LIMITATIONS_ai.md).
Living document: update it when decisions are taken or milestones are done.

## 1. Goal

A browser GUI, in the style of the mshGen GUI, that takes a case from a mesh to a finished simulation:
**PRE** (prepare the solver cases) → **SIM** (set `parameters.json`, launch, follow) → **POST** (visualise).
First target: the Pazi wing with `test_single_solver` on Fluent; then FSI with Abaqus, once the structure exists.

## 2. Decisions

| Topic | Decision |
|---|---|
| Framework | Panel, same as mshGen: `run_gui.sh`, localhost only, password login, VS Code port forwarding; port 5007 |
| Python | `Anaconda3-python/2023.09-0` (Python 3.11.5, Panel 1.2.3), as mshGen; meets CoCoNuT's minimum of 3.11 |
| Source code | Only in `GUI_ai/`. CoCoNuT itself is not changed |
| Case data | The running GUI reads and writes `cases/<case>/` |
| CFD solver | Fluent only, `v2025R2` by default (newest wrapper in CoCoNuT; the cluster also has 2026R1, without wrapper) |
| CSM solver | Abaqus `v2024` (as the tube example) |
| Template | `examples/tube/fluent3d_abaqus3d` (FSI) and `examples/test_single_solver` |
| Launch | On the machine where the GUI runs; no queue yet |
| Coupling | Own tab in the green row, for FSI only |
| Air for Pazi | Fluent's air: ρ = 1.225 kg/m³, μ = 1.7894e-5 Pa s (Re = 342,000) |
| First Pazi run | Steady flow as initial solution, then unsteady with `delta_t` = 1e-4 s: zero displacement, then bending |
| Wing root | Clamped at `symRoot`, which is a deforming plane so the mesh can slide |

## 3. Layout

```
┌──────────────────────────────────────────────────────────────────────────────┐
│ logo CoCoNuT AWEsim  [ CFD ][ CSM ][ Coupling ]  quote of the day  Undo Redo   │  green
├──────────────────┬───────────────────────────────────────────────────────────┤
│ Case   [Pazi  v] │  PRE – CFD                                                  │
│ Type   [single v]│                                                             │
│ Solver [CFD    v]│  inputs            |  plot / table / file status            │
│ Save   Revert    │  ...               |                                        │
│ Status           │  > Explanation and equations                                │
│  files, problems │  > CoCoNuT files used here (links)                          │
│ Steps            │                                                             │
│  o PRE    ⚠      │                                                             │
│  o SIM    ○      │                                                             │
│  o POST   ○      │                                                             │
│ New case         │                                                             │
└──────────────────┴───────────────────────────────────────────────────────────┘
```

- The left column selects **what** (case, type of problem, step); the green row selects the **discipline**.
- Marks as in mshGen: ✔ done, ⚠ outdated or needs attention, ✖ error, ○ not done, ▶ running.
- **Coupling** has its own tab (M4). The coupling algorithm, predictor, convergence criteria and mappers
  belong to neither CFD nor CSM, so they get their own tab, visible only in SIM and only for FSI.

### Type of problem

| Type | Disciplines | Needed in `SIM0` | Coupled solver |
|---|---|---|---|
| Single solver, CFD | CFD | Fluent `.cas.h5` + `.dat.h5`, `dummy_solver.py` (optional) | `test_single_solver`, `solver_index` 0 |
| Single solver, CSM | CSM | Abaqus `.inp`, `dummy_solver.py` (optional) | `test_single_solver`, `solver_index` 1 |
| FSI | CFD, CSM, Coupling | both of the above, without `dummy_solver.py` | `iqni` by default; others selectable |
| FSI + RBM | CFD, CSM, Coupling | FSI files + AWEbox motion files + 6 moving cell zones | `one_way` only |

FSI + RBM is shown but disabled when the mesh cannot support it. The wrapper needs six moving cell zones (wing,
elevator, two rudders, two ailerons); Pazi has one (`fluid`).

## 4. Case folder

```
cases/Pazi/
  case.json             type of problem + PRE choices (only what has no other home)
  PRE/CFD/              Pazi.msh, case_pazi.cas.h5/.dat.h5, setup.json (settings they were made with)
    setup/              setup_fluent.jou (generated), setup.log, summary.txt
  PRE/CSM/              structure (later)
  SIM0/                 clean, launchable, never run in
    parameters.json  run_simulation.py  dummy_solver.py  CFD/  CSM/
  SIM_<description>/    copy of SIM0 made at launch + coconut.log, run.json (pid, start, state)
  POST/<run>/           saved figures and animations
```

- **`parameters.json` in SIM0 is the only source for the SIM settings.** The GUI reads it, edits it and keeps keys it
  does not know, so editing by hand stays possible.
- PRE results go to SIM0 with an explicit **Copy to SIM0** button, which copies only the files the solver needs. If PRE
  is changed afterwards, SIM is marked ⚠. If the SIM0 copy was changed by hand, the GUI asks before overwriting it.
- Launch asks for a description, refuses an existing `SIM_<description>`, copies SIM0 and runs in the copy.

## 5. Steps

### PRE – CFD (Fluent, starts from the `.msh`)

1. **Check the folder**: which files exist, and which are outdated.
2. **Read the mesh** (Python, without Fluent): zones, types, face counts, boundary conditions in the file, nodes per
   face, extents. Shown as a table and a 3D view of the surfaces.
3. **Flow set-up**: steady/unsteady, material (ρ, μ), turbulence model, inlet velocity and angle of attack, turbulence
   at the inlet, schemes, convergence criteria. Pre-filled from the conditions mshGen wrote in the mesh.
4. **FSI surfaces**: choose the surfaces CoCoNuT moves (Pazi: wingUp, wingDown, wingTip). They are excluded from step 5.
5. **Dynamic mesh zones** for all other surfaces: *stationary*, *deforming plane* (point + normal) or *not set*.
   Proposal for Pazi: `symRoot` deforming in the plane y = 0; `symTip`, `inlet`, `outlet` stationary.
6. **Smoothing**:
   - *Diffusion* (proposed default: the mesh is hexahedral): ∇·(γ∇u) = 0, with γ = 1/d^α (distance to the wall) or
     γ = 1/V^α (cell volume). A larger α keeps the cells near the wing stiffer.
   - *Spring* (as in the tube example): k_ij = k / √|x_i − x_j|; needs "spring on all elements" for hexahedra.
   - Layering and remeshing stay off (first version).
7. **Initial flow**: a steady calculation, also when the simulation is unsteady: CoCoNuT needs a `.dat` file, and a
   developed flow is a better start than a uniform one. Fluent iterates in blocks of 5 and looks for the file
   `stop_iterating` between blocks, so **Stop iterating** ends the iterations and keeps the flow; **Abort** kills Fluent.
8. **Make Fluent case**: writes `setup_fluent.jou`, runs Fluent in batch with a live log, and checks the result.
9. **Output planes** (round 2): planes x, y or z = constant, or through a point with a normal, made in the case. The
   quantities (pressure, velocity, vorticity, Q, turbulence quantities of the model) and an interval of N time steps go
   to `end_of_timestep_commands`, so Fluent writes `CFD/planes/<plane>_timestep<k>.csv` during the run. The initial
   flow on the planes is written in PRE and shown there; POST shows the planes of the runs (**Flow on a plane**).

The time step and the dynamic mesh zones of the FSI surfaces are not set here: CoCoNuT does that in `fluent.jou`.

### PRE – CSM

First version: file check only, and "bring your own `.inp`". The GUI checks that the file has the surfaces and node sets
that match the FSI surfaces. Building the Pazi structure in the GUI is a later milestone.

**Outputs for POST** (round 2, to build with the CSM single solver test and then FSI, M5), like the output planes of CFD:
- **Tip nodes**: the leading and trailing edge at the tip, with their displacement in time (bending and twist of the tip).
- **Root nodes**: the nodes at the clamped root, with the stress there (and the reaction forces, which give the root
  bending moment).
- Proposal: PRE – CSM finds these nodes from the geometry (tip: largest y; leading and trailing edge: smallest and
  largest x there; root: y = 0), proposes them for a check, and writes node and element sets with history output requests
  (`U` on the tip sets; `S`, `MISES` and `RF` at the root) into the step of the `.inp`. The Abaqus wrapper runs every time
  step as its own job and keeps the `.odb` of every `save_results` steps, so POST collects the history output from those
  `.odb` files (with `abaqus python`) and adds plots of tip displacement and root stress in time.

### SIM

- **General**: steady/unsteady, `delta_t`, number of steps, save and restart intervals. Shows the derived physical time
  and the steps per convective time c/U.
- **CFD / CSM tabs**: version, cores, flow iterations, interface surfaces, `max_nodes_per_face` (from the mesh), saving.
- **Single solver**: the imposed input. *Zero*; *bending + twist*, w(y,t) = A·s(t)·η² and θ(y,t) = θ_tip·s(t)·η with
  η = a/b, a the distance along a twist axis from a root point in a given direction; s(t) a ramp or a sine; or your own
  class. The GUI writes `dummy_solver.py` and shows the bending and the twist of the tip in time.
- **Coupling tab** (FSI): algorithm (Gauss-Seidel, relaxation, Aitken, IQN-I, IQN-ISM, IBQN, explicit, one-way), model,
  predictor, convergence criteria, mappers. Each choice comes with its explanation, e.g. r^k = x̃^k − x^k.
- **parameters.json**: preview, and the differences with the saved file.
- **Checks before launch**: see section 7. Errors block the launch.
- **Launch**: button, description, live terminal output, Stop. The run writes to `coconut.log` and is independent of the
  GUI, so closing the browser or restarting the GUI does not stop it; the GUI reconnects to it.
- **Live graphs** (high level):
  1. progress: step n of N, time per step, expected end;
  2. single solver: ‖x‖ and ‖y‖ per step; FSI: residual per coupling iteration, iterations per step;
  3. Fluent residuals, with 10⁰ in the range and a dashed line at the start of every time step;
  4. lift and drag (through the wrapper's `end_of_timestep_commands`) and maximum displacement.

### POST

- Select one of the `SIM_*` runs; summary with `PostProcess` (time steps, model parts, time distribution).
- Existing CoCoNuT classes from `examples/post_processing/post_processing.py`: 2D and 3D plots of pressure, traction,
  displacement and coordinates, time evolution of a point, animations.
- Coupling residuals and comparison of runs. `plot_residuals.py`, `compare.py` and `animate_example.py` have fixed
  paths and run on import, so the GUI repeats their logic instead of calling them.
- Figures are saved in `POST/<run>/`. New scripts can be added as one file each, with a small fixed interface.

## 6. Links, explanations and code structure

- Every option has an ⓘ section: a short explanation, the equations, and links to the CoCoNuT file and documentation.
- A link opens **the local file inside the GUI**, at the right line. GitHub would show `master`, which differs from this
  branch (e.g. the rigid body motion in `fluent.py`). The online documentation is linked next to it.
- One table (`core/links.py`) holds all links; a test checks that every file and line still exists.

```
GUI_ai/
  PLAN.md  README.md  LIMITATIONS_ai.md  run_gui.sh
  app.py  source.py          window, case selection, steps, disciplines; page with a source file
  ui/                        pre_cfd.py  pre_csm.py  sim.py (settings, launch, follow)  post.py  view3d.py  common.py
  core/                      no GUI dependency, testable from the command line
    paths.py  solvers.py     folders and names; Fluent versions and modules
    case.py  parameters.py   case.json; parameters.json (read, edit, validate)
    msh.py                   Fluent mesh reader (zones, nodes per face, surfaces)
    fluent_setup.py          journal writer, runs Fluent
    outputs.py               output planes: Fluent commands, checks, files, pictures
    dummy.py                 dummy_solver.py writer
    sim.py  runner.py        copy to SIM0 and launch; start, find and stop a job
    stamp.py  monitor.py     time of every solver call; read the logs while they grow
    post.py  links.py
  post_scripts/              one file per plot
  help/                      explanations and equations (Markdown)
  tests/
```

## 7. Findings that became checks

Each of these is a check in the GUI, because it would break a run or give wrong results without a clear message.

| Finding | Consequence |
|---|---|
| **Pazi's `wingTip` has faces with up to 12 nodes** (68 of its 4985 faces have more than 4), from the non-conformal interface at the tip | `max_nodes_per_face` must be at least 12, not the 4 of the tube example. The GUI reads it from the mesh |
| **`fluent.py` stops reading the zone list at a name with a capital letter** (`line.islower()`); mshGen writes `wingUp` | Names must be lower case in `thread_names`. Fluent converts them itself when it reads the mesh (checked), and so does the GUI |
| **Two viscosities for Pazi**: mshGen used ν = 1e-5 m²/s (Re = 500,000), Fluent's default air has 1.46e-5 (Re = 342,000) | Chosen explicitly: Fluent's air (section 2) |
| `delta_t` can be given twice for a single solver, and `test_settings` wins (the example has 1e-4 and 0.05) | The GUI writes it once |
| `unsteady` must match the Fluent case | Checked before launch |
| Fluent saves a full case and data file every time step by default | The GUI measures the file size, shows the disk space needed, and proposes a larger interval |
| A solver call may take at most 10⁴ s (`max_wait_time` in `tools.py`) | Shown when the measured time per step comes close |
| An unknown quantity name in an export stops Fluent's journal, also inside the simulation | Only the names of the chosen turbulence model are offered (checked in 2025R2 for all four models) |
| Fluent's Tecplot export is binary now, and EnSight writes one folder per partition | The planes are written with the plain ASCII export: one CSV per plane and time step |
| The ASCII files have no connectivity, and guessing the inside of the wing from the spacing of the points fails on the stretched cells of mshGen | The cut of each plane with the FSI surfaces is written too; triangles with three corners on it are inside the wing |

The mesh in `PRE/CFD` is identical to the one in `mshGen/cases/Pazi`: 1.49 million cells; chord 0.1 m, half-span 0.55 m,
50 m/s, angle of attack 4°.

The Fluent questions behind `core/fluent_setup.py` were found by trying them in 2025R2. Worth remembering:
- `file set-batch-options n y n` lets Fluent stop at an error; otherwise it waits for ever.
- The turbulence intensity is in percent in the text interface, but a fraction in the mesh file.
- Switching to unsteady resets the pressure-velocity coupling to SIMPLE, so the schemes are set again after it.

## 8. Milestones

| | Delivers | Check | |
|---|---|---|---|
| M0 | Window, case selection, type of problem, status, file viewer | All pages open for every type of problem | ✔ |
| M1 | PRE – CFD | Fluent case of Pazi made from the `.msh`, with the right zones, models and dynamic mesh | ✔ |
| M2 | SIM for a single solver: `parameters.json`, launch, log, graphs | Pazi: (a) zero displacement, (b) bending without negative volumes; SIM0 unchanged | ✔ |
| M3 | POST | Plots of the runs, made with CoCoNuT's own classes | ✔ |
| M4 | FSI: Coupling tab, mapping, Abaqus settings | The tube example rebuilt through the GUI: same `parameters.json`, and the same results over the first steps | next |
| M5 | PRE – CSM and FSI for Pazi, with the outputs of the structure (tip displacement, root stress) | Needs the structure | |
| M6 | FSI + RBM, control/dynamics | Needs a mesh with moving zones and AWEbox files | |

M4 uses the tube because it has a structure: the FSI part can then be tested before the Pazi structure exists.

### Results of the checks with Pazi (20 cores, in a temporary copy; `cases/Pazi` was not changed)

| Run | Result |
|---|---|
| PRE, 300 steady iterations | 505 s; continuity residual 1.4e-4; half wing: lift 24.2 N, drag 1.96 N (C_L 0.288, C_D 0.0233) |
| (a) zero displacement, 5 steps | 95 s, 8 s per step; lift within 0.4 % and drag within 3 % of the steady values |
| (b) tip bending 20 mm and twist 2° in 10 steps, 12 steps | 322 s, 23 s per step; no negative volumes, SIM0 unchanged |

The lift agrees within 3 % with mshGen's OpenFOAM run on the same mesh, but the drag is 40 % higher: see
[LIMITATIONS_ai.md](LIMITATIONS_ai.md).

## 9. Open points

- Is the higher drag of Pazi important for your use? If so, compare schemes and wall treatment with OpenFOAM first.
- For M5: geometry, material and spar of the Pazi structure.

## 10. Rounds of comments

### Round 1 (22.12.2026)

| Comment | Done |
|---|---|
| Print the user name and password at the start | `run_gui.sh` prints them |
| Green bar: CoCoNuT green and logo, "AWEsim" smaller, no "-" | Green `#4cae4f` and `docs/logo.png`, as on the CoCoNuT website; favicon from `docs/` |
| Quotes in the bar, about coupled problems | `ui/quotes.py`: 88 quotes and facts, one per day |
| Undo / Redo | Every edit since the case was opened (100 steps), with a message saying what changed |
| PRE: remove the interactive WebGL view | Only the picture drawn on the server, now with a legend |
| Why "unsteady" in step 2 while Fluent computes a steady flow in step 4 | Renamed to "Time in the CoCoNuT simulation", with a sentence under it; step 4 is now "Initial flow and Fluent case" and says what Fluent does in which order; explanation added |
| FSI settings not in the Fluent journal? | On purpose: CoCoNuT makes them at the start of every simulation. A comment in the journal and a card "Added by CoCoNuT for the FSI surfaces" show these commands for the case |
| The Fluent case fails on "Stop" | Stop killed Fluent. Now **Stop iterating** keeps the flow and writes the case; **Abort** is the old stop, and is reported as such |

### Round 2 (22.12.2026)

| Comment | Done |
|---|---|
| PRE: choose outputs that are saved during the simulation, for POST. CFD: the flow field on planes | PRE – CFD step 5, **Output planes for POST**: planes in the case, quantities and interval to `end_of_timestep_commands`, initial flow shown in PRE, plane in the 3D picture; POST **Flow on a plane**. Tested on the box mesh (made, written at steps 0, 2, 4 of a bending run, cut of the bent wing) and on Pazi (section, spanwise cut and wake with the tip vortex) |
| CSM: tip nodes (leading and trailing edge) with their displacement, root nodes with the stress; for later | Written down in PRE – CSM above, for M5 |

### Round 3 (22.12.2026)

| Comment | Done |
|---|---|
| SIM: "Take over from PRE" before the options | First in 2. Fluent, with the surfaces and case it takes over next to it. It also sets `max_nodes_per_face`, one of the options under it |
| More space after "4. Check and launch"; consistent spacing and alignment, also in PRE and POST | The cause: Panel's Markdown pane, used for headings and some texts, is indented by 6.5 px and has more space above and below. All texts on the pages are now the GUI's own text pane (`ui/common.py`, `Md`), with the same left edge as the inputs: 10 px between blocks, 22 px above and 6 px below a heading. Checked by measuring all blocks of PRE, SIM and POST in the browser |
| SIM 3: a plot of the twist; the twist axis as (x, y, z) | Input "Twist axis through root point (x, y, z)": the axis is parallel to y through that point, and its y is the root where bending and twist start (before: x and z, root at y = 0; older `dummy_solver.py` files keep y = 0). Charts of the bending and the twist of the tip, side by side, computed from the displacement of `dummy_solver.py` |
| Fluent residuals: include 0 on the y-axis, and show the time steps | Log scale, so 0 cannot be on it: the range now always includes 10⁰, where the scaled residuals start. Dashed vertical lines at the start of every time step, with the step number on hover; at most 60 lines (then every 2nd, 5th, ... step). Also 10⁰ in the residuals of PRE |
| SIM is never marked done, even when a run has finished | The marks of PRE, SIM and POST in the left column were only refreshed after an edit, a launch or a new case, not when a run ended on its own: SIM stayed at ▶. The app now refreshes them every 2 s on every page (about 1 ms). SIM shows the state of the newest run: ▶ running, ✔ finished, ✖ failed, ⚠ stopped |
| No bullets before the files in the left column: the mark is the bullet | Done: one line per file, starting with ✔ or ○ |
| POST marked done while there are no runs (deleted on purpose) | POST counted any file in `POST/`. Now only pictures of runs that still exist (`POST/<run>/`) count; the pictures of deleted runs are kept, not removed |
| Why did the sine bending and twist not come through for Pazi? | The twist axis point was "0, 1, 0" (read as a direction along y), so the root was at y = 1 m, beyond the tip at 0.55 m: η = 0 for every node, and the log shows a norm of the displacement of 0 in every step. The charts were drawn at y = 1.55 m, outside the wing, so they showed the full sine. Now the charts show the tip of the FSI surfaces, a line under the inputs gives the root, the amplitude point and the y range of the wing, the launch is blocked when no node moves (warnings when the tip or root do not match), and a new motion file gets the root and half-span of the FSI surfaces |
| Remove the bullets in the check list too; (0, 1, 0) was meant as the direction of the axis | The check lists of PRE and SIM have no bullets; a wrapped line continues under its text. The twist axis is now a root point and a direction (from the root to the tip, any length): sections perpendicular to the axis, rotation around it, bending perpendicular to it and upward (z for an axis along y or swept in the x-y plane). Files from before keep the axis along y. Checks for a zero or vertical direction and for a wing before the root; tested with a swept axis, in the browser and in a Fluent run |
| PRE: output planes before making the case; the flow on the planes under the residuals, lift and drag; the flow fields had more quantities than chosen | Step 4 is now **Output planes for POST**, step 5 **Initial flow and Fluent case**, with the pictures of the initial flow on the planes under the residuals and the forces. The run files always had only the chosen quantities, but the initial files of PRE also had pressure and the three velocity components (for Cp and arrows in the picture), and the cut with the wing had the pressure. Now the initial files have exactly the chosen quantities and the cut only its coordinates (`export_command` without quantities: no answer "no"). Cp needs the pressure, arrows the velocity components in the plane; the picture says when the initial files were written with other quantities. Checked in a Fluent run and in the browser |
