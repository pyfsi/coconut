# CoCoNuT AWEsim GUI

A browser GUI (Panel) that takes a case from a Fluent mesh to a finished CoCoNuT simulation, in three steps:
**PRE** (make the solver case), **SIM** (set `parameters.json`, launch, follow) and **POST** (plot the results).

Status: a single flow solver (`test_single_solver` with Fluent) works from start to end. FSI is next.
The plan is in [PLAN.md](PLAN.md); what does not work yet is in [LIMITATIONS_ai.md](LIMITATIONS_ai.md).

## Start

```bash
GUI_ai/run_gui.sh          # optional argument: the port, 5007 by default
```

The script prints the address and the login (user name and password, kept in `GUI_ai/.private/users.json`, made at the
first start and readable only by you). Open <http://localhost:5007/app>; VS Code Remote forwards the port by itself
(PORTS tab). After a change of the GUI's code, stop the script (Ctrl+C) and start it again.

The green bar holds the discipline (CFD, CSM, Coupling), a quote of the day and **Undo** / **Redo**, which go through every
edit since the case was opened, also across steps. Nothing is written until you press **Save** (or make, copy or launch
something, which saves first).

Simulations are independent of the GUI: they go on when you close the browser, stop the GUI or log out, and the GUI
finds them again.

## A first simulation with Pazi

1. Select the case `Pazi` and the type **Single solver: CFD**.
2. **PRE**: the inflow, FSI surfaces and dynamic mesh zones are filled in from the mesh. Check them and press
   **Make Fluent case**. Fluent first computes a steady flow, the start of the simulation, then switches the case to
   unsteady. Press **Stop iterating** when the residuals, lift and drag no longer change: Fluent keeps that flow and
   writes the case. For Pazi, lift and drag after 45 iterations equal those after 300 (2 instead of 8 minutes).
   **Abort** stops Fluent without writing a case. To keep the flow field for later, add **output planes** (step 4)
   before making the case: during the simulation Fluent writes the flow on them every few time steps, as CSV files.
   The case writes the initial flow on them too, shown under the residuals, lift and drag.
   Then copy the case to SIM0.
3. **SIM**: press **Take over from PRE** if PRE changed since the copy. Set the time step, number of steps and imposed
   motion: bending and twist of the tip, around a twist axis from a root point (x, y, z) in a direction (x, y, z), e.g.
   0, 1, 0 along y; the charts show both at the tip of the wing, in time. Press **Save**, give a description and launch. The GUI copies `SIM0` to `SIM_<description>` and runs
   there, so `SIM0` stays clean for the next run. Under **Follow a run** the Fluent residuals have a dashed line at the
   start of every time step.
4. **POST**: choose one or more runs and a plot (**Flow on a plane** for the output planes). Pictures are saved in
   `POST/`.

A new case needs only a mesh: create it in the left column and put the `.msh` in `cases/<case>/PRE/CFD/`.

## Case folder

| Path in `cases/<case>/` | Contents |
|---|---|
| `case.json` | type of problem and the settings of PRE |
| `PRE/CFD/` | mesh, Fluent case and data; `setup/` has the journal and log that made them, and the initial flow on the output planes (`setup/planes/`) |
| `SIM0/` | `parameters.json`, `dummy_solver.py` (imposed motion), `run_simulation.py`, `CFD/`, `CSM/` |
| `SIM_<description>/` | one run: a copy of SIM0 with `coconut.log`, `CFD/fluent.log` and the results; the flow on the output planes in `CFD/planes/<plane>_timestep<k>.csv` |
| `POST/` | saved pictures and animations |

`parameters.json` is the only place of the simulation settings. You can edit it by hand: the GUI keeps what it does not
know. A `dummy_solver.py` you wrote yourself is used, never overwritten.

## Add a plot

Put a file in `post_scripts/`; it appears in POST by itself. `section.py` is a good example. It needs:

```python
TITLE = "Name in the list"
ABOUT = "One sentence; {link:post-plot2d} makes a link to a CoCoNuT file (keys in core/links.py)"

def options(runs):                  # {argument of plot: (label, [choices] or {label: value} or (min, max), default)}
    return {"step": ("Time step", (0, 10), 10)}

def plot(runs, step):               # runs: core.post.Run objects; run.results is CoCoNuT's PostProcess
    ...
    return figure                   # a matplotlib figure, or the path of a file
```

## Code

| | |
|---|---|
| `app.py`, `source.py` | window; page that shows a CoCoNuT source file at the right line |
| `ui/` | one file per page (`pre_cfd.py`, `pre_csm.py`, `sim.py`, `post.py`) and shared pieces |
| `core/` | everything without a browser: mesh reader, Fluent journal, `parameters.json`, launch, logs, links |
| `help/` | explanations and equations (Markdown) |
| `post_scripts/` | the plots of POST |
| `tests/` | `python tests/test_core.py`; with `COCONUT_GUI_FLUENT=1` also a complete run on a tiny mesh |

Run the tests after updating CoCoNuT: they also check that every link still points to the right text.
