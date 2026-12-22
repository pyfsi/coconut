**Why planes.** CoCoNuT saves the data on the FSI surfaces only: the displacement of the nodes and the pressure and traction
on the faces. The flow around the wing (the section of an airfoil, the tip vortex in the wake) is only in the Fluent data
files, which are large and saved every few time steps at most. An output plane is a cut through the volume mesh. Fluent
writes the chosen quantities on it during the simulation, as small text files.

**How.** In step 5 the journal makes each plane in the case:

    /surface/plane-surface <name> zx-plane <y>                    (y = constant; yz-plane: x, xy-plane: z)
    /surface/plane-surface <name> point-and-normal x y z normal nx ny nz
    /surface/iso-surface y-coordinate <name>_wall <FSI surfaces> () () <y> ()

The last line is the cut of a plane x, y or z = constant with the FSI surfaces: the outline of the wing in the plane.

After every time step, CoCoNuT's `fluent.jou` runs the Fluent commands of `end_of_timestep_commands` in
`parameters.json`, just before the step counter goes up. When the step number $k$ is a multiple of the interval $N$, the GUI
adds an export there:

    /file/export/ascii "planes/<name>_timestep<k>.csv" <name> () yes <quantities> () no

The files are in `CFD/planes/` of the run, one per plane and per written step; the cut with the FSI surfaces (only its
coordinates) in `CFD/planes/wall/`. Step 0 is the initial flow; the last step is
written only when the number of time steps is a multiple of $N$. Each row is one point of the plane: node number, $x$, $y$,
$z$ and the quantities, as node values. Fluent puts the columns in its own order, so read them by the names in the first
line. Pandas reads a file with `pd.read_csv(file, skipinitialspace=True)`. In ParaView use the CSV reader, then *Table To
Points*.

The planes are part of the Fluent case: choose them before making it. After you add, move or remove a plane, make the
case again (step 5). Step 5 also writes the initial flow on the planes, in `PRE/CFD/setup/planes/<name>_initial.csv`, with
the same quantities as during the simulation; it is shown under the residuals, lift and drag. The quantities
and the interval are only in `parameters.json`: changing them needs **Take over from PRE** in SIM, not a new case. A plane
stays where it is. Fluent cuts the moving mesh again at every export, so a section through the wing shows the deformed
wing.

**Quantities.** Every turbulence model has the static pressure $p$, the total pressure, the velocity $\mathbf{u}$ and the
vorticity $\boldsymbol{\omega} = \nabla \times \mathbf{u}$. Fluent's `q-criterion` is a normalised form of

$$Q = \tfrac{1}{2}\left(\lVert \boldsymbol{\Omega} \rVert^2 - \lVert \mathbf{S} \rVert^2\right),$$

with $\mathbf{S}$ and $\boldsymbol{\Omega}$ the symmetric and antisymmetric parts of $\nabla \mathbf{u}$. In a vortex,
rotation wins, so $Q > 0$. The turbulence quantities ($k$, $\omega$, $\varepsilon$, turbulent viscosity) are offered only
for the models that have them: Fluent stops the journal at an unknown name. POST also shows the pressure coefficient

$$C_p = \frac{p}{\tfrac{1}{2}\rho V^2},$$

with $p$ the gauge pressure, which is 0 far away from the wing.

**Disk space.** One file has $n_p (4 + n_q)$ numbers of about 17 bytes, with $n_p$ the number of points of the plane and
$n_q$ the number of quantities. A run writes $\lfloor n_t / N \rfloor + 1$ files per plane, with $n_t$ the number of time
steps. The text above gives the estimate as soon as step 5 has written the initial flow on the planes.

**The pictures.** The files have no connectivity, so the GUI connects the points by Delaunay triangles. A triangle with
its three corners on the cut with the FSI surfaces lies inside the wing and is left out (grey). On a tilted plane there
is no such cut, so the inside of the wing is filled in. *Around the wing* and *Close to the wing* show the wing with a
margin of once or a quarter of its size; the colours cover the points in view. The arrows are the velocity components
in the plane, for example $(v, w)$ in a plane $x$ = constant, which shows the tip vortex: choose those components among
the quantities to get arrows (a tilted plane needs all three). $C_p$ needs the pressure.

Files: {link:outputs} · {link:fluent-end} · {link:fluent-next} · {link:post-planes}
