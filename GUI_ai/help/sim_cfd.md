- **Flow iterations**: the most Fluent iterations per solver call. Fluent stops earlier when its residuals reach the criterion
  set in PRE.
- **max_nodes_per_face**: size of the arrays with the nodes of a face. It must be at least the largest number of nodes of a face
  on the FSI surfaces; the GUI reads that from the mesh. (mshGen meshes have faces with more than 4 nodes at the wing tip.)
- **Forces**: after every time step the GUI lets Fluent print drag and lift in `fluent.log` (`end_of_timestep_commands`), for the
  half wing, in the directions

$$\mathbf{e}_D = (\cos\alpha, 0, \sin\alpha), \qquad \mathbf{e}_L = (-\sin\alpha, 0, \cos\alpha)$$

- **Output planes** (PRE – CFD, step 4): the same `end_of_timestep_commands` let Fluent write the flow on the planes every
  chosen number of time steps, in `CFD/planes/` of the run. After a change of the quantities or the interval in PRE, press
  **Take over from PRE**.

- **Residuals** (5. Follow a run): the scaled residuals of Fluent for the last 2000 flow iterations, on a log scale that
  always includes $10^0$. A dashed line marks the start of each time step (hover over it for its number); with more than 60
  time steps in view, only every 2nd, 5th, 10th, ... time step has a line (the title says which). Within a time step the
  residuals should fall by a few orders of magnitude before the next one starts.

CoCoNuT starts Fluent with `fluent.jou`, and exchanges files and messages (`*.coco`) with it. One solver call may take at most
10,000 s.

CoCoNuT files: {link:fluent-params} · {link:fluent-jou} · {link:fluent-loop} · {link:fluent-traction} · {link:fluent-zones} ·
{link:messages}
