Three groups of surfaces:

- **FSI surfaces** are moved by CoCoNuT: every node gets the displacement of the structure, $\mathbf{x} = \mathbf{x}_0 +
  \mathbf{u}(t)$. CoCoNuT makes their dynamic mesh zones itself: {link:fluent-dyn}, {link:fluent-udf}.
- **Deforming in a plane**: the nodes slide in the plane (point and normal). Needed for a surface that touches an FSI
  surface, such as the symmetry plane at the wing root, because the shared nodes move.
- **Stationary**: the nodes stay where they are. For the far field.

The nodes inside the volume follow by smoothing. No cells are added or removed (no layering or remeshing).

**Diffusion** (default, best for hexahedra) solves for the mesh velocity $\mathbf{u}$

$$\nabla\cdot(\gamma\,\nabla\mathbf{u}) = 0, \qquad \gamma = \frac{1}{d^{\,\alpha}} \;\text{(boundary distance)} \quad\text{or}\quad
\gamma = \frac{1}{V^{\alpha}} \;\text{(cell volume)}$$

A larger $\alpha$ keeps the cells near the wing stiffer, so the boundary layer moves with the wall and the far cells take the
deformation. Range 0 to 2; 1.5 is a common choice for external flow.

**Spring** treats the edges as springs with stiffness $k_{ij} = k/\sqrt{|\mathbf{x}_i-\mathbf{x}_j|}$. It is meant for
tetrahedra; with "spring on all elements" it also works for hexahedra, for small displacements.

"Negative cell volume" in the log means the smoothing could not follow: use a larger $\alpha$, more iterations or a smaller
time step.

CoCoNuT files: {link:fluent-case} · {link:fluent-dyn} · {link:fluent-udf} · {link:tube}
