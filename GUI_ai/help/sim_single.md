Only one solver runs; the other is replaced by an imposed input. For the flow solver this input is the displacement of the
wing. It tests the Fluent case and the mesh motion before the coupling is added.

- **Zero**: the wing does not move. The forces should stay at their steady values.
- **Bending and twist** of a wing clamped at its root, along a straight **twist axis** from the root point $\mathbf{p}$ in the
  direction $\mathbf{d}$ (unit vector, from the root to the tip; "0, 1, 0" is along $y$). A section of the wing is a plane
  perpendicular to the axis, at a distance $a = (\mathbf{r} - \mathbf{p})\cdot\mathbf{d}$ along it, with $\eta = a/b$ and half-span
  $b$ (nothing moves before the root, $\eta < 0$):

$$w = A\,s(t)\,\eta^2, \qquad \theta = \theta_{tip}\,s(t)\,\eta$$

  with $s(t)$ a smooth ramp $\tfrac12(1-\cos(\pi n/N))$, constant after $N$ steps, or $\sin(2\pi f t)$. With $\mathbf{q}$ the
  vector from the axis to the point, the displacement is a rotation of the section around the axis, nose up, plus the bending:

$$\Delta\mathbf{r} = \mathbf{q}\,(\cos\theta - 1) + (\mathbf{d}\times\mathbf{q})\sin\theta + w\,\mathbf{u}$$

  where $\mathbf{u}$ is $z$ without its part along the axis: perpendicular to the axis, upward ($z$ for an axis along $y$, or
  a swept one in the $x$-$y$ plane). For a new motion file the GUI proposes the axis along $y$ from the root of the FSI
  surfaces (their lowest $y$), with $b$ the span of the surfaces.

  The two charts show the tip of the wing (the node of the FSI surfaces farthest along the axis): the bending $w$ of its point
  on the axis and its twist $\theta$, computed from the displacement that `SIM0/dummy_solver.py` gives. The GUI writes that
  file. The checks before a launch stop a direction that is zero or vertical, and a motion that moves no node (the wing at
  or before the root point), and warn when the tip of the wing is not a half-span from the root, when the wing starts beyond
  the root, or when part of it lies before the root.
- **Own class**: any class in your own `dummy_solver.py`, with `calculate_displacement(x, y, z, n)` or `get_input`.

The log shows the norm of the input $\|x\|$ and of the output $\|y\|$ (pressure and traction) for every step. There are no coupling
iterations. A run cannot be restarted.

CoCoNuT files: {link:single} · {link:single-input} · {link:dummy}
