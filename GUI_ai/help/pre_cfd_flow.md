The flow is incompressible with a constant density $\rho$ and viscosity $\mu$. The velocity at the inlet follows from
the speed $V$ and the angle of attack $\alpha$, in the x-z plane (x downstream, z up):

$$\mathbf{u} = V\,(\cos\alpha,\; 0,\; \sin\alpha), \qquad Re = \frac{\rho V c}{\mu}$$

The turbulence at the inlet is given by the intensity $I = u'/V$ and the viscosity ratio $\mu_t/\mu$. Fluent makes
$k = \tfrac{3}{2}(V I)^2$ and $\omega = \rho k/\mu\,(\mu_t/\mu)^{-1}$ of these. Spalart-Allmaras uses only the ratio.

**Time in the CoCoNuT simulation.** *Unsteady*: CoCoNuT runs time steps of size `delta_t` (set in SIM), with the
order in time chosen here. *Steady*: every coupling iteration continues the steady iterations, for a static equilibrium.
This must be the same in the Fluent case and in `parameters.json`; CoCoNuT stops if it is not. The flow at the start comes
from step 5, which is always a steady calculation.

**Residual criterion.** For every equation, Fluent stops iterating when its scaled residual is below this value: in the
steady calculation of step 5 and in every solver call of the simulation (at most "Flow iterations" in SIM).

CoCoNuT files: {link:fluent-case} · {link:fluent} · {link:modules}
