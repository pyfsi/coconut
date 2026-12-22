**Why a steady calculation, when the simulation is unsteady?** CoCoNuT needs a flow to start from, at $t = 0$. A uniform
flow (only initialised) is a poor start: the first time steps would then have to develop the whole flow around the wing,
and the forces at time step 1 would show a jump of the order

$$\Delta p \sim \rho L\,\frac{\Delta u}{\Delta t},$$

which grows when the time step gets smaller. So Fluent first computes the steady flow, and only then switches the case to
unsteady. A jump in the forces at time step 1 with zero displacement means that the steady flow had not converged.

**How many iterations.** Fluent stops at the most iterations given here, or earlier when every scaled residual is below the
criterion of step 2. The residuals of a 3D wing often level off just above $10^{-4}$: watch the residuals and the lift and
drag, and press **Stop iterating** when they no longer change. Fluent then ends the iterations within 5 iterations, keeps
the flow, and goes on to write the case.

**Abort** stops Fluent at once: no case is written, and a case made earlier stays as it was.

**Output planes** (step 4) are made in the case, and Fluent writes the steady flow on them at the end: the pictures under the
residuals, lift and drag show it, with the quantities chosen for the simulation.

**The FSI surfaces** get no dynamic mesh zone here. At the start of every simulation CoCoNuT compiles its functions
(`fluent.c`) and makes a user-defined zone for every FSI surface, which moves the nodes with the displacement it gets
from the structure; it also sets the time step. The card "Added by CoCoNuT for the FSI surfaces" shows these commands for
this case.

CoCoNuT files: {link:fluent-jou} · {link:fluent-dyn} · {link:fluent-udf} · {link:fluent-case}
