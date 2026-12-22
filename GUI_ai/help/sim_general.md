`Analysis` runs the time steps; in every step the coupled solver calls the solver(s) and saves the results.

- **delta_t** and **number of time steps** give the simulated time $T = N\,\Delta t$. For a wing, compare with the convective
  time $t_c = c/U$: about 20 steps per $t_c$ is a normal start, and at least 20 to 50 steps per period of a motion.
- **Write results** is the interval (in time steps) for the pickle file with the interface data, used in POST.
- **Save Fluent files** is the interval for the case and data files of Fluent (0: never). They are large; the pickle file
  does not need them.

Every option is in `SIM0/parameters.json`. The GUI changes only the values shown and keeps all others.

CoCoNuT files: {link:analysis} · {link:run} · {link:coupled-save} · {link:fluent-save}
