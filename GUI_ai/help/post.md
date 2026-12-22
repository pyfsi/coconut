The plots use CoCoNuT's own classes for the results file (`*_results.pickle`), which holds the interface data of every saved
time step: displacement $x$ on the nodes, pressure and traction $y$ on the faces. **Flow on a plane** reads instead the files
that Fluent wrote on the output planes of PRE (`CFD/planes/` of the run); see the explanation of PRE – CFD, step 4.

A plot is one file in `GUI_ai/post_scripts/`, with `TITLE`, `ABOUT`, `options(runs)` and `plot(runs, **options)`. A new file
there appears in the list by itself; copy one of the existing files to start.

CoCoNuT files: {link:post} · {link:post-plot3d} · {link:post-plot2d} · {link:post-time} · {link:post-anim} · {link:post-residuals}
