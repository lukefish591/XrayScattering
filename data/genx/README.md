# GenX fit snapshots

JSON snapshots of fitted GenX models, read by the BornAgain tab ("GenX fit (imported)").
They contain measured data, so they are git-ignored; only this README is tracked.

Create one with GenX's own Python (the app's venv does not need GenX):

```bash
~/Developer/genx/run-genx-python.sh tools/genx_export.py path/to/fit.hgx
```

or drop the `.hgx` on the upload box in the app's BornAgain tab, which runs the same
command (set `GENX_PYTHON` to point elsewhere). Uploaded files are kept in `uploads/`.

Each snapshot (`format: genx-fit/1`) holds the resolved layer stack top-down with
delta/beta at the fit's wavelength, total sigma, interdiffusion sigma_i and roughness
sigma_r = sqrt(sigma^2 - sigma_i^2), the interdiff lateral parameters (h, eta_x, eta_z),
the parameter table, and every dataset: measured x/y/error, GenX's y_sim, the
(2theta, theta) of each point and the instrument settings GenX used for it.
