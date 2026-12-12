# Python interface

Scope: public plotting and inspection calls. Status: current candidate. Source of truth: `src/su2plot/core.py`.

`read_vtu(path)` returns points, cells, cell types, point data and cell data. `inspect(path)` returns counts, bounds, field names and component counts. `select_field(mesh, name, association=None, component=None)` returns the resolved association and scalar values. `plot_field`, `plot_shape` and `plot_series` return the saved `pathlib.Path`.

All figure calls accept `output_dir` and `filename`; they create the output directory. `plot_field` accepts `limits=(min, max)` for matched scales, `overlay` for geometry comparison and `slice_axis` with `slice_at` for sections. Missing or ambiguous fields raise `PlotError`.
