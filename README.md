# su2plot

Scope: SU2 VTU/VTP I/O, VTU field and shape plots, and numeric CSV series plots.
Status: 0.1.2 release candidate. Source of truth: `src/su2plot/` and `su2plot --help`.

Install with `python -m pip install .` or `python -m pip install -e .` in an isolated environment. Use Python 3.11 or newer with NumPy and Matplotlib. The package runs without SU2 or the optimization parent.

```python
from su2plot import plot_field, plot_shape, plot_series, inspect

plot_field(
    "solution.vtu", field="Pressure", output_dir="figures", filename="pressure.png"
)
plot_shape(["before.vtu", "after.vtu"], output_dir="figures")
plot_series("history.csv", x="Iteration", columns=["CL", "CD"], output_dir="figures")
print(inspect("solution.vtu"))
```

```text
su2plot inspect solution.vtu
su2plot field solution.vtu --field Pressure --output-dir figures --filename pressure.png
su2plot field volume.vtu --field Velocity --component magnitude --slice-axis z --slice-at 0.5 --output-dir figures
su2plot shape before.vtu after.vtu --output-dir figures
su2plot series history.csv --x Iteration --columns CL CD --output-dir figures
```

When a field name occurs on both points and cells, use `--association`. A vector needs `--component 0` (zero-based) or `--component magnitude`. For matching colour scales across figures, pass the same `--limits MIN MAX`. Output names may end in PNG, PDF or SVG.

Volume slices support tetrahedra and hexahedra. Surface slices draw plane intersections as coloured segments. VTU/VTP I/O has no VTK dependency.

`su2plot.vtu` also provides `read_su2_vtu`, `triangles`, `write_polydata`,
`write_unstructured`, `extract_mesh_from_vtu`, `vtu_to_csv`, and
`VtuFormatError`. These functions serve runtime mesh and result artifacts in
the optimization parent as well as independent file conversion. VTU Float32
values are for visualization; use the run's result records for reported values.

## Development checks

Run `ruff check --no-cache .`, `ruff format --check --no-cache .` and
`PYTHONPATH=src python -m unittest discover -s tests` from the checkout.
