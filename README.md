# su2plot

Scope: standalone visualization of SU2 VTU meshes and numeric CSV tables.
Status: initial Stage 3 candidate. Source of truth: `src/su2plot/` and the command help.

Install with `python -m pip install .` or `python -m pip install -e .` in an isolated environment. Python 3.11 or newer, NumPy and Matplotlib are required. SU2 and the optimization parent are not required.

```python
from su2plot import plot_field, plot_shape, plot_series, inspect

plot_field("solution.vtu", field="Pressure", output_dir="figures", filename="pressure.png")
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

Volume cells currently support tetrahedra and hexahedra for planar slices. For a surface slice, the command draws the plane intersection as coloured segments. The library reads SU2's VTU XML format without VTK.
