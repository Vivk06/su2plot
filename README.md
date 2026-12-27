# su2plot

Plot SU2 VTU fields and shapes, inspect VTU data, and plot numeric CSV series.
The package works independently of SU2 and the optimization parent. It also
provides VTU readers and VTU/VTP writers for Python workflows.

## Install

Python 3.11 or newer is required. Clone the repository and install it in a
virtual environment; pip installs NumPy and Matplotlib as dependencies.

```sh
git clone https://github.com/Vivk06/su2plot.git
cd su2plot
python3 -m venv .venv
. .venv/bin/activate
python -m pip install .
su2plot --help
```

For development from the checkout, use `python -m pip install -e .` in place of
`python -m pip install .`. The `su2plot` command and Python API are available
from the active environment.

## Quick start

From the checkout, plot the included sample CSV:

```sh
su2plot series examples/series.csv --x Iteration --columns CL CD --output-dir figures
```

For your own SU2 results, inspect a VTU file to see its field names, then plot a
field or compare shapes:

```sh
su2plot inspect solution.vtu
su2plot field solution.vtu --field Pressure --output-dir figures --filename pressure.png
su2plot shape before.vtu after.vtu --output-dir figures
```

A volume slice and a vector magnitude use these options:

```sh
su2plot field volume.vtu --field Velocity --component magnitude --slice-axis z --slice-at 0.5 --output-dir figures
```

When a field name occurs on both points and cells, use `--association point` or
`--association cell`. For a vector, use `--component 0` (zero-based) or
`--component magnitude`. Pass the same `--limits MIN MAX` to field plots for
matching colour scales. Output filenames may end in PNG, PDF or SVG. Volume
slices support tetrahedra and hexahedra; surface slices draw plane
intersections as coloured segments.

The same plotting functions are available in Python:

```python
from su2plot import inspect, plot_field, plot_series, plot_shape

print(inspect("solution.vtu"))
plot_field("solution.vtu", field="Pressure", output_dir="figures")
plot_shape(["before.vtu", "after.vtu"], output_dir="figures")
plot_series("history.csv", x="Iteration", columns=["CL", "CD"], output_dir="figures")
```

The public Python interface is described in [docs/api.md](docs/api.md).
`su2plot.vtu` also provides `read_su2_vtu`, `triangles`, `write_polydata`,
`write_unstructured`, `extract_mesh_from_vtu`, `vtu_to_csv`, and
`VtuFormatError`. VTU/VTP I/O has no VTK dependency. VTU Float32 values are
for visualization; use the run's result records for reported values.

## Development checks

From the checkout, run `ruff check --no-cache .`,
`ruff format --check --no-cache .` and
`PYTHONPATH=src python -m unittest discover -s tests`.
