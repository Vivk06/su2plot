"""Behavior checks on small VTU arrays, without image snapshots."""

import tempfile
import unittest
from pathlib import Path

import numpy as np

from su2plot import (
    PlotError,
    inspect,
    plot_field,
    plot_series,
    plot_shape,
    read_series,
    select_field,
)
from su2plot.cli import main
from su2plot.vtu import read_su2_vtu


def write_vtu(path, points, cells, types):
    flat = [v for cell in cells for v in cell]
    offsets = np.cumsum([len(cell) for cell in cells])
    xyz = " ".join(str(v) for point in points for v in point)
    path.write_text(f'''<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">
<UnstructuredGrid><Piece NumberOfPoints="{len(points)}" NumberOfCells="{len(cells)}">
<Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">{xyz}</DataArray></Points>
<PointData>
<DataArray Name="Pressure" type="Float64" format="ascii">{" ".join(str(k + 1) for k in range(len(points)))}</DataArray>
<DataArray Name="Velocity" type="Float64" NumberOfComponents="3" format="ascii">{" ".join("1 2 2" for _ in points)}</DataArray>
<DataArray Name="Collision" type="Float64" format="ascii">{" ".join("1" for _ in points)}</DataArray>
</PointData>
<CellData>
<DataArray Name="Region" type="Float64" format="ascii">{" ".join(str(k + 5) for k in range(len(cells)))}</DataArray>
<DataArray Name="Collision" type="Float64" format="ascii">{" ".join("2" for _ in cells)}</DataArray>
</CellData>
<Cells>
<DataArray Name="connectivity" type="Int32" format="ascii">{" ".join(map(str, flat))}</DataArray>
<DataArray Name="offsets" type="Int32" format="ascii">{" ".join(map(str, offsets))}</DataArray>
<DataArray Name="types" type="UInt8" format="ascii">{" ".join(map(str, types))}</DataArray>
</Cells></Piece></UnstructuredGrid></VTKFile>''')


class PlotChecks(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.planar = self.root / "planar.vtu"
        write_vtu(self.planar, [(0, 0, 0), (1, 0, 0), (0, 1, 0)], [[0, 1, 2]], [5])
        self.wing = self.root / "wing.vtu"
        write_vtu(self.wing, [(0, 0, 0), (1, 0, 0), (0, 1, 1)], [[0, 1, 2]], [5])
        self.volume = self.root / "volume.vtu"
        write_vtu(
            self.volume,
            [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)],
            [[0, 1, 2, 3]],
            [10],
        )

    def test_fields_and_inspection(self):
        mesh = read_su2_vtu(self.planar)
        self.assertEqual(inspect(self.planar)["point_fields"]["Velocity"], 3)
        self.assertEqual(select_field(mesh, "Velocity", component="magnitude")[1][0], 3)
        self.assertEqual(select_field(mesh, "Velocity", component="1")[1][0], 2)
        with self.assertRaisesRegex(PlotError, "points and cells"):
            select_field(mesh, "Collision")
        with self.assertRaisesRegex(PlotError, "absent"):
            select_field(mesh, "Unknown")
        with self.assertRaisesRegex(PlotError, "components"):
            select_field(mesh, "Velocity")
        with self.assertRaisesRegex(PlotError, "outside"):
            select_field(mesh, "Velocity", component="4")
        self.assertEqual(select_field(mesh, "Collision", association="cell")[1][0], 2)

    def test_plots_and_paths(self):
        out = self.root / "nested" / "figures"
        for path, field, kw in (
            (self.planar, "Pressure", {}),
            (self.planar, "Region", {"association": "cell"}),
            (self.wing, "Pressure", {}),
            (
                self.volume,
                "Velocity",
                {"component": "magnitude", "slice_axis": "z", "slice_at": 0.25},
            ),
        ):
            saved = plot_field(
                path,
                field=field,
                output_dir=out,
                filename=f"{path.stem}_{field}.png",
                overlay=self.planar,
                limits=(0, 8),
                **kw,
            )
            self.assertTrue(saved.is_file())
            self.assertGreater(saved.stat().st_size, 500)
        self.assertTrue(plot_shape([self.planar, self.wing], output_dir=out).is_file())
        with self.assertRaisesRegex(PlotError, "requires slice"):
            plot_field(self.volume, field="Pressure", output_dir=out)
        with self.assertRaisesRegex(PlotError, "misses"):
            plot_field(
                self.volume,
                field="Pressure",
                slice_axis="z",
                slice_at=3,
                output_dir=out,
            )

    def test_numeric_series_and_cli(self):
        table = self.root / "series.csv"
        table.write_text("Iteration,CL,CD\n1,0.2,0.03\n2,0.3,0.02\n")
        x, series = read_series(table, "Iteration", ["CL", "CD"])
        np.testing.assert_allclose(x, [1, 2])
        np.testing.assert_allclose(series["CD"], [0.03, 0.02])
        self.assertTrue(
            plot_series(
                table,
                x="Iteration",
                columns=["CL", "CD"],
                output_dir=self.root / "figures",
            ).is_file()
        )
        main(["inspect", str(self.planar)])
        main(
            [
                "field",
                str(self.planar),
                "--field",
                "Pressure",
                "--output-dir",
                str(self.root / "cli"),
            ]
        )
        self.assertTrue((self.root / "cli" / "Pressure.png").is_file())
        with self.assertRaises(SystemExit) as error:
            main(["inspect", str(table)])
        self.assertEqual(error.exception.code, 2)


if __name__ == "__main__":
    unittest.main()
