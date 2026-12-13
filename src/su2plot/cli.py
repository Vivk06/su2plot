"""Command-line interface for su2plot."""

import argparse
import json

from .core import PlotError, inspect, plot_field, plot_series, plot_shape
from .vtu import VtuFormatError


def build_parser():
    parser = argparse.ArgumentParser(
        prog="su2plot", description="Plot SU2 VTU fields, shapes and numeric tables"
    )
    commands = parser.add_subparsers(dest="command", required=True)
    field = commands.add_parser("field", help="plot a named VTU field")
    field.add_argument("path")
    field.add_argument("--field", required=True)
    field.add_argument("--association", choices=("point", "cell"))
    field.add_argument("--component", help="zero-based component or magnitude")
    field.add_argument("--slice-axis", choices=("x", "y", "z"))
    field.add_argument("--slice-at", type=float)
    field.add_argument("--overlay", help="second VTU geometry")
    field.add_argument("--limits", type=float, nargs=2, metavar=("MIN", "MAX"))
    field.add_argument("--cmap", default="viridis")
    shape = commands.add_parser("shape", help="compare VTU geometries")
    shape.add_argument("paths", nargs="+")
    shape.add_argument("--labels", nargs="+")
    series = commands.add_parser("series", help="plot numeric CSV columns")
    series.add_argument("path")
    series.add_argument("--x", required=True)
    series.add_argument("--columns", nargs="+", required=True)
    series.add_argument("--log-y", action="store_true")
    inspect_cmd = commands.add_parser("inspect", help="list VTU fields and bounds")
    inspect_cmd.add_argument("path")
    for command in (field, shape, series):
        command.add_argument("--output-dir", default=".")
        command.add_argument("--filename")
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        if args.command == "inspect":
            print(json.dumps(inspect(args.path), indent=2))
        else:
            kwargs = {"output_dir": args.output_dir, "filename": args.filename}
            if args.command == "field":
                path = plot_field(
                    args.path,
                    field=args.field,
                    association=args.association,
                    component=args.component,
                    slice_axis=args.slice_axis,
                    slice_at=args.slice_at,
                    overlay=args.overlay,
                    limits=args.limits,
                    cmap=args.cmap,
                    **kwargs,
                )
            elif args.command == "shape":
                path = plot_shape(args.paths, labels=args.labels, **kwargs)
            else:
                path = plot_series(
                    args.path,
                    x=args.x,
                    columns=args.columns,
                    log_y=args.log_y,
                    **kwargs,
                )
            print(path)
    except (PlotError, VtuFormatError, OSError, ValueError) as exc:
        build_parser().exit(2, f"su2plot: {exc}\n")


if __name__ == "__main__":
    main()
