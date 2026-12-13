"""Standalone CFD visualization and numeric series plotting."""

from .core import (
    PlotError,
    inspect,
    plot_field,
    plot_series,
    plot_shape,
    read_series,
    read_vtu,
    select_field,
)

__all__ = [
    "PlotError",
    "inspect",
    "plot_field",
    "plot_series",
    "plot_shape",
    "read_series",
    "read_vtu",
    "select_field",
]
