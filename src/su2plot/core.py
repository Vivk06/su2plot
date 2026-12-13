"""General VTU and table figures, independent of case or optimizer data."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection

from .vtu import read_su2_vtu


class PlotError(ValueError):
    """An input cannot be represented by the requested figure."""


def read_vtu(path):
    """Read an SU2 VTU as points, cells, and named point/cell arrays."""
    return read_su2_vtu(path)


def inspect(path):
    """Return mesh counts, bounds and field component counts."""
    mesh = read_vtu(path)
    points = np.asarray(mesh["points"])
    return {
        "points": len(points),
        "cells": len(mesh.get("cells", ())),
        "bounds": [[float(a.min()), float(a.max())] for a in points.T],
        "point_fields": {
            k: 1 if v.ndim == 1 else v.shape[1] for k, v in mesh["point_data"].items()
        },
        "cell_fields": {
            k: 1 if v.ndim == 1 else v.shape[1] for k, v in mesh["cell_data"].items()
        },
        "cell_types": sorted(set(map(int, mesh.get("cell_types", ())))),
    }


def select_field(mesh, name, association=None, component=None):
    """Select a named scalar, vector component or vector magnitude."""
    if association not in (None, "point", "cell"):
        raise PlotError("association must be point or cell")
    found = [key for key in ("point", "cell") if name in mesh[f"{key}_data"]]
    if not found:
        available = {key: sorted(mesh[f"{key}_data"]) for key in ("point", "cell")}
        raise PlotError(f"field {name!r} is absent; available: {available}")
    if association is None and len(found) > 1:
        raise PlotError(f"field {name!r} exists on points and cells; set association")
    if association and association not in found:
        raise PlotError(f"field {name!r} is absent on {association}s")
    association = association or found[0]
    values = np.asarray(mesh[f"{association}_data"][name], dtype=float)
    if values.ndim == 2:
        if component is None:
            raise PlotError(
                f"field {name!r} has {values.shape[1]} components; select a component or magnitude"
            )
        if component == "magnitude":
            values = np.linalg.norm(values, axis=1)
        else:
            try:
                index = int(component)
            except (TypeError, ValueError) as exc:
                raise PlotError(
                    "component must be a zero-based integer or magnitude"
                ) from exc
            if not 0 <= index < values.shape[1]:
                raise PlotError(
                    f"component {index} is outside 0..{values.shape[1] - 1}"
                )
            values = values[:, index]
    elif component is not None:
        raise PlotError(f"field {name!r} is scalar; omit component")
    return association, values


def _output(output_dir, filename, default):
    path = Path(output_dir) / (filename or default)
    if path.suffix.lower() not in (".png", ".pdf", ".svg"):
        raise PlotError("output filename must end in .png, .pdf or .svg")
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


def _save(fig, path):
    fig.savefig(path, dpi=160, bbox_inches="tight")
    plt.close(fig)
    return path


def _cell_faces(mesh):
    """Yield original cell index and polygon faces of surface or volume cells."""
    face_map = {
        10: ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)),
        12: (
            (0, 1, 2, 3),
            (4, 5, 6, 7),
            (0, 1, 5, 4),
            (1, 2, 6, 5),
            (2, 3, 7, 6),
            (3, 0, 4, 7),
        ),
    }
    for i, (cell, kind) in enumerate(
        zip(mesh.get("cells", ()), mesh.get("cell_types", ()))
    ):
        cell = list(map(int, cell))
        kind = int(kind)
        if kind in (5, 9, 7):
            yield i, cell
        elif kind in face_map:
            for face in face_map[kind]:
                yield i, [cell[k] for k in face]


def _slice(mesh, axis, position, values, association):
    """Intersect surface and volume cells with a plane."""
    axis_index = {"x": 0, "y": 1, "z": 2}[axis]
    pts = np.asarray(mesh["points"], float)
    sections, samples, filled = [], [], []
    volume_edges = {
        10: ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)),
        12: (
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 0),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 4),
            (0, 4),
            (1, 5),
            (2, 6),
            (3, 7),
        ),
    }
    for cell_index, (cell, kind) in enumerate(
        zip(mesh.get("cells", ()), mesh.get("cell_types", ()))
    ):
        cell = list(map(int, cell))
        kind = int(kind)
        if kind in volume_edges:
            edges = [(cell[a], cell[b]) for a, b in volume_edges[kind]]
            is_volume = True
        elif kind in (5, 7, 9):
            edges = list(zip(cell, cell[1:] + cell[:1]))
            is_volume = False
        else:
            continue
        hits, vals = [], []
        for a, b in edges:
            d0, d1 = pts[a, axis_index] - position, pts[b, axis_index] - position
            if d0 == 0 and d1 == 0:
                for node in (a, b):
                    hits.append(pts[node])
                    vals.append(
                        values[node] if association == "point" else values[cell_index]
                    )
            elif d0 == 0:
                hits.append(pts[a])
                vals.append(values[a] if association == "point" else values[cell_index])
            elif d1 == 0:
                hits.append(pts[b])
                vals.append(values[b] if association == "point" else values[cell_index])
            elif d0 * d1 < 0:
                t = d0 / (d0 - d1)
                hits.append(pts[a] + t * (pts[b] - pts[a]))
                vals.append(
                    (1 - t) * values[a] + t * values[b]
                    if association == "point"
                    else values[cell_index]
                )
        unique = []
        for p, v in zip(hits, vals):
            if not any(np.allclose(p, q, atol=1e-12) for q, _ in unique):
                unique.append((p, v))
        if len(unique) < (3 if is_volume else 2):
            continue
        keep = [k for k in (0, 1, 2) if k != axis_index]
        coords = np.asarray([p[keep] for p, _ in unique])
        if is_volume:
            center = coords.mean(axis=0)
            angle = np.arctan2(coords[:, 1] - center[1], coords[:, 0] - center[0])
            coords = coords[np.argsort(angle)]
        sections.append(coords)
        samples.append(float(np.mean([v for _, v in unique])))
        filled.append(is_volume)
    return sections, np.asarray(samples), filled


def plot_field(
    path,
    *,
    field,
    output_dir=".",
    filename=None,
    association=None,
    component=None,
    slice_axis=None,
    slice_at=None,
    overlay=None,
    limits=None,
    cmap="viridis",
):
    """Plot a named VTU field and return its output path.

    ``slice_axis`` and ``slice_at`` cut a 3D volume or nonplanar surface.
    ``limits`` supplies a shared (minimum, maximum) colour scale.
    """
    mesh = read_vtu(path)
    association, values = select_field(mesh, field, association, component)
    pts = np.asarray(mesh["points"], float)
    types = set(map(int, mesh.get("cell_types", ())))
    if (types & {10, 12}) and slice_axis is None:
        raise PlotError("volume data requires slice_axis and slice_at")
    if (slice_axis is None) != (slice_at is None):
        raise PlotError("slice_axis and slice_at must be supplied together")
    if limits is None:
        limits = (float(np.nanmin(values)), float(np.nanmax(values)))
    if len(limits) != 2 or not np.all(np.isfinite(limits)) or limits[0] > limits[1]:
        raise PlotError("limits must be finite (minimum, maximum)")
    if limits[0] == limits[1]:
        limits = (limits[0] - 0.5, limits[1] + 0.5)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    color_artist = None
    if slice_axis is not None:
        if slice_axis not in ("x", "y", "z"):
            raise PlotError("slice_axis must be x, y or z")
        sections, samples, filled = _slice(
            mesh, slice_axis, float(slice_at), values, association
        )
        if not sections:
            raise PlotError("slice misses the mesh")
        keep = [k for k in (0, 1, 2) if k != {"x": 0, "y": 1, "z": 2}[slice_axis]]
        if all(filled):
            collection = PolyCollection(
                sections,
                array=samples,
                cmap=cmap,
                norm=plt.Normalize(*limits),
                edgecolors="0.3",
                linewidths=0.3,
            )
        else:
            collection = LineCollection(
                sections,
                array=samples,
                cmap=cmap,
                norm=plt.Normalize(*limits),
                linewidths=2,
            )
        ax.add_collection(collection)
        ax.autoscale()
        ax.set_xlabel("xyz"[keep[0]])
        ax.set_ylabel("xyz"[keep[1]])
        color_artist = collection
    elif types and types <= {3}:
        order = np.argsort(pts[:, 0])
        ax.plot(
            pts[order, 0],
            values[order]
            if association == "point"
            else np.interp(
                pts[order, 0], [pts[c, 0].mean() for c in mesh["cells"]], values
            ),
            lw=1.4,
        )
        ax.set_xlabel("x")
        ax.set_ylabel(field)
    else:
        faces = list(_cell_faces(mesh))
        if not faces:
            raise PlotError("VTU has no plottable line or polygon cells")
        planar = pts.shape[1] < 3 or np.ptp(pts[:, 2]) < 1e-12
        if planar:
            tri, origins = [], []
            for i, face in faces:
                for k in range(1, len(face) - 1):
                    tri.append((face[0], face[k], face[k + 1]))
                    origins.append(i)
            triangulation = mtri.Triangulation(pts[:, 0], pts[:, 1], np.asarray(tri))
            if association == "point":
                color_artist = ax.tripcolor(
                    triangulation,
                    values,
                    shading="gouraud",
                    cmap=cmap,
                    vmin=limits[0],
                    vmax=limits[1],
                )
            else:
                color_artist = ax.tripcolor(
                    triangulation,
                    facecolors=values[origins],
                    cmap=cmap,
                    vmin=limits[0],
                    vmax=limits[1],
                )
            ax.set_xlabel("x")
            ax.set_ylabel("y")
        else:
            from mpl_toolkits.mplot3d.art3d import Poly3DCollection

            ax.remove()
            ax = fig.add_subplot(111, projection="3d")
            polygons = [pts[face] for _, face in faces]
            cmap_obj = plt.get_cmap(cmap)
            norm = plt.Normalize(*limits)
            face_values = [
                np.mean(values[face]) if association == "point" else values[i]
                for i, face in faces
            ]
            collection = Poly3DCollection(
                polygons,
                facecolors=cmap_obj(norm(face_values)),
                linewidths=0.1,
                edgecolors="0.3",
            )
            ax.add_collection3d(collection)
            ax.auto_scale_xyz(*pts.T[:3])
            ax.set_xlabel("x")
            ax.set_ylabel("y")
            ax.set_zlabel("z")
            color_artist = plt.cm.ScalarMappable(norm=norm, cmap=cmap_obj)
        ax.set_aspect("equal")
    if overlay:
        other = read_vtu(overlay)
        xyz = np.asarray(other["points"])
        if slice_axis is not None:
            axis_index = {"x": 0, "y": 1, "z": 2}[slice_axis]
            keep = [k for k in (0, 1, 2) if k != axis_index]
            ax.scatter(xyz[:, keep[0]], xyz[:, keep[1]], s=1, c="black", alpha=0.3)
        elif xyz.shape[1] < 3 or np.ptp(xyz[:, 2]) < 1e-12:
            ax.plot(xyz[:, 0], xyz[:, 1], color="black", lw=0.6, alpha=0.6)
        else:
            ax.scatter(xyz[:, 0], xyz[:, 1], xyz[:, 2], s=1, c="black", alpha=0.3)
    if color_artist is not None:
        fig.colorbar(color_artist, ax=ax, label=field, shrink=0.8)
    ax.set_title(field)
    return _save(fig, _output(output_dir, filename, f"{field}.png"))


def plot_shape(paths, *, output_dir=".", filename=None, labels=None):
    """Overlay VTU line or surface geometry from two or more files."""
    if len(paths) < 2:
        raise PlotError("shape needs at least two VTU files")
    if labels is not None and len(labels) != len(paths):
        raise PlotError("labels count must match paths count")
    fig = plt.figure(figsize=(7, 5))
    meshes = [read_vtu(path) for path in paths]
    is_3d = any(np.ptp(np.asarray(m["points"])[:, 2]) > 1e-12 for m in meshes)
    ax = fig.add_subplot(111, projection="3d" if is_3d else None)
    for path, mesh, label in zip(
        paths, meshes, labels or [Path(p).stem for p in paths]
    ):
        pts = np.asarray(mesh["points"], float)
        cells = mesh.get("cells", ())
        edges = set()
        for cell in cells:
            for a, b in zip(cell, list(cell[1:]) + [cell[0]]):
                edges.add(tuple(sorted((int(a), int(b)))))
        if not edges:
            raise PlotError(f"{path}: no cells to draw")
        segments = [[pts[a], pts[b]] for a, b in edges]
        if is_3d:
            from mpl_toolkits.mplot3d.art3d import Line3DCollection

            ax.add_collection3d(Line3DCollection(segments, linewidths=0.5, label=label))
            ax.auto_scale_xyz(*pts.T[:3])
        else:
            ax.add_collection(
                LineCollection([s[:2] for s in segments], linewidths=0.8, label=label)
            )
            ax.autoscale()
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    if is_3d:
        ax.set_zlabel("z")
    ax.legend()
    return _save(fig, _output(output_dir, filename, "shape.png"))


def read_series(path, x, columns):
    """Read finite numeric named columns from CSV, including SU2 history CSV."""
    with open(path, newline="", encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise PlotError(f"{path}: no data rows")
    if x not in rows[0]:
        raise PlotError(f"x column {x!r} is absent; available: {list(rows[0])}")
    for col in columns:
        if col not in rows[0]:
            raise PlotError(f"column {col!r} is absent; available: {list(rows[0])}")
    try:
        xv = np.asarray([float(row[x]) for row in rows])
        series = {col: np.asarray([float(row[col]) for row in rows]) for col in columns}
    except (TypeError, ValueError) as exc:
        raise PlotError(f"{path}: selected columns must be numeric") from exc
    if not np.all(np.isfinite(xv)) or any(
        not np.all(np.isfinite(y)) for y in series.values()
    ):
        raise PlotError(f"{path}: selected columns contain nonfinite values")
    return xv, series


def plot_series(path, *, x, columns, output_dir=".", filename=None, log_y=False):
    """Plot named numeric columns from a table and return its output path."""
    xv, series = read_series(path, x, columns)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for name, y in series.items():
        ax.plot(xv, y, marker="o", markersize=2.5, label=name)
    if log_y:
        if any(np.any(y <= 0) for y in series.values()):
            raise PlotError("log_y requires positive values")
        ax.set_yscale("log")
    ax.set_xlabel(x)
    ax.set_ylabel(", ".join(columns))
    ax.grid(alpha=0.25)
    ax.legend()
    return _save(fig, _output(output_dir, filename, "series.png"))
