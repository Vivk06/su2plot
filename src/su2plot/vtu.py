"""Read SU2's VTU files without VTK/pyvista/meshio. VTU Float32 data serves visualisation; use call_summary.json for reported values."""

import base64
import re
import xml.etree.ElementTree as ET

import numpy as np

__all__ = [
    "VtuFormatError",
    "read_su2_vtu",
    "triangles",
]

_DT = {
    "Float32": "<f4",
    "Float64": "<f8",
    "Int32": "<i4",
    "Int64": "<i8",
    "UInt8": "<u1",
    "UInt32": "<u4",
    "UInt64": "<u8",
}

_HEADER_BYTES = {
    "UInt64": 8,
    "UInt32": 4,
}


class VtuFormatError(Exception):
    """Raised when a VTU file cannot be parsed."""


def _parse_xml_header(raw):
    """Return (ET root, appended bytes or None, header_type str)."""
    appended = None
    appended_idx = raw.find(b"<AppendedData")
    if appended_idx >= 0:
        for marker in [
            b'<AppendedData encoding="raw">\n_',
            b'<AppendedData encoding="raw">\r\n_',
        ]:
            idx = raw.find(marker)
            if idx >= 0:
                appended = raw[idx + len(marker) :]
                break
        xml_bytes = raw[:appended_idx]
    else:
        xml_bytes = raw

    xml_text = xml_bytes.decode("utf-8", errors="replace").strip()
    if not xml_text.rstrip().endswith("</VTKFile>"):
        xml_text += "\n</VTKFile>"
    xml_text = re.sub(r'(\w+)=\s+"', r'\1="', xml_text)
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError as exc:
        raise VtuFormatError("Invalid VTU XML") from exc

    header_type = root.attrib.get("header_type", "UInt32")
    if header_type not in _HEADER_BYTES:
        raise VtuFormatError(
            f"Unsupported header_type={header_type!r}; expected one of {list(_HEADER_BYTES)}"
        )
    return root, appended, header_type


def _read_array_appended(da, n, appended, hdr_bytes):
    """Read a raw-appended DataArray."""
    if appended is None:
        raise VtuFormatError(
            'DataArray uses appended format but no <AppendedData encoding="raw"> block found in file'
        )
    dtype = _DT.get(da.attrib["type"])
    if dtype is None:
        raise VtuFormatError(
            f"Unsupported data type {da.attrib['type']!r}; supported: {list(_DT)}"
        )
    nc = int(da.attrib.get("NumberOfComponents", "1"))
    off = int(da.attrib["offset"])
    a = np.frombuffer(
        appended, dtype=dtype, count=n * nc, offset=off + hdr_bytes
    ).copy()
    return a.reshape(n, nc) if nc > 1 else a


def _read_array_inline(da, n):
    """Read an ascii or base64 inline DataArray."""
    dtype = _DT.get(da.attrib["type"])
    if dtype is None:
        raise VtuFormatError(
            f"Unsupported data type {da.attrib['type']!r}; supported: {list(_DT)}"
        )
    nc = int(da.attrib.get("NumberOfComponents", "1"))
    fmt = da.attrib.get("format", "ascii")
    text = da.text
    if text is None:
        raise VtuFormatError(
            f"Inline DataArray {da.attrib.get('Name', '?')} has no text"
        )

    if fmt == "ascii":
        a = np.fromstring(text.strip(), dtype=dtype, sep=" ")
    elif fmt == "binary":
        decoded = base64.b64decode(text.strip())
        hdr_type = da.attrib.get("header_type", "UInt32")
        hdr_bytes = _HEADER_BYTES.get(hdr_type, 4)
        a = np.frombuffer(decoded, dtype=dtype, offset=hdr_bytes).copy()
    else:
        raise VtuFormatError(f"Unsupported DataArray format={fmt!r}")

    expected = n * nc
    if a.size < expected:
        raise VtuFormatError(
            f"DataArray {da.attrib.get('Name', '?')} has {a.size} values, expected {expected}"
        )
    a = a[:expected]
    return a.reshape(n, nc) if nc > 1 else a


def _read_array(da, n, appended, hdr_bytes):
    """Dispatch to appended or inline reader."""
    fmt = da.attrib.get("format", "ascii")
    if fmt == "appended":
        return _read_array_appended(da, n, appended, hdr_bytes)
    return _read_array_inline(da, n)


def read_su2_vtu(path):
    """Read a VTU file into {points, point_data, cell_data, cell_types, cells}."""
    with open(path, "rb") as f:
        raw = f.read()

    root, appended, header_type = _parse_xml_header(raw)
    hdr_bytes = _HEADER_BYTES[header_type]

    pieces = root.findall(".//Piece")
    if not pieces:
        raise VtuFormatError("No <Piece> element found")

    all_points = []
    all_point_data = {}
    all_cell_data = {}
    all_cell_types = []
    all_cells = []
    point_offset = 0

    for piece in pieces:
        npts = int(piece.attrib["NumberOfPoints"])
        ncells = int(piece.attrib["NumberOfCells"])

        pts = _read_array(piece.find("Points/DataArray"), npts, appended, hdr_bytes)
        all_points.append(pts)

        for da in piece.findall("PointData/DataArray"):
            name = da.attrib["Name"]
            arr = _read_array(da, npts, appended, hdr_bytes)
            if name in all_point_data:
                all_point_data[name] = np.concatenate([all_point_data[name], arr])
            else:
                all_point_data[name] = arr

        for da in piece.findall("CellData/DataArray"):
            name = da.attrib["Name"]
            arr = _read_array(da, ncells, appended, hdr_bytes)
            if name in all_cell_data:
                all_cell_data[name] = np.concatenate([all_cell_data[name], arr])
            else:
                all_cell_data[name] = arr

        cells_el = piece.find("Cells")
        if cells_el is not None and ncells > 0:
            by_name = {da.attrib["Name"]: da for da in cells_el.findall("DataArray")}
            offsets = _read_array(by_name["offsets"], ncells, appended, hdr_bytes)
            conn = _read_array(
                by_name["connectivity"], int(offsets[-1]), appended, hdr_bytes
            )
            types = _read_array(by_name["types"], ncells, appended, hdr_bytes)
            all_cell_types.append(types)
            starts = np.concatenate([[0], offsets[:-1]])
            for a, b in zip(starts, offsets):
                cell = conn[int(a) : int(b)]
                all_cells.append(cell + point_offset)

        point_offset += npts

    result = {
        "points": np.concatenate(all_points) if len(all_points) > 1 else all_points[0],
        "point_data": all_point_data,
        "cell_data": all_cell_data,
    }
    if all_cell_types:
        result["cell_types"] = (
            np.concatenate(all_cell_types)
            if len(all_cell_types) > 1
            else all_cell_types[0]
        )
        result["cells"] = all_cells
    return result


def triangles(surface):
    """``(ntri, 3)`` vertex indices, fan-triangulating quads for matplotlib."""
    tri = []
    for c in surface["cells"]:
        for t in range(1, len(c) - 1):
            tri.append((c[0], c[t], c[t + 1]))
    return np.asarray(tri, dtype=int)
