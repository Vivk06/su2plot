# Provenance

Scope: source and dependency provenance for the independent package.
Status: initial Stage 3 candidate. Source of truth: this file and `pyproject.toml`.

`src/su2plot/vtu.py` is adapted from `mdao-su2-dev/src/mdao_su2/vtk_xml_io.py` at parent revision `cd5758dd4834a3b1ce7ebb2cefddeeed86673240`. The copy keeps the VTU reader and triangle helper and removes writer, mesh extraction and CSV conversion functions. The parent repository had no root license file. The owner confirmed on 2026-12-12 that they own the reader and authorize its redistribution under the included MIT license. New plotting and CLI code uses the same license.

NumPy and Matplotlib are runtime dependencies. There is no SU2 or parent import and no su2live import. The package does not contain SU2 source or data files.
