#!/usr/bin/env python3
"""Read the curves and markers of Shrinjay Sharma's liquid-phase figures from their vector PDFs.

The figures of Part I (`figures/cycles/Slaney_HSDM_Breakthrough.pdf`, `Cremasco_NaCl_Tracer_Comparison.pdf`,
`Bourneuf_MDEA_Adsorption_Wash.pdf`) were drawn with his code, whose output did not come with his inputs, and the
measurements of Slaney (1995) are in none of his files. The PDFs are vector graphics, so their paths give both back
in data coordinates: every vertex, and the centre of every marker, is mapped with the two outermost tick labels of
its axes. Matplotlib simplifies a line before it writes it, so a curve has 40 to 150 vertices.

    python read_paper_figures.py /path/to/ruptura-2.0-paper/figures/cycles

writes the CSV files next to this script. Needs PyMuPDF (environment ruptura_new).
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import pymupdf

HERE = Path(__file__).resolve().parent

# Stroke colours (RGB, two decimals) in the three figures.
SLANEY_LINE = (0.09, 0.4, 0.47)
SLANEY_MARKER = (0.15, 0.23, 0.27)
CREMASCO_BASELINE = (0.13, 0.38, 0.5)
CREMASCO_REFINED = (0.7, 0.31, 0.11)
BOURNEUF_LINE = (0.13, 0.36, 0.49)


def paths(page: pymupdf.Page, colour: tuple, vertices: range) -> list[list[tuple[float, float]]]:
    """The paths of a page with this stroke colour and a number of segments in `vertices`, in drawing order."""
    found = []
    for drawing in page.get_drawings():
        stroke = tuple(round(value, 2) for value in (drawing.get("color") or ()))
        if stroke != colour or len(drawing["items"]) not in vertices:
            continue
        points = [(drawing["items"][0][1].x, drawing["items"][0][1].y)]
        points += [(item[-1].x, item[-1].y) for item in drawing["items"]]
        found.append(points)
    return found


def to_data(points, x_axis, y_axis):
    """Page coordinates to data coordinates; an axis is (page position, value, page position, value) of two ticks."""
    x0, vx0, x1, vx1 = x_axis
    y0, vy0, y1, vy1 = y_axis
    return [(vx0 + (x - x0) * (vx1 - vx0) / (x1 - x0), vy0 + (y - y0) * (vy1 - vy0) / (y1 - y0)) for x, y in points]


def write(name: str, header: list[str], rows) -> None:
    with (HERE / name).open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows([value if isinstance(value, str) else f"{value:.6g}" for value in row] for row in rows)
    print(f"wrote {name}: {len(rows)} rows")


def main() -> None:
    figures = Path(sys.argv[1])
    lines, markers = range(20, 1000), range(8, 9)  # a circle marker is a path of eight Bezier segments

    # Slaney: two panels, throughput T = 0 and 1.5 at x = 58.3 and 266.8 (a) and at 302.4 and 511.0 (b);
    # C/C0 = 0 and 1 at y = 185.2 and 60.9. Panel (a) is 5.07 mL/min, panel (b) 6.15 mL/min.
    page = pymupdf.open(figures / "Slaney_HSDM_Breakthrough.pdf")[0]
    panels = {"5.07": (58.3, 0.0, 266.8, 1.5), "6.15": (302.4, 0.0, 511.0, 1.5)}
    concentration = (185.2, 0.0, 60.9, 1.0)
    rows = []
    for marker in paths(page, SLANEY_MARKER, markers):
        centre = (sum(x for x, _ in marker[:-1]) / 8.0, sum(y for _, y in marker[:-1]) / 8.0)
        if centre[1] < 40.0:
            continue  # the legend entry
        flow = "5.07" if centre[0] < 285.0 else "6.15"
        rows += [(flow, *to_data([centre], panels[flow], concentration)[0])]
    write("slaney_1995_markers_from_sharma_figure.csv", ["flow_mL_per_min", "throughput", "C_over_C0"], sorted(rows))
    rows = []
    for flow, line in zip(panels, paths(page, SLANEY_LINE, lines)):
        rows += [(flow, throughput, value) for throughput, value in to_data(line, panels[flow], concentration)]
    write("sharma_slaney_hsdm.csv", ["flow_mL_per_min", "throughput", "C_over_C0"], rows)

    # Cremasco: time 0 and 30 min at x = 45.7 and 256.5 (a, 1.0 mL/min), 0 and 15 min at x = 289.2 and 500.0
    # (b, 2.5 mL/min); C/C_max = 0 and 1 at y = 181.4 and 60.3.
    page = pymupdf.open(figures / "Cremasco_NaCl_Tracer_Comparison.pdf")[0]
    panels = {"1.0": (45.7, 0.0, 256.5, 30.0), "2.5": (289.2, 0.0, 500.0, 15.0)}
    rows = []
    for grid, colour in (("baseline", CREMASCO_BASELINE), ("refined", CREMASCO_REFINED)):
        for flow, line in zip(panels, paths(page, colour, lines)):
            rows += [(flow, grid, time, value) for time, value in to_data(line, panels[flow], (181.4, 0.0, 60.3, 1.0))]
    write("sharma_cremasco_tracer.csv", ["flow_mL_per_min", "grid", "time_min", "C_over_Cmax"], rows)

    # Bourneuf, panel (a): elapsed time 0 and 4000 min at x = 53.4 and 506.0; C/C0 = 0 and 1 at y = 147.9 and 60.2.
    page = pymupdf.open(figures / "Bourneuf_MDEA_Adsorption_Wash.pdf")[0]
    line = paths(page, BOURNEUF_LINE, lines)[0]
    write("sharma_bourneuf_outlet.csv", ["time_min", "C_over_C0"],
          to_data(line, (53.4, 0.0, 506.0, 4000.0), (147.9, 0.0, 60.2, 1.0)))


if __name__ == "__main__":
    main()
