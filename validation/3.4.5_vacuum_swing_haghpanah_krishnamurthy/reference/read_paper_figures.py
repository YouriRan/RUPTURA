#!/usr/bin/env python3
"""Read the curves of Shrinjay Sharma's vacuum-swing figures from their vector PDFs.

The figures of Part II (`figures/cycles/vsa_2013_breakthrough.pdf`, `vsa_cycle_validation.pdf`,
`vsa_2014_breakthrough.pdf`) were drawn with his cycle code; neither its output nor his digitization of Fig. 4(a) of
Haghpanah et al. (2013) came with his inputs. The PDFs are vector graphics, so their paths give both back in data
coordinates: every path vertex is mapped with the two outermost tick labels of its axes. Matplotlib simplifies a path
before it writes it, so a curve has 30 to 80 vertices, enough to draw it and to read a front time to a few seconds.

    python read_paper_figures.py /path/to/ruptura-2.0-paper/figures/cycles

writes the CSV files next to this script. Needs PyMuPDF (environment ruptura_new).
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import pymupdf

HERE = Path(__file__).resolve().parent

# Stroke colours (RGB, two decimals) of the curves in the three figures.
UPWIND = (0.81, 0.45, 0.13)
TVD = (0.09, 0.48, 0.68)
WENO5 = (0.57, 0.29, 0.6)
BLACK = (0.0, 0.0, 0.0)
CYCLE_BLUE = (0.08, 0.34, 0.47)
PILOT_BLUE = (0.06, 0.35, 0.52)


def curves(page: pymupdf.Page, colour: tuple, minimum_vertices: int = 20) -> list[list[tuple[float, float]]]:
    """The polylines of a page with this stroke colour, in page coordinates, in drawing order."""
    found = []
    for drawing in page.get_drawings():
        stroke = tuple(round(value, 2) for value in (drawing.get("color") or ()))
        if stroke != colour or len(drawing["items"]) < minimum_vertices:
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

    # Adiabatic breakthrough of Haghpanah et al. (2013): three stacked panels on one time axis. Tick label centres:
    # t = 0 and 8000 s at x = 56.5 and 708.5; y_CO2 = 0 and 0.15 at y = 161.5 and 9.35; T/T0 = 1.00 and 1.20 at
    # y = 337.25 and 191.65; v = 0 and 1.2 m/s at y = 515.2 and 365.2.
    page = pymupdf.open(figures / "vsa_2013_breakthrough.pdf")[0]
    time_axis = (56.5, 0.0, 708.5, 8000.0)
    panels = {"y_CO2": (161.5, 0.0, 9.35, 0.15), "T_over_T0": (337.25, 1.0, 191.65, 1.2),
              "v_m_per_s": (515.2, 0.0, 365.2, 1.2)}
    for label, colour in {"haghpanah_2013_fig4a_digitized_by_sharma": BLACK,
                          "sharma_haghpanah_breakthrough_Upwind": UPWIND, "sharma_haghpanah_breakthrough_TVD": TVD,
                          "sharma_haghpanah_breakthrough_WENO5": WENO5}.items():
        rows = []
        for (quantity, axis), points in zip(panels.items(), curves(page, colour)):
            rows += [(quantity, time, value) for time, value in to_data(points, time_axis, axis)]
        write(f"{label}.csv", ["quantity", "time_s", "value"], rows)

    # Bed-averaged pressure of cycle 513 of the Haghpanah base case: t = 0 and 100 s at x = 41.2 and 246.4;
    # 0 and 1 bar at y = 186.1 and 74.8.
    page = pymupdf.open(figures / "vsa_cycle_validation.pdf")[0]
    points = curves(page, CYCLE_BLUE)[0]
    write("sharma_haghpanah_cycle_513_pressure.csv", ["time_in_cycle_s", "bed_averaged_pressure_bar"],
          to_data(points, (41.2, 0.0, 246.4, 100.0), (186.1, 0.0, 74.8, 1.0)))

    # Pilot breakthrough of Krishnamurthy et al. (2014), left panel: t = 0 and 6000 s at x = 53.3 and 223.6;
    # y_CO2 = 0 and 0.15 at y = 148.7 and 39.4.
    page = pymupdf.open(figures / "vsa_2014_breakthrough.pdf")[0]
    points = curves(page, PILOT_BLUE)[0]
    write("sharma_krishnamurthy_breakthrough.csv", ["time_s", "y_CO2"],
          to_data(points, (53.3, 0.0, 223.6, 6000.0), (148.7, 0.0, 39.4, 0.15)))


if __name__ == "__main__":
    main()
