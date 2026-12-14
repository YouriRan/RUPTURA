#!/usr/bin/env python3
"""Write the measured breakthrough curves of Fig. 2(c) of Ahn et al. (2012) from readings of the raster figure.

Fig. 2(c): mole fractions at the outlet of the layered bed (activated carbon:zeolite 5A = 7:3) at 6.5 bar and 5 SLPM
of coal gas; the mass spectrometer reads CO and N2 together. The figure is a raster image in the article PDF
(687 x 1343 pixels for the three panels), so the markers were read by eye: the pixel positions below are those of
marker centres in a twofold enlargement of panel (c) (rows 890 to 1343 of the image), with the axes calibrated on
their tick marks. The readings are good to about 5 s and 0.5 % of concentration; the figure shows about four times as
many markers as are read here.

    python digitize_figure2c.py    # writes reference_digitized/figure2c_breakthrough.csv (time in s, mole fraction)
"""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TIME_AXIS = ((0.0, 161.0), (2000.0, 1331.0))  # (s, x of the tick mark)
CONCENTRATION_AXIS = ((0.0, 720.0), (80.0, 107.0))  # (%, y of the tick mark)
READINGS = {
    "CO+N2": [(433, 710), (441, 610), (451, 578), (460, 570), (475, 563), (500, 560), (530, 558), (550, 550),
              (568, 545), (600, 546), (625, 552), (650, 561), (670, 562), (690, 557), (705, 553), (714, 545),
              (722, 530), (730, 512), (738, 503), (745, 498), (752, 501), (762, 548), (768, 627), (775, 634),
              (790, 637), (900, 640), (1100, 640), (1250, 637)],
    "CO2": [(745, 718), (757, 708), (769, 454), (778, 425), (790, 410), (810, 400), (850, 390), (900, 383),
            (945, 381), (957, 367), (1050, 365), (1110, 360), (1170, 353), (1185, 338), (1255, 338)],
    "H2": [(441, 65), (450, 97), (465, 108), (500, 115), (530, 117), (550, 125), (570, 130), (620, 128), (650, 123),
           (680, 124), (705, 132), (716, 142), (722, 152), (730, 168), (740, 180), (752, 186), (762, 225),
           (769, 315), (778, 345), (790, 357), (810, 365), (850, 373), (900, 380), (945, 383), (957, 394),
           (1050, 395), (1110, 400), (1170, 408), (1185, 428), (1255, 428)],
}


def main():
    target = ROOT / "reference_digitized" / "figure2c_breakthrough.csv"
    target.parent.mkdir(exist_ok=True)
    with target.open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(["series", "time", "mole_fraction"])
        for series, readings in READINGS.items():
            for x, y in readings:
                time = TIME_AXIS[0][0] + (x - TIME_AXIS[0][1]) / (TIME_AXIS[1][1] - TIME_AXIS[0][1]) * (
                    TIME_AXIS[1][0] - TIME_AXIS[0][0])
                percent = CONCENTRATION_AXIS[0][0] + (y - CONCENTRATION_AXIS[0][1]) / (
                    CONCENTRATION_AXIS[1][1] - CONCENTRATION_AXIS[0][1]) * (
                    CONCENTRATION_AXIS[1][0] - CONCENTRATION_AXIS[0][0])
                writer.writerow([series, round(time, 0), round(percent / 100.0, 4)])
            print(f"{series}: {len(readings)} readings")


if __name__ == "__main__":
    main()
