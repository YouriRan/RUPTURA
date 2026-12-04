# 3.3.9 Liquid phase: Slaney (1995), Cremasco et al. (2001), and Bourneuf et al. (2016)

Validates the liquid phase of RUPTURA 2.0 on the three cases of Sections `sec:results_slaney_hsdm`,
`sec:results_cremasco_nacl`, and `sec:results_bourneuf_mdea` of Part I: a breakthrough with homogeneous surface
diffusion in the particle (`ParticleTransport` `HSDM`), a pulse of a tracer that does not adsorb, and feed and wash
cycles with a Freundlich isotherm.

- Slaney, "Adsorption of pentachlorophenol onto activated carbon in a fixed bed", MSc thesis, Massey University
  (1995): breakthrough of 200 mg L⁻¹ pentachlorophenol (PCP) through 63 mm of carbon at 5.07, 6.15, and
  2.80 mL min⁻¹.
- Cremasco et al., Braz. J. Chem. Eng. 18 (2001) 181, doi:10.1590/S0104-66322001000200006: a 0.5 mL pulse of
  3 g L⁻¹ NaCl through Reillex-HP resin at 1.0 and 2.5 mL min⁻¹ (their Fig. 6).
- Bourneuf et al., Int. J. Environ. Sci. Technol. 13 (2016) 1, doi:10.1007/s13762-015-0834-x: three cycles of
  2 g L⁻¹ methyldiethanolamine (MDEA) and water on 10 g of GAC 1240 (their Fig. 3a and Table 3).

The Cremasco and Bourneuf cases are those of Shrinjay Sharma's `examples/validation/liquid` (his source of 27 November
2026), rewritten by `generate.py` for the input of this code. He did not send an input for the Slaney case; it is
rebuilt from the conditions of Table `tab:slaney_hsdm` of Part I, and its measured points are read from his figure.
His source is a second engine that is not part of this repository, so the three figures of Part I were drawn with it.
This directory reruns them here. All numbers and unit conversions are in `conversions.md`.

## What the cases needed

Two additions to the code, both of 2026-12-04:

- The phase key `LiquidPhaseConcentrations` (TODO F-CYC-7, after `GasPhaseMolFractions`), for the pulse and the feed
  and wash cycles, which change the liquid feed between phases:
  `{"Name": "Elution", "Duration": 3570.0, "LiquidPhaseConcentrations": {"NaCl": 0.0}}`. His inputs name `Sources`
  and give each port one of them; here a phase without the key takes the feed of `Components`.
- A liquid film in front of the particle (TODO F-PHY-16):
  `"ParticleTransport": {"Model": "HSDM", "RadialCells": 24, "FilmMassTransferCoefficient": {"PCP": 1.699e-5}}`,
  with surface diffusion (Slaney, Cremasco) or the linear driving force (Bourneuf) behind it, as in his model
  (`FilmResistance`, `FilmCoefficient`). Without it the Slaney outlet stays at zero until the front arrives (the
  10% time is 0.75 to 1.7 h later), and the integrators crawl on its Freundlich isotherm (TODO B-ITG-26).

## What differs from his model

| His input | Here | Effect |
|---|---|---|
| A volume flow at the inlet port and 101325 Pa at the outlet | `InletPressureInletVelocity` with the interstitial velocity Q/(ε A) and 101325 Pa at the inlet | None: the liquid has a constant density |
| The Slaney input | Rebuilt from Table `tab:slaney_hsdm` of Part I | His input is not known, and the times below differ from his by 0.1 to 0.7 h |

The Biot numbers of the film, k_f R c₀/(D_s ρ_p q₀), are 27, 25, and 18 for the Slaney runs, and k_f R/(ε_p D_p) is
30 and 41 for the Cremasco runs.

## Runs

`generate.py` writes 10 runs to `simulations/`, `run.py` runs them with 8 workers (`python run.py --binary PATH`).
All are isothermal, with CVODE (relative tolerance 10⁻⁶, 10⁻⁸ mol m⁻³, 10⁻⁹ mol kg⁻¹), TVD convection, and the
Danckwerts inlet, as his runs, and write the outlet only.

| Run | Cells, radial cells | What |
|---|---|---|
| `slaney_1995/pcp_breakthrough_{5.07,6.15,2.80}mL_min_N72_shells24` | 72, 24 | Freundlich q = 95 C^0.18, D_s = 2.26×10⁻¹³ m² s⁻¹, film; 15, 13, and 30 h |
| `slaney_1995/pcp_breakthrough_5.07mL_min_N108_shells36` | 108, 36 | refinement |
| `cremasco_2001/nacl_pulse_{1.0,2.5}mL_min_N48_shells10` | 48, 10 | injection of 30 or 12 s, then water; pore water as a Henry loading, film |
| `cremasco_2001/nacl_pulse_{1.0,2.5}mL_min_N96_shells20` | 96, 20 | refinement |
| `bourneuf_2016/mdea_three_cycles_freundlich_table1` | 36 | q = 2.2 C^0.44 (62.4 mg g⁻¹ at the feed), k = 6.4×10⁻⁴ s⁻¹, film; 300 min of feed, 1020 min of water, three times |
| `bourneuf_2016/mdea_three_cycles_capacity_48.3mg_g` | 36 | the same exponent through the 48.3 mg g⁻¹ that the article quotes |

The runs of 2026-12-04 used a binary built that day from the working tree, with the two additions, and frozen in a
scratch directory: 657 s of run time summed over the ten runs, 3.5 min of wall time on a machine that was compiling
at the same time. The Slaney runs take the most, 128 to 200 s there (39 700 to 59 500 steps; the 5.07 mL min⁻¹ run
takes 25 s on an idle machine); the Cremasco runs take 0.6 to 6 s and the Bourneuf runs 15 s.

## Results

`analysis.ipynb` redraws his three figures, one panel per cell, and writes the panels to `figures/`. In every panel
this code is a solid line, the measurement a dashed line with open markers, and his code a dotted line.

| His figure in Part I | Panels here |
|---|---|
| `Slaney_HSDM_Breakthrough.pdf` | `slaney_breakthrough_5.07mL_min.pdf`, `slaney_breakthrough_6.15mL_min.pdf` |
| `Cremasco_NaCl_Tracer_Comparison.pdf` | `cremasco_pulse_1.0mL_min.pdf`, `cremasco_pulse_2.5mL_min.pdf` |
| `Bourneuf_MDEA_Adsorption_Wash.pdf` | `bourneuf_outlet.pdf`, `bourneuf_uptake.pdf`, `bourneuf_release.pdf` |

**Slaney** (times at which the outlet reaches 10% and 50% of the feed, in h)

| Flow / mL min⁻¹ | t₁₀ measured | t₁₀ his code | t₁₀ here | t₅₀ measured | t₅₀ his code | t₅₀ here | RMSE his code | RMSE here |
|---|---|---|---|---|---|---|---|---|
| 5.07 | 1.87 | 1.70 | 1.86 | 4.80 | 4.43 | 4.73 | 0.024 | 0.016 |
| 6.15 | 1.28 | 1.08 | 1.19 | 3.61 | 3.54 | 3.79 | 0.021 | 0.025 |
| 2.80 | 5.52 | 6.11 | 6.60 | 10.28 | 12.12 | 12.82 | 0.076 | – |

The two higher flows follow the measurements from the first rise of the outlet on; the 10% times are 0.01 and
0.09 h early and the 50% times within 0.2 h. At these two flows the curves lie 0.1 to 0.3 h after his, whose input is not known. At
2.80 mL min⁻¹ both codes are late, as Part I discusses; its measured points are not in his figure.

**Cremasco** (refined grid; mean elution time, peak time, and width at half maximum in min, tracer volume in mL)

| Flow / mL min⁻¹ | | Mean | Peak | Width | Volume |
|---|---|---|---|---|---|
| 1.0 | measured (markers) | 16.42 | 16.32 | 6.06 | 16.17 |
| | his code | 16.07 | 15.38 | 6.49 | 15.82 |
| | here | 16.07 | 15.42 | 6.49 | 15.82 |
| 2.5 | measured (markers) | 6.56 | 6.35 | 2.99 | 16.15 |
| | his code | 6.43 | 6.12 | 2.95 | 15.82 |
| | here | 6.43 | 6.08 | 2.95 | 15.82 |

The volume that the tracer sees, Q (mean time − half the injection time), is 15.81 mL on the baseline grid and
15.82 mL on the refined one, as in his runs; the geometry gives A L (ε_b + (1 − ε_b) ε_p) = 15.827 mL. The peak times
are read from outputs 5 s apart.

**Bourneuf** (MDEA taken up in each feed and released in each wash, in mg)

| Isotherm | Cycle | Uptake measured | his code | here | Release measured | his code | here |
|---|---|---|---|---|---|---|---|
| 48.3 mg g⁻¹ | 1 | 500 ± 51 | 499.5 | 499.5 | 380 ± 39 | 468.8 | 468.9 |
| | 2 | 430 ± 44 | 468.9 | 468.9 | 405 ± 41 | 468.9 | 468.9 |
| | 3 | 373 ± 38 | 468.9 | 468.9 | 406 ± 41 | 468.9 | 468.9 |
| Table 1 | 1 | 500 ± 51 | 639.3 | 639.4 | 380 ± 39 | 591.5 | 591.5 |
| | 2 | 430 ± 44 | 591.6 | 591.6 | 405 ± 41 | 591.6 | 591.6 |
| | 3 | 373 ± 38 | 591.6 | 591.6 | 406 ± 41 | 591.6 | 591.6 |

The outlet reaches 95% of the feed 155, 152, and 152 min into the three feeds, as in his runs (the article: about
180). As there, the reversible isotherm releases more than was measured and does not give the decline of the uptake
over the cycles.

## Reference data

`reference/` holds what the notebook compares with:

- `cremasco_2001_fig6_markers.csv`, `bourneuf_2016_fig3a_markers.csv`, `bourneuf_2016_table3_masses.csv`: his
  readings of the figures and the table of the two articles, copied from his `liquid/reference/`.
- `slaney_1995_markers_from_sharma_figure.csv`: the 52 measured points of his Slaney figure, on its throughput axis.
- `sharma_slaney_hsdm.csv`, `sharma_cremasco_tracer.csv`, `sharma_bourneuf_outlet.csv`: the curves of his code. These
  and the Slaney points are read back from the vector paths of his three figures by `read_paper_figures.py`.
- `tabulated_results.csv`: the numbers of the tables of Part I and of his README that the notebook lists next to its
  own.

## Open points

- The unit of the throughput axis of the Slaney figure is 9.40 h and 8.16 h in the caption of Part I; these inputs
  give 9.44 h and 8.18 h. The runs are placed on his axis with his two numbers.
- The Slaney thesis was not read: the conditions are those of Part I, and the measured points those of his figure.
  His input would tell why his curves lie earlier.
- The text, the tables, and the figures of the three sections of Part I still give the numbers of his code, and
  their notes on the missing film and inputs are out of date.
