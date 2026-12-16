# II-3.2 Vacuum-swing adsorption on zeolite 13X: Haghpanah et al. (2013) and Krishnamurthy et al. (2014)

Validates the cycle driver, the free gas pressure with ports (`MomentumBalance`), the cyclic-steady-state stop, and two
coupled columns (TODO V-CYC-3) on the two studies of Section `sec:results_vsa` of Part II. Both separate 15 mol% CO₂
from N₂ on zeolite 13X in four phases: feed pressurization, adsorption, co-current blowdown, and counter-current
evacuation, in which the CO₂ product leaves at the feed end.

- Haghpanah et al., Ind. Eng. Chem. Res. 52 (2013) 4249, doi:10.1021/ie302658y: a numerical benchmark. The adiabatic
  breakthrough of its Fig. 4(a), and the base case of its Tables 2 to 4 and Section 6.1 (88.74% purity, 35.83%
  recovery, 1000-cell WENO).
- Krishnamurthy et al., AIChE J. 60 (2014) 1830, doi:10.1002/aic.14435: a pilot plant with two columns of 41 kg. The
  breakthrough of its Fig. 4, and runs 1 (one column), 6, and 7 (two columns; the second bed is pressurized with
  light product) of its Table 2.

The cases are those of Shrinjay Sharma's `examples/validation/gas` (his source of 27 November 2026,
`RUPTURA_2_0_Source_27Nov2026_v1.zip`), rewritten by `generate.py` for the input of this code. His source is a second
engine (`src/process`) that is not part of this repository, so the figures of Part II were drawn with it and not with
this code. This directory reruns them here. All numbers and unit conversions are in `conversions.md`.

## What differs from his model

Five parts of his model are not options of this code. Each run takes the closest setting.

| His input | Here | Effect |
|---|---|---|
| Bed filled with N₂ and in equilibrium with it (`InitialConditions`) | A helium carrier with zero mole fraction in every feed; the column starts filled with it. Breakthroughs get a first phase that feeds N₂ (or the feed) until the bed is at equilibrium and back at 298.15 K | None at cyclic steady state, where no helium is left; the first cycles differ |
| One temperature for gas and solid (`GasSolidThermalEquilibrium`) | `heatTransferGasSolid` 1000 W m⁻² K⁻¹ | Gas and solid differ by at most 0.08 K in the cycle and 0.26 K in the pilot breakthrough |
| Pore-diffusion driving force, k = 15 ε_p D_p/r_p² · c/(ρ_s q*) at the local state (`LDFModel` `pore_diffusion`) | A constant `MassTransferCoefficient`: that expression at the feed state (CO₂ 0.044 s⁻¹, N₂ 43 s⁻¹ in the base case) | The largest: see the rate study below |
| Darcy's law (`MomentumModel` `darcy`) | The Ergun law of the packed bed | 3.3 kPa instead of 1.9 kPa over the bed in the adsorption of the base case, against 100 kPa |
| Heat capacity of the adsorbed phase (`AdsorbedHeatCapacity` 30.7 J mol⁻¹ K⁻¹) | Not in the energy balance | At the feed loading it is 10% of the 1070 J kg⁻¹ K⁻¹ of the solid |

Two more are conversions and not approximations of the model: the isotherm in concentrations becomes one in partial
pressures (exact at 298.15 K, the affinity 1.7% high at 360 K), and his tabulated pressure ramps of the pilot runs are
exponential ramps towards a slightly lower pressure (exact). His native BDF integrator is ROS34PW2 here; both codes
use finite volumes. Cyclic steady state is one `Tolerance` on the state, the amounts in the column, and the streams
(10⁻⁴ for five cycles in the base case, as his strictest criterion; 10⁻³ for three cycles in the pilot runs).

## Runs

`generate.py` writes 14 runs to `simulations/`, `run.py` runs them with 8 workers (`python run.py --binary PATH`); the
run with `ReadColumnFile` starts from the final state of another one and runs in a second round.

| Run | Cells | Scheme | What |
|---|---|---|---|
| `haghpanah_2013/adiabatic_breakthrough_{Upwind,TVD,WENO5}_N120` | 120 | three | 6000 s of N₂, then 8000 s of feed at 1 m s⁻¹; no heat leaves the bed |
| `haghpanah_2013/vsa_base_case_WENO5_N120`, `_N30` | 120, 30 | WENO5 | 15, 15, 30, and 40 s between 10⁵, 2×10⁴, and 10⁴ Pa, to cyclic steady state |
| `haghpanah_2013/vsa_base_case_WENO5_N30_CO2_rate_x0.33`, `_x3` | 30 | WENO5 | the CO₂ coefficient at a third and at three times its value |
| `haghpanah_2013/vsa_base_case_WENO5_N120_steady_cycle_profiles` | 120 | WENO5 | one more cycle from the steady state, with profiles every 0.5 s |
| `krishnamurthy_2014/breakthrough_adsorption_WENO3_N30`, `_N60` | 30, 60 | WENO3 | 8000 s of N₂, then 7000 s of feed at 0.609 m s⁻¹ and 10⁵ Pa |
| `krishnamurthy_2014/breakthrough_desorption_WENO3_N30` | 30 | WENO3 | 12000 s of feed, then 20000 s of N₂ |
| `krishnamurthy_2014/vsa_run01_one_column_WENO3_N30` | 30 | WENO3 | 20, 60, 150, and 310 s between 1.5×10⁵, 7000, and 2500 Pa |
| `krishnamurthy_2014/vsa_run06_two_columns_WENO3_N30`, `run07` | 30 | WENO3 | two columns, 520 s apart; 40 s of light-product pressurization |

The runs of 2026-12-04 used a copy of `build/ruptura` of 2026-12-03, frozen in a scratch directory: 3703 s of run time
summed over the 14 runs, 16 min of wall time. The longest are the base case on 120 cells (913 s, 443 cycles, 1.3
million steps) and the two-column runs (845 and 772 s). His inputs give WENO3 for the pilot runs, while the text of
Part II says TVD; the runs follow the inputs.

## Results

`analysis.ipynb` redraws his three figures, one panel per cell, and writes the panels to `figures/`. In every panel
this code is a solid line, the published reference a dashed line with open markers, and his code a dotted line.

| His figure in Part II | Panels here |
|---|---|
| `vsa_2013_breakthrough.pdf` (since 2026-12-15 `vsa_breakthroughs.pdf` (a), (b), without the velocity) | `haghpanah_breakthrough_mole_fraction.pdf`, `_temperature.pdf`, `_velocity.pdf` |
| `vsa_cycle_validation.pdf` (a) | `haghpanah_cycle_pressure.pdf` |
| `vsa_cycle_validation.pdf` (b) | `cycle_purity.pdf`, `cycle_recovery.pdf` (also runs 6 and 7) |
| `vsa_2014_breakthrough.pdf` (since 2026-12-15 `vsa_breakthroughs.pdf` (c), (d)) | `krishnamurthy_breakthrough.pdf`, `_first_1300s.pdf` |
| not in the paper | `cyclic_steady_state_convergence.pdf`, `krishnamurthy_desorption.pdf` |

**Adiabatic breakthrough of Haghpanah et al.**

| | First front, y = 0.075 | Intermediate y(CO₂) | Second rise, midpoint | T/T₀ of the plateau |
|---|---|---|---|---|
| Haghpanah et al., digitized by him | 529 s | 0.1272 | 3573 s | 1.204 |
| His code, WENO5, 121 nodes | 531 s | 0.1275 | 3808 s | 1.207 |
| This code, WENO5, 120 cells | 528 s | 0.1266 | 3690 s | 1.210 |

The three schemes of this code agree within 2 s and 0.0001: on 120 cells the constant CO₂ coefficient spreads the
fronts more than the upwind scheme does, whereas his upwind curve is visibly wider than his WENO5 curve.

**Purity and recovery at cyclic steady state** (%, with the cycle at which the run stopped)

| Case | Measured | Published simulation | His code | This code |
|---|---|---|---|---|
| Haghpanah base case | – | 88.74 / 35.83 | 79.17 / 36.45 (513) | 79.45 / 37.39 (443) |
| Pilot run 1 | 94.7 ± 1.05 / 85.4 ± 4.52 | 97.6 / 86.2 | 98.46 / 85.32 (146) | 98.40 / 85.37 (124) |
| Pilot run 6 | 92.9 ± 1.01 / 93.3 ± 7.07 | 95.9 / 94.0 | 97.29 / 93.91 (249) | 97.05 / 95.47 (201) |
| Pilot run 7 | 94.8 ± 1.04 / 89.7 ± 7.13 | 97.0 / 93.3 | – | 98.32 / 94.50 (181) |

- This code reproduces his results, not the published base case: the purity of the base case stays 9.3 points below
  the 88.74% of Haghpanah et al., as his does. The product of the last cycle holds 0.0968 mol of N₂ per mole of CO₂
  fed (his: 0.0959; from the published values: 0.0455).
- 30 and 120 cells give the same base case within 0.01 points.
- The CO₂ coefficient decides the recovery: a third of it gives 75.66% / 29.54%, three times 81.06% / 42.59%. The
  1 point by which the recovery of the base case and the 1.6 points by which that of run 6 exceed his are within
  what the constant coefficient can move.
- All recoveries of the pilot runs lie within the uncertainties of the measurements; the purities are 3.5 to 4.2
  points above them, as in his runs and, by 2 to 3 points, in the simulations of the original authors.
- Productivity of the last cycle: 47.88 (run 1) and 23.74 (run 6) kg of CO₂ per tonne of adsorbent and hour; his
  code gave 47.60 and 23.35.

**Pilot breakthrough**

| | y = 0.075 | RMS difference from the 18 markers | Maximum outlet temperature |
|---|---|---|---|
| Krishnamurthy et al., markers | 834 s | – | about 383 K (read from their plot) |
| His code | 606 s | 0.0222 | about 359 K |
| This code, 30 cells | 600 s | 0.0219 | 359.7 K |
| This code, 60 cells | 598 s | 0.0218 | 359.7 K |

The front arrives 230 s early in both codes, and the intermediate plateau is higher than measured (0.127 against 0.12).

`paper_figures.ipynb` draws the figures of the paper, `vsa_cycle_validation.pdf` and `vsa_breakthroughs.pdf`, in `ruptura-2.0-paper/figures/cycles/` (since 2026-12-04, in place of those of his code): RUPTURA against the reference only, one 8×6 in panel per cell in `figures/paper/`, composed into the file that the paper includes. The three panels of the Haghpanah breakthrough share one row since 2026-12-07 and are drawn 5.2×5.4 in; only the velocity panel has the legend. Since 2026-12-15 `vsa_cycle_validation.pdf` (Fig. 2) has two panels, (a) the pressure of the Haghpanah cycle and (b) purity against recovery for the Haghpanah benchmark and pilot Runs 1 and 6, and `vsa_breakthroughs.pdf` (Fig. 3) has four 8×6 in panels in a 2×2 grid: outlet y(CO₂)/y_F and outlet temperature of the Haghpanah breakthrough in (a), (b), and of the pilot breakthrough of Krishnamurthy et al. in (c), (d). The velocity panel, the first 1300 s, and `vsa_2013_breakthrough.pdf` and `vsa_2014_breakthrough.pdf` are no longer drawn. Panel (d) shows only a dotted line at the plateau of about 383 K read from Figure 4 of Krishnamurthy et al., because their thermocouple traces are not digitized.

## Reference data

`reference/` holds what the notebook compares with:

- `krishnamurthy_2014_fig4_markers.csv` and `_marker_provenance.json`: his readings of 18 open circles of Fig. 4 of
  Krishnamurthy et al. (resolution 50 s and 0.002), copied from his `krishnamurthy_2014/reference/`.
- `cyclic_steady_state_performance.csv`: Table 2 of Krishnamurthy et al., Section 6.1 of Haghpanah et al., and the
  results of his code as his README and Part II give them.
- `haghpanah_2013_fig4a_digitized_by_sharma.csv`, `sharma_*.csv`: his digitization of Fig. 4(a) of Haghpanah et al.
  and the curves of his code, read back from the vector paths of his three figures by `read_paper_figures.py`
  (neither came with his inputs). A curve has 30 to 80 vertices, so front times read from it are good to a few
  seconds.

## Open points

- The published purity of the base case (88.74%) is reproduced by neither code. His notes name the inlet density and
  the correspondence of the energy balances as unresolved; the constant coefficient here adds to that list.
- A driving-force coefficient that follows the local state, a common gas and solid temperature, Darcy's law, the
  heat capacity of the adsorbed phase, and an initial state other than the carrier are not in this code (TODO
  F-CYC-6). With the first of them the rate study above would not be needed.
- The text and the table of `sec:results_vsa` still give the numbers of his code; the `\todo` notes of Part II list
  the numbers of these runs.
- The specific energy of the optimized designs of Haghpanah et al. (Table `tab:vsa_energy_targets`) is not run.
