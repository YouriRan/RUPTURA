# Convection scheme: first-order upwind against WENO3

Compares the two settings of `ConvectionScheme` on the three breakthrough cases of `../breakthrough`. Paper: Results,
"Integrators & benchmark" (Figure `fig:convection`); method in SI "Method of lines" (Eqs.
`eq:discrete_species_balance`–`eq:weno3_gas_flux`); setup and numbers in SI "Integrator benchmark", paragraph
"Convection scheme" (Table `tab:convection_benchmark`).

```sh
python generate.py --clean                                   # simulations/ and manifest.csv (65 runs)
python run.py --jobs 4 --match cost/                         # timed runs first, with little contention
python run.py --jobs 8 --match stability/ grid/ reference/   # about 40 min; the monolith reference takes ~30 min
python run.py --binary /path/to/frozen/ruptura ...           # use a frozen copy if build/ruptura may be rebuilt
jupyter nbconvert --to notebook --execute --inplace analysis.ipynb
```

The notebook prints the numbers quoted in the paper and writes the panels to
`../../../ruptura-2.0-paper/figures/convection/`.

## Cases and studies

| Study | Settings |
|---|---|
| cost | input grid (BEA and T15 100 points, monolith 50); RK3 at the benchmark step (BEA 1e-2 s, T15 0.125 s since 2026-11-20, monolith 1e-3 s) and CVODE with SPGMR at the default tolerances; three repeats, of which the notebook takes the median (until 2026-12-11 two, averaged) |
| stability | RK3 at BEA 1.25e-2, 1.5e-2, 1.75e-2 s (Courant 1.23, 1.48, 1.72); T15 3e-2, 5e-2 s; monolith 1.5e-3, 2e-3 s |
| grid | CVODE, rtol 1e-6, 25, 50, 100, 200 grid points |
| reference | CVODE, WENO3, rtol 1e-6, 400 grid points |

Cases as in `../breakthrough`: seven C7 isomers at 1% in helium on BEA (no axial dispersion, convection-limited), Marx
et al. (2014) T15 with energy balance (D_ax = 4.3e-6 m²/s, 38 times below the upwind numerical dispersion vΔz/2 at
100 points), and the Stampi-Bombelli et al. (2024) monolith at 400 ppm with the fitted D_ax = 2.6e-3 m²/s (numerical
dispersion 2% of it).

Accuracy: e50 (relative error of the breakthrough times), E1 (time-averaged absolute difference of the normalized
outlet curves), and the 10–90% front width of the most strongly adsorbed component, each against the reference.

Timing: Apple M1 Max, 4 concurrent single-threaded runs (cost study), Apple clang `-O2` (RelWithDebInfo); wall time of
the whole process and CPU time from `/usr/bin/time`. Since 2026-11-20 every input writes the outlet only
(`WriteOutletOnly`, all the analysis reads); the times in `results.csv` are from runs that wrote the whole column, so
the study needs a rerun before they are quoted again.

## Background

- First-order upwinding adds a numerical dispersion of about vΔz/2. WENO3 (Jiang and Shu, 1996) reconstructs the face
  values from three cells with smoothness-dependent weights: third order where the profile is smooth, one-sided and
  free of oscillations across a front.
- In a gas, WENO3 reconstructs the mole fractions and keeps the total molar flux upwind, so that the species fluxes
  sum to the flux that the velocity closures (`InletPressureInletVelocity`, `InletVelocityOutletPressure`) conserve.
  Limiting each species flux separately breaks this: T15 then stops after ~100 s with a negative outlet pressure.
- The inlet value lies on the inlet face, half a cell from the centre of the first cell; the dispersion term of the
  first cell uses the same position. With the vertex-centred inlet difference instead, the monolith t50 was offset
  by about Δz/2 divided by the front speed (+1.1% at 50 points).
- A van Leer-limited MUSCL scheme was tested in a scratch build (2026-10-26) with the same accuracy as WENO3 but a
  smaller RK3 stability range on BEA (unstable at Courant 1.23): on a smooth profile it behaves like Fromm's scheme,
  whose linear RK3 limit is a Courant number of 1.18, against 1.26 for upwind and 1.63 for the third-order WENO3 weights.

## 2026-11-20: Marx inputs for T15, four schemes in the grid study

- T15 reads `marx2/ternary/T15` (TODO V-PHY-12): RK3 is stable at 0.125 s and unstable at 0.15 s (3e-2 / 5e-2 s
  before), so the cost and stability steps of T15 moved. All T15 runs were rerun.
- The grid study also runs `TVD` and `WENO5` (`GRID_SCHEMES`); all 48 grid runs were timed in one batch, four at a
  time, with the frozen binary of the paper reruns, and the three references were rerun with it.
- `generate.py` now writes `"InletCondition": "Dirichlet"`: the base inputs carry Danckwerts since 2026-11-03, and a
  regeneration without it made the monolith runs differ from their stored Dirichlet reference by 78 % in t50.
- Paper figure: `convection_cost_accuracy.pdf`, error against wall time per case for the four schemes; the outlet
  fronts are SI panels.

## 2026-12-07: panel of the main text

- The main text of Part I shows `convection_precision.pdf`: upwind and WENO3 of the three cases in one panel, drawn
  5.2 in wide for a row of three panels. The notebook has a cell for it again (last cell);
  `convection_cost_accuracy.pdf` is not in the paper.
- Only the setup, the data cells, and this cell were run. The panel therefore uses the wall times of the current
  `results.csv` (2026-12-03), while the tables stored in the notebook are those of 2026-11-20: BEA, WENO3 with 25
  grid points, 1.29 s against 1.11 s (1.52 s before the grid rerun of 2026-11-20); upwind with 200, 53.9 s against
  45.6 s (54.0 s). The curve errors agree to three digits.
