# A self-driving lab on the sorption-enhanced water-gas shift reactor of Stadler et al. (2022)

Reference: T. J. Stadler, L. J. Bender, P. Pfeifer, Front. Chem. Eng. 4 (2022) 1000064,
doi:10.3389/fceng.2022.1000064. Validation of the laboratory experiments: `../../I-3.2.4_reactions_stadler`.

The paper simulates a pilot plant of six reaction chambers (its Table 2 and Figs. 9 to 12): a chamber makes H2 from CO
and steam at 8 bar while K-HDMO takes up the CO2 (mode M2) until the CO2 fraction at its outlet exceeds 0.05, and is
regenerated with steam and N2 at 1 bar (M4) while the other five take their turn. Its case study varies the CO2
fraction that ends M2, the adsorption-to-desorption flow ratio, and the catalyst fraction. Two questions here: does
RUPTURA reproduce that case study, and does a closed loop find better cycles?

| Lab | Here |
| --- | --- |
| Robot | `ruptura.selfdriving.SorptionEnhancedReactionCycle`: reactive adsorption and regeneration on one slit of a chamber (`pilot_plant_chamber_base_case_8bar-1bar_523K`, written by `generate.py`), run to the cyclic steady state |
| Inline analytics | `ruptura.selfdriving.reactor.key_performance`: H2 productivity, H2 per purge gas, yield, and CO2 in the dry product gas from the phase records |
| Brain | `propose_batch`: Gaussian processes, expected improvement of the hypervolume times the probability of at most 5 % CO2 in the product, batches of 8 |
| Loop and lab notebook | `Campaign` and `campaign/experiments.csv` |

| Variable | Range | Paper |
| --- | --- | --- |
| Feed velocity (interstitial, at 8 bar) | 0.0126 to 0.15 m/s | 0.0126 to 0.076 m/s (base case 0.0505) |
| Purge-to-feed ratio (mol purge gas per mol feed) | 0.1 to 2 | 0.33 to 2 (base case 0.5) |
| Regeneration time | 20 to 1500 s | five times the adsorption time (six chambers) |
| Bed length, at its mass of solids | 0.1 to 0.9 m | 0.3 m |
| Catalyst fraction of the first quarter | 0.02 to 0.2 | 0.02 to 0.08 (base case 0.05) |

The two objectives are the H2 productivity, mol H2 in the product per kg of solids and second of the whole cycle, and
the H2 made per mol of purge gas. The regeneration time is free; the number of chambers for a continuous product
follows as cycle time over adsorption time (6 in the paper).

Files: `generate.py` (base input), `analysis.ipynb` (campaign, the case study of the paper through the robot,
figures), `conversions.md`, `digitize_figures_11_12.py` and `reference_digitized/` (the markers of Figs. 11A and 12A),
`campaign/experiments.csv`, `paper_setups/experiments.csv` (the 13 cases of the paper), `figures/`.

## How the robot follows the paper

- Kinetics, isotherm, and dispersion are those of the validated laboratory cases; the bed is that of Table 2. The
  model is the paper's: isothermal, constant velocity (`FixedVelocity`), the pressure of a phase set at once.
- **The flows of Table 2 are taken through one slit**, not the seven of a chamber: with seven, the first adsorption
  lasts 469 s and the bed ends at 97 % of its capacity, against 75 s and 85 % in Figs. 9C and 9E; with one, 58 s and
  83 % (`conversions.md`, section 2). The paper does not say which.
- The outlet can end the adsorption after one residence time, in which the feed displaces the gas that the
  regeneration left (1, 1.5, and 2 residence times give the same cycle).
- **The regeneration vents at 1 bar.** RUPTURA takes the pressure of a phase at the inlet and lowers it along the bed
  by the Ergun drop, which the paper neglects: 0.12 bar for the purge flow of the base case. With the purge gas at
  1 bar at the inlet, a fast purge regenerated the end of the bed far below 1 bar (about 0.55 bar for the most productive
  cycles of a first campaign, which was discarded). The robot lets the purge gas enter at 1 bar plus its pressure
  drop.
- The Freundlich isotherm has an infinite slope at zero pressure: CO2 born on fresh sorbent held both integrators at
  steps of 1e-5 s. Absolute tolerances of 1e-2 mol/m3 and 1e-5 mol/kg run a cycle in 0.2 s (TODO.md B-ITG-26).

## The case study of the paper with RUPTURA

Each case to its cyclic steady state with a regeneration of five times its adsorption time (found by repeating the
run), against the markers of Figs. 11A and 12A:

| Case | Adsorption time, RUPTURA / paper, s | Loading at its end over the maximum, RUPTURA / paper |
| --- | --- | --- |
| Base case (CO2 limit 0.05, flow ratio 2) | 38.0 / 53.2 | 0.83 / 0.85 |
| CO2 limit 0.02 | 35.5 / 48.8 | 0.81 / 0.81 |
| CO2 limit 0.10 | 41.4 / 59.0 | 0.87 / 0.89 |
| CO2 limit 0.20 | 50.4 / 70.2 | 0.93 / 0.94 |
| Flow ratio 0.5 | 216 / 276 | 0.96 / 0.95 |
| Flow ratio 1 | 96 / 128 | 0.92 / 0.91 |
| Flow ratio 3 | 19.0 / 32.3 | 0.75 / 0.78 |

- The loadings agree within 2 points over the CO2 limit and within 4 points over the flow ratio. The adsorption times
  are 27 to 30 % shorter than in the paper over the CO2 limit, and 22 to 41 % shorter over the flow ratio, with the
  same trends (a factor 1.42 from a limit of 0.02 to 0.2, against 1.44).
- The catalyst fraction (0.02 to 0.08) changes the adsorption time by 2 %, as the paper finds.
- Six of the 13 cases miss the cyclic-steady-state tolerance of 0.2 % within 30 cycles (changes of 0.2 to 2.4 %
  from cycle to cycle; the adsorption ends at a threshold, so that its length jitters).

## Results of the campaign

> Note (2026-12-10): the numbers of this section are those of earlier campaigns, run before the brain changed to the
> expected hypervolume improvement (their lab notebooks are in the git history). The lab notebooks and figures here
> now hold the rerun of 2026-12-07/08 with the new brain; Part III of the paper gives its results.

136 experiments in 16 rounds in 12 min on 8 workers (1.4 s per experiment in the median, 225 s at most); none failed,
21 did not reach the cyclic steady state within 30 cycles (3 of them on the front), and 123 keep the CO2 in the dry
product gas at or below 5 %.

| Cycle | Productivity, mmol/(kg s) | H2 per purge gas | Yield | CO2 in dry product | Chambers | v_F, G, t_reg, L, w_cat |
| --- | --- | --- | --- | --- | --- | --- |
| Paper, base case | 0.47 | 0.10 | 0.84 | 0.9 % | 6 | 0.051 m/s, 0.5, 190 s, 0.3 m, 0.05 |
| Paper, flow ratio 3 (its most productive) | 0.66 | 0.14 | 0.78 | 1.8 % | 6 | 0.076 m/s, 0.33, 95 s, 0.3 m, 0.05 |
| Campaign, most productive (exp. 113) | 1.71 | 0.11 | 0.77 | 2.3 % | 2.0 | 0.048 m/s, 2.0, 20 s, 0.21 m, 0.09 |
| Campaign, exp. 47 | 1.34 | 0.39 | 0.76 | 3.8 % | 1.7 | 0.080 m/s, 0.89, 20 s, 0.55 m, 0.02 |
| Campaign, exp. 130 | 0.64 | 0.99 | 0.81 | 5.0 % | 1.2 | 0.013 m/s, 1.5, 20 s, 0.28 m, 0.02 |
| Campaign, most H2 per purge gas (exp. 82) | 0.18 | 1.32 | 0.83 | 4.9 % | 1.8 | 0.013 m/s, 0.24, 252 s, 0.65 m, 0.04 |

- Every case of the paper is dominated: by 45 (flow ratio 3) to 103 (flow ratio 0.5) campaign experiments. Against
  the base case the campaign gives 3.6 times the productivity at the same H2 per purge gas, or 9.9 times the H2 per
  purge gas at a higher productivity; against the most productive case of the paper, 2.5 times the productivity. The
  hypervolume grows from 0.094 (the 13 cases) to 1.23.
- The gain comes from the regeneration time. With six chambers the bed is purged for five times the adsorption time
  (190 s for 38 s). The desorption rate of the model rises steeply with the loading (`k_des ~ exp(17 q / q_max)`), so
  that the first seconds of a purge do most of the work: the Pareto cycles regenerate for 20 to 47 s in the productive
  half of the front, with 1.2 to 2.1 chambers, at a working capacity of 0.06 to 0.09 mol/kg against 0.11.
- What the result leaves out, and why it is not yet a design:
  - 9 of the 29 Pareto cycles have the regeneration time at its lower bound (20 s), 11 the longest bed, 2 the
    strongest purge: the front is set by the box.
  - The model changes the pressure between 8 and 1 bar at once and at no cost of gas or time. Cycles of 40 s would
    spend a large part of their time and feed on the pressure change; the paper itself advises against fast
    switching. The gas in the bed at the switch is lost in both models (yields of 0.70 to 0.83).
  - The cycles with the most H2 per purge gas run at the CO2 limit: 4.6 to 5.0 % CO2 in the dry product, against
    0.9 % in the base case. They regenerate less and accept a product at the specification.
  - The desorption kinetics were fitted to regenerations of 40 min (Figs. 6 to 8 of the paper).
  - The adsorption times of the paper's own cases come out 22 to 41 % short (above), and the paper's Fig. 8B is not
    reproduced by its stated parameters (`../../I-3.2.4_reactions_stadler/README.md`).

## Open points

- [ ] Ask the authors through which cross-section the 1000 mL/min of Table 2 flow, and how their model handles the
      gas in the bed at the switch from M4 to M2.
- [ ] Pressurization and blowdown as phases (`InletPressureInletVelocity` with `ClosedEnd` and `PressureRamp`, as in
      `PressureSwingCycle`), so that short cycles pay for the pressure change; then the serial configuration of the
      paper (M1 and M3, two chambers in series) with `Columns` and `Connections`.
- [ ] A lower bound on the regeneration time from what valves and the pressure change allow.
