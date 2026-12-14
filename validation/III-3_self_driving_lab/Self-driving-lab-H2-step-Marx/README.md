# A self-driving lab on the breakthrough experiments of Marx et al. (2014)

Reference: D. Marx, L. Joss, N. Casas, J. Schell, M. Mazzotti, Adsorption 20 (2014) 493. Validation of the
breakthrough curves: `../../I-3.2.1_energy_balance_marx`.

The paper reports 24 ternary breakthrough experiments (T1 to T24) and no optimized process, so its "best setup" is
defined here: each experiment is read as one adsorption step that purifies H2, and scored by the H2 productivity and
recovery of that step. The question: does a closed loop of RUPTURA simulations find better setups than the best of
T1 to T24? (The pressure-swing cycles on the same column are in `../Self-driving-lab-H2-PSA`.)

| Lab | Here |
| --- | --- |
| Robot | `ruptura.selfdriving.PurificationStep`: one adsorption step on the helium-filled column of the validated inputs (`marx2/ternary/T15` and `T3`), run until N2 or CO2 reaches 0.1 % at the outlet |
| Inline analytics | `ruptura.selfdriving.step.key_performance`: H2 purity (free of helium), recovery, and productivity from the phase record |
| Brain | `propose_batch`: Gaussian processes, expected improvement of the hypervolume times the probability of a purity of 99.9 %, batches of 8 |
| Loop and lab notebook | `Campaign` and `campaign_40_30_30/experiments.csv`, `campaign_15_80_5/experiments.csv` |

| Variable | Range | Experiments |
| --- | --- | --- |
| Temperature of the feed and the surroundings | 298 to 318 K | 298, 318 K |
| Pressure | 1 to 20 bar | 1, 5, 10, 20 bar |
| Feed velocity (interstitial) | 0.0274 to 0.0824 m/s | 1e-5, 2e-5, 3e-5 m3/s |
| Column length, at the sorbent mass of the experiments | 0.6 to 3.6 m | 1.2 m |

Files: `analysis.ipynb` (campaigns, the experiments through the robot, figures), `conversions.md`, the lab notebooks,
`paper_experiments_*/experiments.csv` (T13 to T24 and T1 to T12), `figures/`.

## How the robot follows the paper

- At the temperature, pressure, and velocity of an experiment, the robot writes the validated input of that
  experiment: k_CO2 of Table 6 (linear in T), the bed-to-wall coefficient of Eq. 3, and the gas-to-solid coefficient
  follow the setup (checked for all 24; `conversions.md`).
- The step ends when N2 or CO2 reaches 0.1 % at the outlet; the product is the H2 that left until then, its purity
  counted without the helium that filled the column. There is no regeneration: the KPIs are those of the adsorption
  alone and bound those of a cycle from above.

## Results

> Note (2026-12-10): the numbers of this section are those of earlier campaigns, run before the brain changed to the
> expected hypervolume improvement (their lab notebooks are in the git history). The lab notebooks and figures here
> now hold the rerun of 2026-12-07/08 with the new brain; Part III of the paper gives its results.

Two campaigns of 136 experiments in 16 rounds, 90 s each on 8 workers (1 s per experiment).

### 40/30/30 CO2/N2/H2 (T13 to T24)

| Setup | Productivity, mmol/(kg s) | Recovery | T, P, v, L |
| --- | --- | --- | --- |
| T17, most productive experiment | 5.63 | 0.458 | 298 K, 10 bar, 0.082 m/s, 1.2 m |
| T16 | 4.27 | 0.522 | 298 K, 10 bar, 0.055 m/s, 1.2 m |
| T13, highest recovery | 0.29 | 0.716 | 298 K, 1 bar, 0.027 m/s, 1.2 m |
| Campaign, most productive (exp. 81) | 7.61 | 0.295 | 298 K, 20 bar, 0.082 m/s, 1.14 m |
| Campaign, exp. 29 | 5.91 | 0.463 | 298 K, 20 bar, 0.082 m/s, 2.31 m |
| Campaign, highest recovery (exp. 39) | 0.10 | 0.732 | 298 K, 1 bar, 0.027 m/s, 3.6 m |

- The 298 K experiments are already Pareto-optimal or close to it: no campaign experiment beats T13 or T16 in both
  objectives, one beats T17 (5 % more productivity at the same recovery), and T14, T15, and T18 are passed by 1 to
  4 points of recovery or 19 to 26 % of productivity. The 318 K experiments (T19 to T24) are each dominated by 20 to
  36 campaign experiments: every Pareto setup is within 1 K of 298 K, the lower bound.
- The campaign extends the front beyond the experiments: to 7.6 mmol/(kg s) at 20 bar and the highest velocity
  (35 % above T17, at a recovery of 0.30 to 0.41), and to a recovery of 0.73 at 1 bar on the longest column. The
  hypervolume grows from 3.08 (the twelve experiments) to 4.09.
- Along the front the pressure runs from 1 bar (highest recovery) to 20 bar (most productive): the experiments at 1,
  5, 10, and 20 bar sample this trade-off. Productivity grows with the molar feed per kg sorbent, `P v / L`; recovery
  falls with it, as the fronts take a larger share of the column.

### 15/80/5 CO2/N2/H2 (T1 to T12)

- With 5 % H2, the product of a step is small (at most 0.13 mmol/(kg s)): H2 leaves together with the helium that
  filled the column, and N2 follows closely. Five experiments (T5, T6, T10 to T12) end below 99.9 % H2, free of
  helium; 7 of the 136 campaign experiments do.
- Every experiment is dominated by at least one campaign experiment (T1 by one, T2 by six): at the productivity of
  T3 (0.10 mmol/(kg s) at 10 bar) the campaign reaches a recovery of 0.30 instead of 0.15, at 4.6 bar on a column of
  3.0 m. The Pareto setups have columns of 1.7 to 3.6 m (14 of 40 at the upper bound) at 1 to 8 bar and 298 to 302 K:
  a longer column of the same sorbent mass separates the H2 front from the N2 front. The hypervolume grows from 0.035
  (the seven experiments at the target) to 0.053.

## Open points

- [ ] The step has no regeneration; the cycle on this column is `../Self-driving-lab-H2-PSA`. Marx et al. report no
      process to compare with.
- [ ] The product gas of the step starts with the helium of the column. A step on a column filled with H2 (as after a
      backfill) would give the purity of a cycle.
- [ ] The stop at 0.1 % of an impurity at the outlet is conservative for the 40/30/30 feed (product purity 99.99 % and
      more); a stop on the purity of the collected product would raise the recovery.
