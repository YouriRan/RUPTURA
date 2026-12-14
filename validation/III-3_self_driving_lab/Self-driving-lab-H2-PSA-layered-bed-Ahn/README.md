# A self-driving lab on the layered two-bed H2 PSA of Ahn et al. (2012)

Reference: S. Ahn, Y.-W. You, D.-G. Lee, K.-H. Kim, M. Oh, C.-H. Lee, Chem. Eng. Sci. 68 (2012) 413,
doi:10.1016/j.ces.2011.09.053 (`ahn_2012_ces_68_413.pdf`). Earlier work on the same adsorbents:
`ahn_1999_adsorption_5_419.pdf`, `yang_lee_1998_aiche_44_1325.pdf`.

The paper recovers H2 from coal gas (H2/CO2/CH4/CO/N2 = 38/50/1/1/10 vol%) in two beds of activated carbon (feed
end) and zeolite 5A, 7:3 by volume, 1 m long and 3.5 cm wide. A bed is pressurized with feed, makes product for 200 s
while a part of the product purges the other bed, equalizes its pressure with the other bed, and is blown down. The
paper measures a breakthrough of the layered bed (Figs. 2 and 3), the bed temperatures of one cycle (Fig. 7), and the
H2 purity and recovery of five cycles at their cyclic steady state (Runs 6 to 10, Fig. 9: 93.3 to 99.5 % at
recoveries of 69 to 50 %), and simulates the carbon-to-zeolite ratio (Table 3). Two questions here: does RUPTURA
reproduce those experiments, and does a closed loop find better cycles at a purity of 99 %? The paper's own answer to
the second question is a simulated four-bed process with two pressure equalizations (its Table 4: 99.4 % at a
recovery of 71 %); that process is not set up here.

It is the case with everything a PSA design has to respect at once: two adsorbents in one bed, two coupled beds, the
cyclic steady state, a purity constraint, and the recovery as an objective.

| Lab | Here |
| --- | --- |
| Robot | `ruptura.selfdriving.LayeredTwoBedPressureSwingCycle`: the cycle on two beds of two adsorbents (`bed.json`, written by `generate.py`) with valves between their product ends and a product tank, `MomentumBalance` and the energy balance, run to the cyclic steady state (at most 100 cycles) |
| Inline analytics | `ruptura.selfdriving.psa.key_performance`: H2 purity of what reaches the tank, H2 recovery, and H2 productivity from the phase records |
| Brain | `propose_batch`: Gaussian processes, expected improvement of the hypervolume times the probability of an H2 purity of at least 99 % and of a recovery of at least 0, batches of 8 |
| Loop and lab notebook | `Campaign` and `campaign/experiments.csv` |

| Variable | Range | Paper |
| --- | --- | --- |
| Temperature of feed and surroundings | 288 to 328 K | 297 to 299 K |
| Adsorption pressure | 4 to 10 bar | 5, 6.5, 8 bar |
| Purge pressure | 1 to 2 bar | atmospheric |
| Feed velocity (interstitial in the carbon, at the adsorption pressure) | 0.01 to 0.06 m/s | 0.041, 0.032, 0.026 m/s (5 SLPM at 5, 6.5, 8 bar) |
| Adsorption time | 20 to 200 s | 200 s |
| Purge-to-feed ratio G (H2 of the purge per H2 fed in the adsorption) | 0.02 to 0.6 | 0.049 to 0.149 (P/F = 0.1 to 0.3) |
| Bed length, at the bed volume of the paper | 0.6 to 3.6 m | 1 m |
| Pressure equalization (share of the pressure difference that a bed gains; 0.5 is complete) | 0 to 0.5 | complete |
| Share of the activated carbon in the bed length | 0.1 to 0.9 | 0.7 measured; 0.1 to 0.9 simulated |

The two objectives are the H2 productivity, mol H2 that reaches the tank per kg of adsorbent of both beds and second
of the cycle, and the H2 recovery, that amount over the H2 fed in pressurization and adsorption. Pressurization and
blowdown take 15 s in the paper's bed at 6.5 bar and scale with the square of the bed length and with the pressure
ratio (`conversions.md`, section 5), so that long beds and high pressures pay with cycle time. A bed of another length
keeps the volume, hence the adsorbent mass, and the wall thickness of the paper's bed.

Files: `generate.py` (writes `bed.json`), `analysis.ipynb` (the breakthrough experiment, the runs of the paper through
the robot, the campaign, figures), `conversions.md` (units, isotherms, what the paper leaves open, and how each open
input was set), `digitize_figure2c.py`, `digitize_figure3.py`, `digitize_figure9.py`, and `reference_digitized/`
(readings of Figs. 2(c), 3, and 9 and Table 3), `paper_setups/experiments.csv` (Runs 6 to 10 and the carbon ratios of
Table 3), `paper_bed_more_purge/experiments.csv` (the bed of Runs 8 and 10 with more purge),
`campaign/experiments.csv`, `beyond_the_bounds/experiments.csv` (one campaign cycle moved past the bounds of the
search), `breakthrough_layered_bed_6.5bar_5SLPM/` (input and outlet of the breakthrough experiment), `figures/`.
The notebook runs what these files do not hold yet: nothing as they are, about 4 h on 8 cores from scratch.

## How the robot follows the paper

- **Isotherms, LDF coefficients, and heats of adsorption** are those of Table 2 of the paper: its loading ratio
  correlation is the extended Langmuir model (`SCI`) with a `Linear` law for the capacity and a `VantHoff` law for the
  affinity; its heats are read as cal/mol. The pellet properties are those of Yang and Lee (their Table 1) for the
  same adsorbents.
- **Gas in the pellet pores.** The pellets hold gas in their pores (total void fractions of 0.78 and 0.77, against
  0.433 and 0.357 between the pellets), for H2 as much as the gas between the pellets; the balance of RUPTURA holds
  the gas between the pellets only. The pore gas is a second, linear Langmuir site with a capacity proportional to
  1/T (`conversions.md`, section 3). It then exchanges at the LDF rate and carries the heat of adsorption of its
  component, which gas in a pore does not.
- **Axial dispersion** is the correlation of Edwards and Richardson at the feed velocity of Run 8, one value per
  layer for all phases. The Wakao equation of the paper gives 20 times as much and spreads the CO + N2 front of the
  breakthrough experiment over 140 s, against 30 s measured and 70 s with `bed.json` (`conversions.md`, section 4).
- **Three inputs that the paper does not give are set from its breakthrough experiment**: the reference state of the
  standard litre (293.15 K) from the CO2 front, and the bed-to-wall and wall-to-ambient heat-transfer coefficients
  (65 and 14.2 W m⁻² K⁻¹) from the temperature peaks and the cooling after them.
- **The cycle** maps onto the three phases of the robot per half cycle: pressurization of one bed with feed while
  the other is blown down (15 s), adsorption while the other is purged (200 s), and the equalization of both through
  their product ends (10 s in the paper, up to 15 s here: a cycle of 460 s against 450 s). The paper does not define its P/F ratio; it is taken as the purge gas over the H2 fed in
  pressurization and adsorption, so that G = 0.38 P/F times 1.21 to 1.38, the H2 fed in both phases over that of the
  adsorption, which follows from the run (`conversions.md`, section 5).
- 50 grid cells per bed.

## The experiments of the paper with RUPTURA

**Breakthrough** (6.5 bar, 5 SLPM, `figures/breakthrough_outlet.pdf`, `figures/breakthrough_temperatures.pdf`):

| | RUPTURA | Measured |
| --- | --- | --- |
| CO2 at 25 % at the outlet | 1020 s | about 1035 s |
| Temperature rise and time of the peak at 10 cm | +27.5 K at 90 s | +22.3 K at 116 s |
| at 50 cm | +23.3 K at 420 s | +20.5 K at 459 s |
| at 80 cm (zeolite) | +56.8 K at 770 s | +55.8 K at 774 s |
| CO + N2 at 10 % at the outlet | 400 s | 479 s |
| Plateau of CO + N2 | 0.25 to 0.30 | 0.21 |

The CO2 front and the temperatures were fitted with the three inputs above. The N2 front is not: it leaves 80 s
early and its plateau is higher than measured, with the isotherms of the paper as given. The model of the paper has it on
time with the same Table 2; what differs could not be found from the paper.

**Two-bed cycles at the cyclic steady state** (`figures/paper_runs_against_purge_ratio.pdf`,
`figures/paper_runs_against_pressure.pdf`; productivity per kg of adsorbent of both beds):

| Run | Pressure, bar | P/F | Purity, RUPTURA / measured / model of the paper | Recovery, RUPTURA / measured / model of the paper | Productivity, RUPTURA, mmol/(kg s) |
| --- | --- | --- | --- | --- | --- |
| 6 | 5 | 0.2 | 0.902 / 0.973 / 0.964 | 0.753 / 0.660 / 0.639 | 1.00 |
| 7 | 6.5 | 0.1 | 0.903 / 0.933 / 0.937 | 0.802 / 0.694 / 0.711 | 1.10 |
| 8 | 6.5 | 0.2 | 0.959 / 0.984 / 0.976 | 0.711 / 0.596 / 0.605 | 0.98 |
| 9 | 6.5 | 0.3 | 0.975 / 0.995 / 0.989 | 0.618 / 0.498 / 0.482 | 0.85 |
| 10 | 8 | 0.2 | 0.978 / 0.995 / 0.989 | 0.677 / 0.529 / 0.538 | 0.96 |

- The trends are those of the measurements: purity rises and recovery falls with the purge and with the pressure; the
  recovery falls by 0.92 per unit of P/F, against 0.98 measured.
- **The levels are off: RUPTURA's purity is 1.7 to 7.1 points below the measured one, and its recovery 9 to 15
  points above.** The model of the paper is within 1 point of its measurements in purity and 2.2 points in recovery.
  The impurity of the RUPTURA product is N2 (4.0 % in Run 8, with 0.1 % CO and no CO2); Runs 6 and 7 let 0.3 and
  0.4 % CO2 through and need 80 and 86 cycles to the cyclic steady state.
- What the offset is not: the bed-to-wall heat transfer. Four times the coefficient changes the purity of Run 8 by
  +0.8 points and its recovery by -1.3 (`conversions.md`, section 4).
- What it looks like: extrapolated to no purge, Run 8 loses 36 mmol of H2 per bed and cycle in RUPTURA, about 71
  in the measurements, and about 60 in the model of the paper (from the lines of recovery against P/F). The CO2 zone of RUPTURA reaches 0.5 to 0.7 m at the end of the adsorption and the bed holds 68 % H2 in its
  gas after the purge; Fig. 8 of the paper has the zone at 0.3 to 0.55 m and mostly CO2 and N2 in the gas after the
  purge. N2 is the impurity of the product, and its front is the one that is early in the breakthrough experiment.

**Carbon ratio** (Run 8, `figures/paper_runs_against_carbon_ratio.pdf`): the paper gives no measurement, only its
model.

| Share of carbon | 0.9 | 0.8 | 0.7 | 0.6 | 0.5 | 0.4 | 0.3 | 0.2 | 0.1 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Purity, RUPTURA | 0.936 | 0.946 | 0.959 | 0.965 | 0.967 | 0.962 | 0.951 | 0.930 | 0.870 |
| Purity, model of the paper | 0.965 | 0.969 | 0.975 | 0.982 | 0.985 | 0.995 | 0.992 | 0.993 | 0.994 |
| Recovery, RUPTURA | 0.714 | 0.714 | 0.711 | 0.709 | 0.710 | 0.715 | 0.723 | 0.731 | 0.742 |
| Recovery, model of the paper | 0.640 | 0.609 | 0.604 | 0.597 | 0.593 | 0.546 | 0.538 | 0.513 | 0.504 |

Both models gain purity from 0.9 down to 0.5. Below that they part: the paper's purity stays at 99 % while its
recovery falls by 9 points; RUPTURA's purity falls and its recovery stays. In RUPTURA the zeolite-rich beds let N2
through (3.7 to 11.5 %, with CO, CH4, and at 0.1 also CO2), and take 44 to more than 100 cycles to settle.

## Results of the campaign

> Note (2026-12-10): the numbers of this section are those of earlier campaigns, run before the brain changed to the
> expected hypervolume improvement (their lab notebooks are in the git history). The lab notebooks and figures here
> now hold the rerun of 2026-12-07/08 with the new brain; Part III of the paper gives its results.

136 experiments in 16 rounds in 2 h 26 min on 8 workers (206 s per experiment in the median, 17 min at most); none
failed, 18 did not reach the cyclic steady state within 100 cycles (none of them on the front), 29 send nothing to
the tank, and 74 give a product of at least 99 % H2. The hypervolume grows from 0.18 after the first round to 0.74
mmol/(kg s) and stays there after the 81st experiment (`figures/hypervolume.pdf`).

| Cycle | Purity | Recovery | Productivity, mmol/(kg s) | T, P_H, v_F, t_ads, G, L, e, s |
| --- | --- | --- | --- | --- |
| Run 9, measured | 0.995 | 0.498 | 0.69 | 298 K, 6.5 bar, 0.032 m/s, 200 s, 0.149, 1 m, 0.5, 0.7 |
| Run 10, measured | 0.995 | 0.529 | 0.75 | 298 K, 8 bar, 0.026 m/s, 200 s, 0.105, 1 m, 0.5, 0.7 |
| Run 8, RUPTURA | 0.959 | 0.711 | 0.98 | 298 K, 6.5 bar, 0.032 m/s, 200 s, 0.099, 1 m, 0.5, 0.7 |
| Run 9, RUPTURA | 0.975 | 0.618 | 0.85 | as measured |
| Run 10, RUPTURA | 0.978 | 0.677 | 0.96 | as measured |
| Bed of Run 10 with 2.4 times its purge, RUPTURA | 0.991 | 0.413 | 0.59 | 298 K, 8 bar, 0.026 m/s, 200 s, 0.25, 1 m, 0.5, 0.7 |
| Campaign, most productive (exp. 80) | 0.991 | 0.589 | 0.98 | 288 K, 8.6 bar, 0.060 m/s, 200 s, 0.085, 2.09 m, 0.05, 0.59 |
| Campaign, exp. 65 | 0.991 | 0.632 | 0.97 | 288 K, 7.8 bar, 0.060 m/s, 200 s, 0.081, 1.96 m, 0.14, 0.55 |
| Campaign, exp. 37 | 0.993 | 0.719 | 0.96 | 288 K, 8.5 bar, 0.060 m/s, 200 s, 0.099, 1.88 m, 0.38, 0.54 |
| Campaign, exp. 52 | 0.993 | 0.750 | 0.87 | 288 K, 8.5 bar, 0.060 m/s, 196 s, 0.075, 2.00 m, 0.40, 0.53 |
| Campaign, highest recovery (exp. 67) | 0.992 | 0.763 | 0.74 | 288 K, 8.4 bar, 0.060 m/s, 194 s, 0.060, 2.12 m, 0.46, 0.51 |

The productivity of a measured run is that of RUPTURA times the measured over the simulated recovery (the paper
reports none). All campaign cycles purge at 1.00 bar. `figures/recovery_against_productivity.pdf`,
`figures/pareto_setups.pdf`.

- **The comparison holds inside RUPTURA only.** There no run of the paper reaches 99 %: Runs 9 and 10 stop at 97.5
  and 97.8 %. With more purge, the paper's bed reaches 99 % at 8 bar and G = 0.25, at a recovery of 0.41 and
  0.59 mmol/(kg s); at 6.5 bar it stays below 99 % up to G = 0.4, where the recovery is 0.14
  (`paper_bed_more_purge/experiments.csv`).
- **At 99 % the campaign gives 1.6 times the productivity and 31 points more recovery** than the paper's bed with more
  purge (exp. 37). Against Run 8 it turns a product of 95.9 % into one of 99.3 % at the same recovery and
  productivity.
- **The productivity does not go beyond that of the paper's runs.** The front ends at 0.98 mmol/(kg s), the
  productivity of Run 8. Its beds take 1.2 to 1.5 times the H2 of Run 8 per cycle and need 1.2 to 1.6 times its
  cycle time. The gain is purity, and recovery.
- How the cycles differ from the paper's: 10 K colder, 7.8 to 8.6 bar, a bed twice as long and 2.5 cm wide at twice
  the velocity, more zeolite (carbon share 0.51 to 0.59), and no more purge than the paper used. Along the front the
  pressure equalization trades productivity for recovery: complete equalization recovers the most H2 and takes the
  longest cycle (757 against 587 s).

**Past the bounds of the search.** The Pareto cycles have the temperature, the purge pressure, the feed velocity, and
the adsorption time at a bound. Exp. 37 moved past them (`beyond_the_bounds/experiments.csv`):

| Change to exp. 37 | Purity | Recovery | Productivity, mmol/(kg s) | Cycle time, s |
| --- | --- | --- | --- | --- |
| None | 0.9930 | 0.719 | 0.96 | 641 |
| 278 K | 0.9972 | 0.712 | 0.98 | 648 |
| Adsorption 300 s at 0.04 m/s (the same feed per cycle) | 0.9972 | 0.705 | 0.73 | 832 |
| Adsorption 400 s at 0.03 m/s | 0.9983 | 0.698 | 0.58 | 1029 |
| 0.09 m/s in a bed of 2.82 m (the same feed per kg) | 0.9975 | 0.718 | 0.67 | 936 |
| 0.12 m/s in a bed of 3.76 m | 0.9986 | 0.717 | 0.47 | 1346 |
| Adsorption 300 s in a bed of 2.82 m | 0.9993 | 0.708 | 0.55 | 1119 |
| Adsorption 400 s in a bed of 3.76 m | 0.9999 | 0.702 | 0.36 | 1707 |
| Adsorption 100 s in a bed of 0.94 m (inside the bounds) | 0.776 | 0.773 | 2.27 | 273 |

The box does not hold the productivity back. Longer adsorption and longer beds buy purity and pay with cycle time;
half the bed and half the cycle more than doubles the productivity and loses the purity (15.7 % N2 and 5.4 % CO2 in
the product). Only the temperature bound costs something: 10 K colder gives 0.4 points of purity and 2 % of
productivity.

What the result leaves out, and why it is not yet a design:

- **The offset against the measurements** (above). For the paper's own runs RUPTURA is 9 to 15 points high in
  recovery and 1.7 to 7.1 points low in purity; the first flatters the campaign, the second holds it back. A gain
  inside the model says where to look, not what the unit will give.
- The length of the bed follows from the rule for the pressurization time (square of the length): the beds of the
  front spend 51 to 72 % of their cycle making product, against 87 % in the paper. With valves that pressurize a long
  bed faster, the optimum moves.
- The dispersion of `bed.json` is that of the paper's feed velocity. With the Edwards-Richardson value of their own
  velocity and pressure (2.2 times as much), exp. 37 gives 0.9923 at a recovery of 0.718, and exp. 80 0.9901 at
  0.589 (single runs, not kept in the folder).
- The Pareto cycles sit at the constraint (99.1 to 99.3 %) on 50 grid cells per bed; a finer grid was not run.
- The paper's own route to 99 % at a recovery above 70 % is four beds with two equalizations (its Table 4).
- Six setups that send nothing to the tank reached the optimizer with a purity above 0.99, which is rounding
  (TODO.md B-PY-11). They have no productivity and are not counted here.

## Open points

- [ ] The offset of purity and recovery against the measured cycles. To ask the authors: how P/F is defined, how
      much feed the pressurization takes, the reference state of the standard litre, the pressure at the end of the
      equalization, and the dead volumes of the unit.
- [ ] The gas in the pellet pores in the balances themselves, in place of the second site (TODO.md F-PHY-15; a
      change of the model equations).
- [ ] The Pareto cycles on a finer grid, and with the dispersion of their own velocity.
- [ ] A lower temperature bound, if cooling the feed is an option: at 278 K exp. 37 gains 0.4 points of purity and
      2 % of productivity.
- [ ] The four-bed process of Table 4 of the paper, with two pressure equalizations.
