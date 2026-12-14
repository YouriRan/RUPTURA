# A self-driving lab on the monolith of Stampi-Bombelli et al. (2024)

Reference: V. Stampi-Bombelli, A. Storione, Q. Grossmann, M. Mazzotti, Ind. Eng. Chem. Res. 63 (2024) 11637,
doi:10.1021/acs.iecr.4c01392. Validation of the breakthrough curves: `../../I-3.2.2_monoliths_stampi_bombelli`.

The paper compares a packed bed and a monolith for CO2 capture from air (400 ppm) by two KPIs of the adsorption step
(its Section 2.6 and Fig. 8a): the productivity, mol CO2 per kg sorbent and second, and the specific energy of the
blower. Its best setups are the monolith at 0.18 to 3 mmol/s with the adsorption stopped at 50 to 90 % of the
breakthrough (t50 to t90). The question here: does a closed loop of RUPTURA simulations find better setups?

| Lab | Here |
| --- | --- |
| Robot | `ruptura.selfdriving.MonolithCaptureStep`: one adsorption step on the monolith of the validated input (`dl_from_stampibombelli/monolith_400ppm_2mmol`), run until the CO2 at the outlet reaches the stop fraction |
| Inline analytics | `ruptura.selfdriving.monolith.key_performance`: productivity, blower energy, and capture from the phase record (Eqs. 30 to 34 of the paper) |
| Brain | `propose_batch`: Gaussian processes, expected improvement of the hypervolume, batches of 8; no constraint |
| Loop and lab notebook | `Campaign` and `campaign/experiments.csv` |

| Variable | Range | Paper |
| --- | --- | --- |
| Feed flow | 0.18 to 3 mmol/s (the range of the measured pressure drops) | 0.18, 1, 2, 3 mmol/s |
| Stop fraction (outlet over feed CO2 at the end of the step) | 0.05 to 0.95 | 0.5, 0.7, 0.8, 0.9 |
| Monolith length, at its sorbent mass of 57.82 g | 0.05 to 0.5 m | 0.13 m |
| Channel width | 0.5 to 4 mm | 2 mm |
| Wall thickness | 0.1 to 0.8 mm | 0.4 mm |

Files: `analysis.ipynb` (campaigns, the setups of the paper through the robot, figures), `conversions.md`,
`digitize_figure8.py` and `reference_digitized/figure8a_kpis.csv` (the markers of Fig. 8a), `campaign/`,
`campaign_channels_only/`, and `campaign_with_regeneration/` (lab notebooks), `paper_setups*/experiments.csv` (the 16
setups of the paper), `figures/`.

## How the robot follows the paper

- The baseline is the validated input: at the monolith of the paper the robot writes its velocity, void fraction,
  144 channels, k1, k2, and D_L exactly.
- Mass transfer follows the correlations of Table 4 of the paper for the film and the wall pores, scaled to the
  coefficients of its Table 7; the pore coefficient of the alumina coat (537 1/s, what Table 7 leaves next to the
  wall pores) does not change with the monolith. D_L keeps the fitted `1.22 u^2 + 0.0004` of the paper with the
  channel-width dependence of Taylor dispersion.
- The pressure drop is the one the paper measured over the monolith and its housing (Fig. S3b), interpolated in the
  flow, plus the change of the Hagen-Poiseuille drop of the channels. The measured drop is 700 to 3400 times the
  Hagen-Poiseuille drop: the blower energy of Fig. 8a is that of the test rig, and the monolith hardly changes it.
- At the 16 setups of the paper, RUPTURA gives 0.91 to 1.05 of the productivity and 0.89 to 1.07 of the blower energy
  of the markers of Fig. 8a.

## Results

> Note (2026-12-10): the numbers of this section are those of earlier campaigns, run before the brain changed to the
> expected hypervolume improvement (their lab notebooks are in the git history). The lab notebooks and figures here
> now hold the rerun of 2026-12-07/08 with the new brain; Part III of the paper gives its results.

136 experiments in 16 rounds, about one minute on 8 workers (0.03 s per experiment; the brain takes the time).

| Setup | Productivity, µmol/(kg s) | Blower energy, MJ/mol | Capture |
| --- | --- | --- | --- |
| Paper, 3 mmol/s at t50 (marker of Fig. 8a) | 19.06 | 1.090 | |
| Paper, 3 mmol/s at t50 (RUPTURA) | 18.65 | 1.078 | 0.90 |
| Campaign, most productive (exp. 108) | 20.75 | 0.984 | 0.99 |
| Campaign, exp. 31 at 2.77 mmol/s | 19.12 | 0.821 | 1.00 |
| Paper, 0.18 mmol/s at t50 (marker of Fig. 8a) | 1.26 | 0.0122 | |
| Campaign, least energy (exp. 82) | 1.23 | 0.0123 | 0.99 |

- The campaign passes the best setup of the paper by a small margin: 9 % more productivity at 10 % less blower
  energy than the marker at 3 mmol/s and t50, or the same productivity at 25 % less energy. At 0.18 mmol/s the marker
  of the paper already lies on the front. The hypervolume grows from 27.5 (the 16 setups of the paper, RUPTURA) to
  34.3 µmol/(kg s) MJ/mol.
- The front is the line of complete capture: when all CO2 that enters stays in the monolith, the productivity is
  `y F / m_s` and the energy `dP R T / (eta y P)`, both set by the flow alone (20.75 µmol/(kg s) and 0.97 MJ/mol at
  3 mmol/s). The front reaches 0.91 to 1.00 of that productivity. No setup can pass this line at a given flow.
- The gain comes from stopping earlier, not from the monolith: 34 of the 63 Pareto setups stop at the lower bound of
  the stop fraction (0.05), 46 below 0.15, where the paper stops at 0.5 to 0.9 and captures 57 to 95 %. The lengths,
  channel widths, and wall thicknesses of the front span their whole ranges.
- The paper says the same of its own KPIs ("stopping adsorption early improved our KPIs ... definitive conclusions on
  adsorption times require consideration of the whole DAC cycle"): a step that stops at 5 % breakthrough fills the
  sorbent less and needs regenerating more often, which these two KPIs do not count.

### The monolith alone (`campaign_channels_only/`)

A second campaign takes the Hagen-Poiseuille drop of the channels alone and lets the flow go to 30 mmol/s.

- The blower energy is then 0.1 to 26 J/mol on the front up to 200 µmol/(kg s), against 18 to 500 J/mol for the
  setups of the paper with the same pressure drop, at up to ten times their productivity (the last setup of the
  front gains 3 % more productivity for 18 kJ/mol, at 1.1 m/s).
- All of it comes from the bounds: 16 of the 17 Pareto setups have the shortest monolith (0.05 m), 15 the widest
  channels (4 mm), 12 walls of 0.10 to 0.13 mm, and the flow goes to its upper bound. At a given sorbent mass a
  shorter monolith has more frontal area, so that the pressure drop falls as `L^2 / w_1^2`; a fresh sorbent captures
  95 % and more even at these flows, with steps of 22 s.
- This is not a design: without the regeneration and the housing, the KPIs of the adsorption step have no optimum
  inside the box. Velocities above the 0.13 m/s of the experiments also extrapolate the fitted D_L (the one setup at
  0.48 m/s in wide channels broke through at once and counts as no capture). The campaign is kept as the check that
  the search exploits what the objective leaves out.

### What the two KPIs leave out: the regeneration heat (estimate, 2026-11-30)

Heating the monolith from 295 to 373 K (784 J/(kg K), as in the inputs of the paper) costs 61 kJ per kg of monolith,
of which 93 wt% is inert mullite. Per mol of CO2 that is 61 kJ/kg over the loading at the end of the step, plus the
heat of adsorption (70 kJ/mol); no regeneration was simulated.

| Setup | Loading at the end, mmol/kg | Capture | Blower, MJ/mol | Regeneration heat, MJ/mol |
| --- | --- | --- | --- | --- |
| Paper, 0.18 mmol/s at t90 | 17.2 | 0.78 | 0.015 | 3.6 |
| Paper, 0.18 mmol/s at t50 | 15.9 | 0.95 | 0.013 | 3.9 |
| Paper, 3 mmol/s at t50 | 12.7 | 0.90 | 1.08 | 4.9 |
| Campaign, most productive (exp. 108) | 6.8 | 0.99 | 0.98 | 9.1 |
| Campaign, exp. 31 | 9.0 | 1.00 | 0.82 | 6.8 |

- The regeneration heat is 4 to 300 times the blower energy, and it falls with the loading: counted in, the setups of
  the paper beat the Pareto setups of the campaign (6 MJ/mol in total at 3 mmol/s and t50, against 10 MJ/mol for
  exp. 108). The earlier stop buys its capture with a bed that is 40 to 50 % full.
- Channel shape hardly matters for these KPIs: with the film coefficient scaled by the Sherwood number of a
  triangular, hexagonal, or circular channel (2.47, 3.34, 3.66 against 2.98 for the square one), k1 changes by -13 to
  +15 % and productivity, blower energy, and loading by less than 1 % at 3 mmol/s, for stops at 0.05, 0.5, and 0.9.
  RUPTURA's `ChannelShape` sets the area, the perimeter, and the hydraulic diameter of a channel; its pressure drop
  uses 32 mu u / d_h^2 for every shape.
- Two monoliths in series (lead and lag) would give both a full lead bed and complete capture. A first try with
  `Columns` and a `Connections` valve from `A.ProductEnd` to `B.FeedEnd` passed no gas, on these monoliths and on
  the packed beds of `examples/PSA-H2-activated-carbon-two-beds` alike (TODO.md B-CYC-3).

### The cycle: regeneration in the objective (`campaign_with_regeneration/`, 2026-11-30)

`MonolithCaptureStep(..., regeneration_temperature=373.15)` takes the step as one half of a temperature-swing cycle.
The regeneration is the estimate above, not a simulation: the whole monolith is heated from 295 to 373 K, what the
step took up is desorbed, and the regeneration lasts one hour (the paper finds the monolith regenerated in less than
an hour, its Section 3.4), without heat recovery. The objectives are the productivity of the cycle,
`q_ads / (t_ads + t_reg)`, and the total energy, blower plus regeneration heat; the variables and their ranges are
those of the first campaign. 136 experiments, about one minute. `figures/monolith_cycle_setup.tex` draws the setup
(TikZ, written by hand): the monolith with the five variables, the simulated adsorption, the regeneration as a formula,
and the two objectives.

| Setup | Cycle productivity, µmol/(kg s) | Total energy, MJ/mol | Stop, capture, loading (mmol/kg) | F, L, w_1, w_wall |
| --- | --- | --- | --- | --- |
| Paper, 3 mmol/s at t80 (its most productive) | 3.21 | 5.57 | 0.80, 0.73, 14.6 | 3 mmol/s, 0.13 m, 2 mm, 0.4 mm |
| Paper, 2 mmol/s at t70 | 2.99 | 4.73 | 0.70, 0.82, 14.6 | 2 mmol/s, 0.13 m, 2 mm, 0.4 mm |
| Paper, 0.18 mmol/s at t90 (its least energy) | 0.81 | 3.64 | 0.90, 0.78, 17.2 | 0.18 mmol/s, 0.13 m, 2 mm, 0.4 mm |
| Campaign, most productive (exp. 51) | 3.32 | 5.43 | 0.83, 0.89, 14.6 | 3 mmol/s, 0.50 m, 0.5 mm, 0.1 mm |
| Campaign, exp. 93 | 3.30 | 5.38 | 0.76, 0.93, 14.3 | 3 mmol/s, 0.12 m, 0.5 mm, 0.1 mm |
| Campaign, exp. 90 | 3.18 | 4.71 | 0.74, 0.95, 14.7 | 2.1 mmol/s, 0.29 m, 0.5 mm, 0.1 mm |
| Campaign, least energy (exp. 132) | 0.88 | 3.60 | 0.95, 0.83, 17.4 | 0.19 mmol/s, 0.08 m, 0.5 mm, 0.8 mm |

- With the regeneration counted, the setups of the paper are close to the front again: 15 of the 16 are dominated,
  by 2 to 15 % in productivity at no more energy for flows of 1 mmol/s and more, or by 1 to 26 % in energy at no less
  productivity; the monolith at 1 mmol/s and t90 is not dominated. The hypervolume (below 8 MJ/mol) grows from 12.7 to
  13.7 µmol/(kg s) MJ/mol.
- The stop now has an optimum inside the box: 0.70 to 0.83 in the productive half of the front, where the paper
  stops at 0.5 to 0.9, and the upper bound (0.95) only at the low-energy end (11 of the 34 Pareto setups). The first
  campaign stopped at 0.05.
- The monolith now matters, through the sharpness of the front: 18 of the 34 Pareto setups have the narrowest
  channels (0.5 mm) and 22 the thinnest walls (0.1 mm). At 2 mmol/s such a monolith captures 95 % at the loading at
  which the monolith of the paper captures 82 %. Both are bounds of the box, and both rest on the correlations and on
  the width dependence given to the fitted D_L. Exp. 51 runs at 0.49 m/s, above the 0.13 m/s of the experiments;
  exp. 93 does the same at 0.12 m/s.
- The regeneration heat is 79 to 99.5 % of the total energy on the front, and its floor is the heat of a monolith
  that is full at every regeneration, 3.58 MJ/mol: the least energy of the campaign is 3.60 MJ/mol. No operation or
  channel geometry goes below it; more sorbent per kg of monolith (93 wt% is inert), heat recovery, or a lower
  regeneration temperature would.
- The hour of regeneration caps the productivity at 4.8 µmol/(kg s) (a full monolith per hour); the adsorption of the
  most productive cycles lasts 12 to 13 min. A shorter regeneration would move the whole front.

## Open points

- [ ] The regeneration of `campaign_with_regeneration/` is a formula (heat of the whole monolith, one hour). Simulate
      it as a phase (N2 purge at 373 K, the regeneration profiles of Fig. 9 of the paper as the check), so that its
      time and the working capacity follow from the cycle.
- [ ] Sorbent per kg of monolith (coat against substrate, `WashcoatThickness`) as a variable: the heat of the inert
      93 wt% sets the floor of the total energy.
- [ ] The measured pressure drop is that of the rig; a contactor-level energy needs a housing model.
- [ ] The 5.6 % CO2 experiments (Fig. 8b) with the capture as constraint (`capture_target=0.95`); the robot has the
      option, no campaign ran.
