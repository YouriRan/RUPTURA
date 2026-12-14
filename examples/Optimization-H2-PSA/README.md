# Optimization of the H2 PSA cycle on activated carbon

The Skarstrom cycle of `examples/PSA-H2-activated-carbon`, with five of its parameters marked to optimize and an
`Optimization` that searches them for the cycles with the highest H2 productivity and recovery at a purity of at least
99.9 % and a recovery of at least 0, so that every cycle makes more H2 than its purge takes. `ruptura` in this directory runs the campaign: 16 start experiments and 15 batches of eight, eight at a time.

| Variable (`Name`) | Where | Bounds | Scale |
| --- | --- | --- | --- |
| `Temperature` | `Temperature` and `InfluxTemperature` | 288 to 318 K | linear |
| `HighPressure` | `InletPressure` of Pressurization and Adsorption | 5 to 20 bar | logarithmic |
| `FeedVelocity` | `ColumnEntranceVelocity` of Adsorption | 0.01 to 0.1 m/s | logarithmic |
| `AdsorptionTime` | `Duration` of Adsorption and Purge | 15 to 300 s | logarithmic |
| `PurgeVelocity` | `ColumnEntranceVelocity` of Purge | 0.02 to 0.5 m/s | logarithmic |

The purge takes its gas from the product of the adsorption (`"GasPhaseMolFractions": "Adsorption"`), every experiment
runs to its cyclic steady state (`CyclicSteadyState`, at most 60 cycles), and the output files hold the outlet only
(`WriteOutletOnly`).

`experiments.csv` is the lab notebook: one row per experiment with its setup, its status (`converged`,
`not_converged`, or `failed`), and its purity, recovery, productivity [mol/(kg s)], heat, and work [J/mol]. Each
experiment has its input in `round_<r>/experiment_<n>/simulation.json` and runs there by itself. The run ends with the
Pareto front; from Python:

```python
import ruptura

optimization = ruptura.load_simulation("simulation.json")
optimization.run()  # continues experiments.csv after an interruption
for experiment, optimal in zip(optimization.experiments, optimization.front()):
    if optimal:
        print(dict(zip(optimization.variables, experiment.setup)), experiment.performance)
```

A run of 2026-12-07 took 3 minutes on eight workers: all 136 experiments reached their cyclic steady state, 80 met both
constraints, and the five Pareto-optimal cycles recover 0.34 to 0.40 of the H2 at 0.56 to 1.39 mmol/(kg s), against
0.17 at 0.60 mmol/(kg s) for the `Value`s; all five are at the lowest temperature. `analysis.ipynb`, which the run writes,
shows the lab notebook, the Pareto front, the progress of the campaign, and the Pareto setups between their bounds.

Without the `Optimization` key, the input runs once, at the `Value` of each marked parameter.
