"""What the robots of the self-driving laboratory share: the search space, the experiment directory, and its run.

A robot is a dataclass on a base input with

- variables, name: (lower bound, upper bound, "linear" or "log"), and a baseline setup, in SI units;
- simulation_input(setup), the RUPTURA swing-adsorption input of a setup, name(index, setup), the directory name of an
  experiment, and result_columns(), the KPIs that fill the lab notebook;
- scores(rows), what the brain optimizes: two objectives to maximize and, where the robot has one, a constraint with
  its target; progress(rows), a line on the campaign so far;
- analytics, the module whose key_performance(records, setup, data, robot) turns the phase records of a run into KPIs,
  and robot_fields, the fields that it needs (robot.json of an experiment).

psa.PressureSwingCycle, step.PurificationStep, monolith.MonolithCaptureStep, and reactor.SorptionEnhancedReactionCycle
are such robots.
"""

from __future__ import annotations

import importlib
import json
import os
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from ..webapp.config import canonicalize


class SimulationRobot:
    """The search space on the unit cube and the experiment directory of a robot (see the module description)."""

    analytics = "ruptura.selfdriving.psa"
    robot_fields = ()

    def __post_init__(self):
        self.base_input = Path(self.base_input)
        self.base = canonicalize(json.loads(self.base_input.read_text(encoding="utf-8")))  # keys in any case
        self.logarithmic = np.array([bounds[2] == "log" for bounds in self.variables.values()])
        lower = np.array([bounds[0] for bounds in self.variables.values()])
        upper = np.array([bounds[1] for bounds in self.variables.values()])
        self.low = np.where(self.logarithmic, np.log(np.where(self.logarithmic, lower, 1.0)), lower)
        self.high = np.where(self.logarithmic, np.log(upper), upper)

    def to_unit(self, setups):
        """Points on the unit cube of the optimizer from setups (dicts or rows with the variables), the logarithmic
        variables on a log scale."""
        values = np.array([[float(setup[name]) for name in self.variables] for setup in setups])
        values[:, self.logarithmic] = np.log(values[:, self.logarithmic])
        return (values - self.low) / (self.high - self.low)

    def from_unit(self, points):
        """Setups (dicts in SI units) from points on the unit cube."""
        values = self.low + np.atleast_2d(points) * (self.high - self.low)
        values[:, self.logarithmic] = np.exp(values[:, self.logarithmic])
        return [dict(zip(self.variables, map(float, row))) for row in values]

    def write(self, directory, setup):
        """Writes one experiment: its setup, its input, and what its process needs to run it (robot.json)."""
        directory = Path(directory)
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "setup.json").write_text(json.dumps(setup, indent=2) + "\n", encoding="utf-8")
        (directory / "simulation.json").write_text(json.dumps(self.simulation_input(setup), indent=2) + "\n",
                                                   encoding="utf-8")
        robot = {"analytics": self.analytics, **{name: getattr(self, name) for name in self.robot_fields}}
        (directory / "robot.json").write_text(json.dumps(robot, indent=2) + "\n", encoding="utf-8")


def run_experiment(directory):
    """Runs the experiment of a directory through the Python interface and writes its KPIs to kpis.json.

    The KPIs are those of key_performance of the analytics module that robot.json names. cycles.data of a run to the
    cyclic steady state holds, for its last cycle, the changes from the cycle before, which that state is measured by.
    A failed integration is a result of the experiment.
    """
    import ruptura

    directory = Path(directory).resolve()
    start = time.perf_counter()
    setup = json.loads((directory / "setup.json").read_text(encoding="utf-8"))
    data = json.loads((directory / "simulation.json").read_text(encoding="utf-8"))
    robot = json.loads((directory / "robot.json").read_text(encoding="utf-8"))
    analytics = importlib.import_module(robot.pop("analytics", "ruptura.selfdriving.psa"))
    kpis = {"status": "failed"}
    working_directory = Path.cwd()
    try:
        os.chdir(directory)  # RUPTURA writes its output next to the input
        simulation = ruptura.load_simulation("simulation.json")
        simulation.run()
        kpis = analytics.key_performance(simulation.phase_records, setup, data, SimpleNamespace(**robot))
        kpis["status"] = "finished"
        if "CyclicSteadyState" in data:
            last = np.loadtxt("cycles.data", ndmin=2)[-1]  # cycle, time, change of state, amounts, streams, mass balance
            kpis["cycle_amount_change"] = float(last[3])
            kpis["cyclic_steady_state_change"] = float(last[2:5].max())
            kpis["cycles"] = int(last[0])
            converged = kpis["cyclic_steady_state_change"] <= data["CyclicSteadyState"]["Tolerance"]
            kpis["status"] = "converged" if converged else "not_converged"
    except Exception as error:
        kpis = {"status": "failed", "error": str(error)}
    finally:
        os.chdir(working_directory)
    kpis["wall_time"] = time.perf_counter() - start
    (directory / "kpis.json").write_text(json.dumps(kpis, indent=2) + "\n", encoding="utf-8")
    return kpis
