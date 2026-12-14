"""A self-driving laboratory on a computer: closed-loop optimization of adsorption cycles with RUPTURA.

As in an autonomous laboratory, a robot runs the experiments, inline analytics measure them, and a brain chooses the
next batch from all results so far:

- psa.PressureSwingCycle is the robot and the analytics: a five-step pressure-swing cycle with product backfill on the
  column of a base input, run through ruptura.load_simulation(...).run() until the cyclic steady state, with purity,
  recovery, and productivity from SwingAdsorption.phase_records; psa.TwoBedPressureSwingCycle runs it on two columns
  with valves, a product tank, and pressure equalization, and psa.LayeredTwoBedPressureSwingCycle on columns of two
  adsorbents, with the share of each as a variable;
- optimizer.propose_batch is the brain, that of the core: Gaussian processes, the expected improvement of the
  hypervolume times the probability of feasibility, and batches by Kriging believer;
- campaign.Campaign closes the loop, runs the experiments of a batch in parallel processes, and keeps the lab notebook.

A robot declares what the brain optimizes: two objectives and, where it has one, a constraint (robot.SimulationRobot).
Three more robots take a process of a paper as their base case:

- step.PurificationStep, one adsorption step that purifies the light component until the first impurity breaks
  through (the breakthrough experiments of Marx et al., 2014): productivity and recovery at a purity;
- monolith.MonolithCaptureStep, the adsorption step of a monolith contactor (Stampi-Bombelli et al., 2024):
  productivity against the energy of the blower, over the flow, the stop, and the monolith;
- reactor.SorptionEnhancedReactionCycle, a reactive adsorption and a regeneration on a bed of catalyst and sorbent
  (the sorption-enhanced water-gas shift of Stadler et al., 2022): productivity against the purge gas.

    from ruptura.selfdriving import Campaign, PressureSwingCycle

    cycle = PressureSwingCycle("simulation.json", product="H2", purity_target=0.999)
    campaign = Campaign(cycle, "campaign", rounds=15, batch_size=8, workers=8)
    rows = campaign.run()

An input whose parameters are marked with Optimize runs such a campaign without a robot (Optimization of the core,
ruptura.load_simulation); the robots are for setups whose parameters depend on each other.

Needs scipy (pip install "ruptura[selfdriving]").
"""

from .campaign import Campaign
from .monolith import MonolithCaptureStep
from .optimizer import hypervolume, pareto_front, propose_batch
from .psa import (BASELINE, LAYERED_BASELINE, LAYERED_VARIABLES, TWO_BED_BASELINE, TWO_BED_VARIABLES, VARIABLES,
                  LayeredTwoBedPressureSwingCycle, PressureSwingCycle, TwoBedPressureSwingCycle, key_performance)
from .reactor import SorptionEnhancedReactionCycle
from .robot import SimulationRobot, run_experiment
from .step import PurificationStep

__all__ = ["BASELINE", "Campaign", "LAYERED_BASELINE", "LAYERED_VARIABLES",
           "LayeredTwoBedPressureSwingCycle", "MonolithCaptureStep", "PressureSwingCycle", "PurificationStep",
           "SimulationRobot", "SorptionEnhancedReactionCycle", "TWO_BED_BASELINE", "TWO_BED_VARIABLES",
           "TwoBedPressureSwingCycle", "VARIABLES", "hypervolume", "key_performance", "pareto_front", "propose_batch",
           "run_experiment"]
