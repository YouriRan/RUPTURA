"""A robot for a sorption-enhanced reaction cycle in a packed bed of catalyst and sorbent, after the sorption-enhanced
water-gas shift of Stadler et al., Front. Chem. Eng. 4 (2022) 1000064: hydrogen productivity against purge gas.

The bed of the base input has a catalyst zone and a sorbent zone (ColumnSections), a reaction in the catalyst zone, and
two phases: a reactive adsorption at high pressure, in which the feed reacts and the sorbent takes up the by-product,
and a regeneration with purge gas at low pressure. A setup sets the interstitial feed velocity v_F, the purge-to-feed
ratio G (mol of purge gas per mol of feed and unit time), the regeneration time t_reg, the bed length L, and the
catalyst fraction w_cat of the solids of the catalyst zone. The cycle is that of one reaction chamber in single-stage
operation (modes M2 and M4 of Stadler et al.):

1. reactive adsorption: the feed of the base input enters at z = 0 at v_F until the mole fraction of the by-product
   at z = L reaches by_product_limit, at least for flush residence times L / v_F, in which the feed displaces the gas
   that the regeneration left, and at most for longest_adsorption;
2. regeneration: the purge gas of the base input enters at z = 0 for t_reg, G times the molar flow of the feed. The
   bed vents at the regeneration pressure P_L of the base input: the purge gas enters at P_in, which is P_L plus the
   Ergun pressure drop of its flow, with v_P = G v_F P_H / P_in. Both terms of the Ergun equation fall as 1 / P_in at
   a given molar flow, so that P_in (P_in - P_L) = a + b with a = 150 mu (1 - eps)^2 / (eps^3 d_p^2) u_L L and
   b = 1.75 (1 - eps) / (eps^3 d_p) (M / (R T)) u_L^2 L, where u_L = eps G v_F P_H is the superficial velocity times
   the pressure. RUPTURA takes the pressure of a phase at the inlet and lowers it along the bed by the Ergun drop;
   with the purge gas at P_L at the inlet, a fast purge would regenerate the end of the bed below P_L.

The bed keeps the mass of solids of the base input, so that its cross-section is A_0 L_0 / L, and the share of its
length that the catalyst zone takes. The catalyst takes the place of sorbent: the rate coefficient of the reaction
scales with w_cat, and the sorbent of the catalyst zone with 1 - w_cat. The axial dispersion coefficients keep their
molecular part and follow the feed velocity, D_ax,i = D_ax,i,0 + eps (v_F - v_F,0) d_p / 2 (Eq. 12 of the paper).

The analytics read the stream amounts of the phase records of the last cycle, per unit cross-section. With N_j what
left at z = L in the reactive adsorption (the product gas), N_F what entered at z = 0 in it, and N_purge the purge gas
that entered in the regeneration,

    productivity     = N_product / (rho_b L t_cycle)                             [mol/(kg s)]
    product_per_purge = N_product / N_purge                                      [-]
    yield            = N_product / N_F,reactant                                  [-]
    by_product_fraction = N_by-product / sum of N_j without the condensable      [-]

with rho_b L the solids (sorbent and catalyst) per unit cross-section, and the condensable (steam) left out of the
product gas. The number of chambers that makes the product continuously is t_cycle / t_ads. A run ends at its cyclic
steady state (CyclicSteadyState of the input) or after maximum_cycles.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .robot import SimulationRobot

GAS_CONSTANT = 8.31446261815324  # J/(mol K)

# The setup the optimizer may choose, name: (lower bound, upper bound, scale of the search).
VARIABLES = {
    "feed_velocity": (0.0126, 0.15, "log"),  # m/s, interstitial; Stadler et al. vary it from 0.0126 to 0.076 m/s
    "purge_to_feed": (0.1, 2.0, "log"),  # [-], purge gas over feed in mol per unit time
    "regeneration_time": (20.0, 1500.0, "log"),  # s
    "length": (0.1, 0.9, "log"),  # m, at the mass of solids of the base bed, which sets the cross-section
    "catalyst_fraction": (0.02, 0.2, "log"),  # [-], of the solids of the catalyst zone
}
# The base case of the pilot plant of Stadler et al. (Table 2) on one slit, with the regeneration time that is five
# times the adsorption time of its cyclic steady state (37.95 s): six chambers, of which one adsorbs.
BASELINE = {"feed_velocity": 0.05053711116259379, "purge_to_feed": 0.5, "regeneration_time": 189.8, "length": 0.3,
            "catalyst_fraction": 0.05}


@dataclass
class SorptionEnhancedReactionCycle(SimulationRobot):
    """A reactive adsorption and a regeneration on the bed of a base input (see the module description).

    base_input is a RUPTURA swing-adsorption input with FixedVelocity, a catalyst zone and a sorbent zone, a reaction
    in the catalyst zone, and the phases Adsorption and Regeneration; product, reactant, by_product, and condensable
    name its components (H2, CO, CO2, and H2O for the water-gas shift), and base_catalyst_fraction is the catalyst
    fraction of its catalyst zone.
    """

    base_input: Path | str
    product: str = "H2"
    reactant: str = "CO"
    by_product: str = "CO2"
    condensable: str = "H2O"
    by_product_limit: float = 0.05  # mole fraction at the outlet that ends the reactive adsorption
    base_catalyst_fraction: float = 0.05
    variables: dict = field(default_factory=lambda: dict(VARIABLES))
    baseline: dict = field(default_factory=lambda: dict(BASELINE))
    flush: float = 1.0  # residence times L / v_F before the outlet can end the reactive adsorption
    longest_adsorption: float = 3600.0  # s
    maximum_cycles: int = 30
    cyclic_steady_state_tolerance: float = 2.0e-3
    absolute_tolerance_concentration: float = 1.0e-2  # mol/m3
    absolute_tolerance_loading: float = 1.0e-5  # mol/kg

    analytics = __name__
    robot_fields = ("product", "reactant", "by_product", "condensable")

    def result_columns(self):
        """The columns of the lab notebook that the KPIs of an experiment fill."""
        return ["status", "productivity", "product_per_purge", "yield", "by_product_fraction", "reactant_fraction",
                "working_capacity", "loading_at_end", "adsorption_time", "cycle_time", "chambers",
                "purge_inlet_pressure", "purge_outlet_pressure", "product_pressure",
                "cycle_amount_change", "cyclic_steady_state_change", "cycles", "wall_time"]

    @staticmethod
    def name(index, setup):
        """An explicit directory name: the experiment number and its setup."""
        return (f"exp_{index:03d}_vf{setup['feed_velocity']:.4f}ms_PF{setup['purge_to_feed']:.3f}"
                f"_treg{setup['regeneration_time']:.0f}s_L{setup['length']:.3f}m"
                f"_wcat{setup['catalyst_fraction']:.3f}")

    def simulation_input(self, setup):
        """The RUPTURA input of a setup: the base input with the bed, the flows, and the catalyst of the setup."""
        data = json.loads(json.dumps(self.base))
        velocity, length = setup["feed_velocity"], setup["length"]
        stretch = length / data["ColumnLength"]
        catalyst = setup["catalyst_fraction"] / self.base_catalyst_fraction
        adsorption, regeneration = data["SwingAdsorptionPhases"]

        for component in data["Components"]:
            if "AxialDispersionCoefficient" in component:
                component["AxialDispersionCoefficient"] += (
                    data["ColumnVoidFraction"] * (velocity - data["ColumnEntranceVelocity"])
                    * data["ParticleDiameter"] / 2.0)
        zone = next(section["Adsorbent"] for section in data["ColumnSections"] if "Adsorbent" in section)
        for adsorbent in data["Adsorbents"]:
            if adsorbent["Name"] == zone:
                adsorbent["ParticleDensity"] *= (1.0 - setup["catalyst_fraction"]) / (1.0 - self.base_catalyst_fraction)
        for reaction in data["Reactions"]:
            reaction["Kinetics"]["ForwardRateCoefficient"]["Value"] *= catalyst
        for section in data["ColumnSections"]:
            if "Length" in section:
                section["Length"] *= stretch
        data["Geometry"]["InternalDiameter"] /= math.sqrt(stretch)

        adsorption.update(
            ColumnEntranceVelocity=velocity,
            Duration=self.longest_adsorption,
            MinimumDuration=self.flush * length / velocity,
            StopCriterion={"Metric": "MoleFraction", "End": "ProductEnd", "Component": self.by_product,
                           "Operator": ">=", "Value": self.by_product_limit},
        )
        # The inlet pressure of the purge gas whose Ergun pressure drop leaves the regeneration pressure at z = L.
        void, particle = data["ColumnVoidFraction"], data["ParticleDiameter"]
        flow = void * setup["purge_to_feed"] * velocity * adsorption["InletPressure"]  # superficial velocity x pressure
        molar_mass = sum(regeneration["GasPhaseMolFractions"].get(component["Name"], 0.0) * component["MolecularWeight"]
                         for component in data["Components"])
        drop = (150.0 * data["DynamicViscosity"] * (1.0 - void) ** 2 / (void ** 3 * particle ** 2) * flow
                + 1.75 * (1.0 - void) / (void ** 3 * particle) * molar_mass / (GAS_CONSTANT * data["Temperature"])
                * flow ** 2) * length
        purge_pressure = 0.5 * (regeneration["InletPressure"]
                                + math.sqrt(regeneration["InletPressure"] ** 2 + 4.0 * drop))
        regeneration.update(
            InletPressure=purge_pressure,
            ColumnEntranceVelocity=flow / (void * purge_pressure),
            Duration=setup["regeneration_time"],
        )
        data.update(
            ColumnEntranceVelocity=velocity,
            ColumnLength=length,
            NumberOfCycles=self.maximum_cycles,
            CyclicSteadyState={"Tolerance": self.cyclic_steady_state_tolerance},
            WriteInterval=1.0e7,
        )
        integrator = data["BreakthroughIntegrator"]
        data[f"{integrator}AbsoluteToleranceConcentration"] = self.absolute_tolerance_concentration
        data[f"{integrator}AbsoluteToleranceLoading"] = self.absolute_tolerance_loading
        return data

    def scores(self, rows):
        """Objectives (the logarithms of the productivity and of the product per purge gas), constraint (what the
        by-product in the product gas leaves of its limit), and its target, 0. A failed run and one without a
        product count as the worst of the others, with a product gas of by-product alone."""
        finished = np.array([row["status"] != "failed" and float(row["productivity"]) > 0.0 for row in rows])
        objectives = np.zeros((len(rows), 2))
        objectives[finished] = [[np.log10(float(row["productivity"])), np.log10(float(row["product_per_purge"]))]
                                for row, done in zip(rows, finished) if done]
        objectives[~finished] = objectives[finished].min(axis=0)
        margin = np.array([self.by_product_limit - (float(row["by_product_fraction"]) if done else 1.0)
                           for row, done in zip(rows, finished)])
        return objectives, margin, 0.0

    def progress(self, rows):
        """A line on the campaign so far: the cycles within the limit of the by-product, the most productive, and the
        one with the most product per purge gas."""
        feasible = [row for row in rows if row["status"] != "failed" and float(row["productivity"]) > 0.0
                    and float(row["by_product_fraction"]) <= self.by_product_limit]
        fastest = max(feasible, key=lambda row: float(row["productivity"]))
        leanest = max(feasible, key=lambda row: float(row["product_per_purge"]))
        return (f"{len(feasible)} with {self.by_product} <= {self.by_product_limit}, most productive "
                f"{1e3 * float(fastest['productivity']):.3f} mmol/(kg s) at {float(fastest['product_per_purge']):.2f} "
                f"{self.product} per purge ({fastest['name']}), most {self.product} per purge "
                f"{float(leanest['product_per_purge']):.2f} at {1e3 * float(leanest['productivity']):.3f} mmol/(kg s)")


def key_performance(records, setup, data, robot):
    """The KPIs of the last cycle of a run (see the module description for the equations).

    The stream amounts of a record are what entered at z = 0, left at z = 0, entered at z = L, and left at z = L in its
    phase, each per component in mol/m^2 of cross-section; its adsorbed amounts are per component in mol/m^2.
    """
    names = [component["Name"] for component in data["Components"]]
    product, reactant, by_product = (names.index(name) for name in (robot.product, robot.reactant, robot.by_product))
    adsorption, regeneration = records[-2:]
    fed, out = np.reshape(adsorption.stream_amounts, (4, len(names)))[[0, 3]]
    purge = np.reshape(regeneration.stream_amounts, (4, len(names)))[0].sum()
    dry = out.sum() - out[names.index(robot.condensable)]
    dry = dry if dry > 0.0 else np.inf  # without a product gas the fractions are 0
    # The solids per unit cross-section: sorbent and catalyst fill the bed at the bulk density of the sorbent zone.
    densities = {adsorbent["Name"]: (1.0 - adsorbent["ColumnVoidFraction"]) * adsorbent["ParticleDensity"]
                 for adsorbent in data["Adsorbents"]}
    sections = [section for section in data["ColumnSections"] if "Adsorbent" in section]
    solids = max(densities.values()) * setup["length"]  # kg/m^2
    sorbent = sum(densities[section["Adsorbent"]] * section["Length"] for section in sections)  # kg/m^2
    adsorption_time = adsorption.end_time - adsorption.start_time
    cycle_time = regeneration.end_time - adsorption.start_time
    return {
        "productivity": float(out[product] / (solids * cycle_time)),  # mol/(kg s)
        "product_per_purge": float(out[product] / purge),
        "yield": float(out[product] / fed[reactant]) if fed[reactant] > 0.0 else 0.0,
        "by_product_fraction": float(out[by_product] / dry),
        "reactant_fraction": float(out[reactant] / dry),
        "working_capacity": float((adsorption.adsorbed_at_end[by_product] - adsorption.adsorbed_at_start[by_product])
                                  / sorbent),  # mol/kg
        "loading_at_end": float(adsorption.adsorbed_at_end[by_product] / sorbent),  # mol/kg
        "adsorption_time": float(adsorption_time),
        "cycle_time": float(cycle_time),
        "chambers": float(cycle_time / adsorption_time) if adsorption_time > 0.0 else 0.0,
        "purge_inlet_pressure": float(regeneration.pressure_at_zero),  # Pa, at the end of the phase
        "purge_outlet_pressure": float(regeneration.pressure_at_length),
        "product_pressure": float(adsorption.pressure_at_length),
    }
