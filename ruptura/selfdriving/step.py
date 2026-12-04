"""A robot for one adsorption step that purifies the light component of a feed on a packed bed, until the first
impurity breaks through: the breakthrough experiments of Marx et al., Adsorption 20 (2014) 493, read as a process step.

A setup sets the temperature T of the feed and the surroundings, the pressure P, the interstitial feed velocity v, and
the column length L. The column keeps the sorbent mass of the base input, D = D_0 (L_0 / L)^(1/2), and its wall
thickness. As in the experiments, the column starts filled with the carrier gas at P, and the feed of the base input
enters at z = 0. The step ends when the mole fraction of an impurity at z = L reaches 1 - purity_target: the product
is what left the column until then. Its purity, free of the carrier gas, is above the target when the product has left
the column mostly after the carrier gas; where the feed is lean in the product it can be below, so that the purity is
a constraint of the search.

The coefficients that Marx et al. give per experiment follow the setup, so that the robot at the conditions of an
experiment has the input of that experiment:

- the mass-transfer coefficients of mass_transfer, linear in T between the given temperatures (their Table 6);
- the bed-to-wall coefficient of their Eq. 3, h_L ~ Re_0^0.32 exp(-6 d_p / D) / D, with Re_0 of the carrier gas that
  fills the column at P and T and the superficial feed velocity, from that of the base input;
- the gas-to-solid coefficient of Wakao, Kaguei, and Funazkri, Nu = 2 + 1.1 Pr^(1/3) Re^0.6 with the properties of the
  feed, from that of the base input.

The analytics read the stream amounts of the one phase of the run, per unit cross-section. With N_P,j what left at
z = L and N_F,j what entered at z = 0, the impurities j being the components of the feed other than the product,

    purity       = N_P,product / (N_P,product + sum_j N_P,j)       (free of the carrier gas)
    recovery     = N_P,product / N_F,product
    productivity = N_P,product / ((1 - eps) rho_p L t_ads)         [mol/(kg s)]

The step has no regeneration: its productivity and recovery are those of the adsorption alone, as the key performance
indicators of the adsorption step of Stampi-Bombelli et al. (monolith), and bound those of a cycle from above.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .robot import SimulationRobot

GAS_CONSTANT = 8.31446261815324  # J/(mol K)

# The setup the optimizer may choose, name: (lower bound, upper bound, scale of the search): the ranges of the
# experiments T1 to T24 of Marx et al. (1e-5 to 3e-5 m3/s in their column), and the lengths of the pressure-swing cycle.
VARIABLES = {
    "temperature": (298.0, 318.0, "linear"),  # K, of the feed and the column surroundings
    "pressure": (1.0e5, 2.0e6, "log"),  # Pa
    "feed_velocity": (0.0274, 0.0824, "log"),  # m/s, interstitial
    "length": (0.6, 3.6, "log"),  # m, at the sorbent mass of the base column, which sets the diameter
}
# Experiment T15 of Marx et al.: 40/30/30 CO2/N2/H2 at 298 K and 10 bar, 1e-5 m3/s.
BASELINE = {"temperature": 298.0, "pressure": 1.0e6, "feed_velocity": 0.027451748447320297, "length": 1.2}


@dataclass
class PurificationStep(SimulationRobot):
    """One adsorption step on the column of a base input until the first impurity breaks through (see the module
    description).

    base_input is a RUPTURA breakthrough or swing-adsorption input with the feed of the step, a carrier gas that fills
    the column at the start, and the energy balance; product names the component that the step purifies, and
    purity_target sets the impurity at the outlet that ends the step. mass_transfer gives, per component, pairs of a
    temperature and its mass-transfer coefficient.
    """

    base_input: Path | str
    product: str = "H2"
    purity_target: float = 0.999
    variables: dict = field(default_factory=lambda: dict(VARIABLES))
    baseline: dict = field(default_factory=lambda: dict(BASELINE))
    mass_transfer: dict = field(default_factory=lambda: {"CO2": [[298.0, 0.11], [318.0, 0.15]]})  # 1/s, 40/30/30 feed
    grid_points: int = 100
    longest_time: float = 8000.0  # s for the base input; that of a setup scales with L / v

    analytics = __name__
    robot_fields = ("product",)

    def result_columns(self):
        """The columns of the lab notebook that the KPIs of an experiment fill."""
        others = [component["Name"] for component in self.base["Components"]
                  if component["Name"] != self.product and component["GasPhaseMolFraction"] > 0.0]
        return ["status", "purity", *[f"product_fraction_{name}" for name in others], "recovery", "productivity",
                "adsorption_time", "gas_deviation", "wall_time"]

    @staticmethod
    def name(index, setup):
        """An explicit directory name: the experiment number and its setup."""
        return (f"exp_{index:03d}_T{setup['temperature']:.0f}K_P{setup['pressure'] / 1e5:.2f}bar"
                f"_vf{setup['feed_velocity']:.4f}ms_L{setup['length']:.2f}m")

    def simulation_input(self, setup):
        """The RUPTURA input of a setup: the base input with the conditions, the column, and the coefficients of the
        setup, as one adsorption phase that ends at the breakthrough of the first impurity."""
        data = json.loads(json.dumps(self.base))
        geometry = data["Geometry"]
        temperature, pressure, velocity, length = (setup[name] for name in self.variables)
        base_diameter = geometry["InternalDiameter"]
        diameter = base_diameter * math.sqrt(data["ColumnLength"] / length)
        wall = geometry["OuterDiameter"] - base_diameter
        particle = geometry["ParticleDiameter"]

        # Reynolds numbers of the base input and of the setup: the gas density scales with P / T, and the molar mass
        # and the viscosity are those of the base input in both.
        flow_ratio = (pressure / temperature * velocity) / (
            data["InletPressure"] / data["InfluxTemperature"] * data["ColumnEntranceVelocity"])
        feed = {component["Name"]: component["GasPhaseMolFraction"] for component in data["Components"]
                if component["GasPhaseMolFraction"] > 0.0}
        molar_mass = sum(fraction * component["MolecularWeight"] for component in data["Components"]
                         if (fraction := feed.get(component["Name"], 0.0))) / sum(feed.values())
        heat_capacity = next(component["GasHeatCapacity"] for component in data["Components"]
                             if component["Name"] == self.product)  # J/(mol K), one value for the gas
        prandtl = heat_capacity / molar_mass * data["DynamicViscosity"] / data["gasThermalConductivity"]
        base_reynolds = (data["InletPressure"] * molar_mass / (GAS_CONSTANT * data["InfluxTemperature"])
                         * data["ColumnEntranceVelocity"] * data["ColumnVoidFraction"] * particle
                         / data["DynamicViscosity"])
        nusselt = [2.0 + 1.1 * prandtl ** (1.0 / 3.0) * reynolds ** 0.6
                   for reynolds in (base_reynolds, base_reynolds * flow_ratio)]
        data["heatTransferGasSolid"] *= nusselt[1] / nusselt[0]
        data["heatTransferGasWall"] *= (flow_ratio ** 0.32 * math.exp(-6.0 * particle * (1.0 / diameter
                                                                                         - 1.0 / base_diameter))
                                        * base_diameter / diameter)

        impurities = []
        for component in data["Components"]:
            if component["Name"] in self.mass_transfer:
                temperatures, coefficients = np.array(self.mass_transfer[component["Name"]]).T
                component["MassTransferCoefficient"] = float(np.interp(temperature, temperatures, coefficients))
            if component["Name"] in feed and component["Name"] != self.product:
                impurities.append({"Metric": "MoleFraction", "End": "ProductEnd", "Component": component["Name"],
                                   "Operator": ">=", "Value": 1.0 - self.purity_target})
        longest = self.longest_time * length / data["ColumnLength"] * data["ColumnEntranceVelocity"] / velocity
        for key in ("SimulationTime", "AutoNumberOfTimeSteps", "NumberOfTimeSteps"):
            data.pop(key, None)
        geometry.update(InternalDiameter=diameter, OuterDiameter=diameter + wall)
        data.update(
            SimulationType="SwingAdsorption",
            Temperature=temperature,
            InfluxTemperature=temperature,
            InletPressure=pressure,
            ColumnEntranceVelocity=velocity,
            ColumnLength=length,
            NumberOfGridPoints=self.grid_points,
            NumberOfCycles=1,
            WriteInterval=1.0e7,
            SwingAdsorptionPhases=[{"Name": "Adsorption", "Duration": longest, "TimeoutPolicy": "Error",
                                    "StopCriterion": {"Any": impurities}}],
        )
        return data

    def scores(self, rows):
        """Objectives (the logarithm of the productivity and the recovery), constraint (nines of the purity, up to 4),
        and its target for the brain. A failed step counts as the worst of the others, at a purity of 0."""
        finished = np.array([row["status"] != "failed" and float(row["productivity"]) > 0.0 for row in rows])
        objectives = np.zeros((len(rows), 2))
        objectives[finished] = [[np.log10(float(row["productivity"])), float(row["recovery"])]
                                for row, done in zip(rows, finished) if done]
        objectives[~finished] = objectives[finished].min(axis=0)
        purity = np.clip([float(row["purity"]) if done else 0.0 for row, done in zip(rows, finished)], 0.0, 1.0)
        return objectives, -np.log10(np.maximum(1.0 - purity, 1.0e-4)), -np.log10(1.0 - self.purity_target)

    def progress(self, rows):
        """A line on the campaign so far: the steps at the purity target, the most productive, and the one of highest
        recovery."""
        finished = [row for row in rows if row["status"] != "failed" and float(row["purity"]) >= self.purity_target]
        fastest = max(finished, key=lambda row: float(row["productivity"]))
        highest = max(finished, key=lambda row: float(row["recovery"]))
        return (f"{len(finished)} at purity >= {self.purity_target}, most productive "
                f"{1e3 * float(fastest['productivity']):.3f} mmol/(kg s) at recovery {float(fastest['recovery']):.3f} "
                f"({fastest['name']}), highest recovery {float(highest['recovery']):.3f} at "
                f"{1e3 * float(highest['productivity']):.3f} mmol/(kg s)")


def key_performance(records, setup, data, robot):
    """The KPIs of the adsorption step of a run (see the module description for the equations).

    The stream amounts of a record are what entered at z = 0, left at z = 0, entered at z = L, and left at z = L in its
    phase, each per component in mol/m^2 of column cross-section.
    """
    names = [component["Name"] for component in data["Components"]]
    product = names.index(robot.product)
    record = records[-1]
    streams = np.reshape(record.stream_amounts, (4, len(names)))
    fed = [k for k, component in enumerate(data["Components"]) if component["GasPhaseMolFraction"] > 0.0]
    out = streams[3]
    total = out[fed].sum() if out[fed].sum() > 0.0 else np.inf  # without a product the purity is 0
    sorbent_mass = (1.0 - data["ColumnVoidFraction"]) * data["ParticleDensity"] * setup["length"]  # kg/m^2
    time = record.end_time - record.start_time
    return {
        "purity": float(out[product] / total),
        **{f"product_fraction_{names[k]}": float(out[k] / total) for k in fed if k != product},
        "recovery": float(out[product] / streams[0][product]),
        "productivity": float(out[product] / (sorbent_mass * time)),  # mol/(kg s)
        "adsorption_time": float(time),
        "gas_deviation": float(record.gas_deviation),
    }
