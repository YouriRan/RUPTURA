"""A robot for the adsorption step of a monolith contactor, after Stampi-Bombelli et al., Ind. Eng. Chem. Res. 63
(2024) 11637: productivity against the energy of the blower.

A setup sets the molar feed flow F, the stop fraction a (the step ends when the adsorbate at the outlet reaches a times
its feed fraction, t_ads = t_a of the breakthrough curve), and the monolith: its length L, the width w_1 of its square
channels, and its wall thickness w_wall. The monolith keeps the sorbent mass m_s and the wall density of the base
input: with the cell width w_2 = w_1 + w_wall and the share phi of the frontal area that the base monolith has outside
its cells,

    eps = w_1^2 / (phi w_2^2),   A = m_s / (rho_wall (1 - eps) L),   N = A / (phi w_2^2),   u = F R T / (P eps A)

with N rounded to a whole number of channels (A and m_s follow from it). Mass transfer and dispersion follow the
correlations of Table 4 of the paper, in its geometry of a round channel of equal cross-section (r = w / sqrt(pi)),
scaled so that the base monolith at the reference flow has the coefficients of its Table 7:

    k_f ~ 4 r_1 / (r_2^2 - r_1^2) D_m Sh / (2 r_1),   Sh = 2.696 (1 + 0.139 (2 r_1 / L) Re Sc)^0.81      (film)
    k_p,wall ~ 24 (D_m / tau) r_1 / ((r_2 - r_1)^2 (5 r_2 + 3 r_1))                                      (wall pores)
    1 / k_g = 1 / k_f + 1 / k_p,wall + 1 / k_p,coat                                                      (gas side)
    1 / k_1 = 1 / k_s + (1 / k_1,base - 1 / k_s) k_g,base / k_g,   1 / k_2 = 1 / k_2,base + 1 / k_1 - 1 / k_1,base
    D_L = p_2 + p_1 u^2 (w_1 / w_1,base)^2

k_p,coat, the pore coefficient of the alumina coat, is what the pore coefficient of Table 7 leaves next to k_p,wall of
the base monolith, and does not change with the monolith. k_1 is the linear-driving-force coefficient of the adsorbate
and k_2 that of its chemisorption site (the surface and the bulk sites of the dual kinetic model). D_L keeps the fitted
p_1 and p_2 of the paper with the width dependence of Taylor dispersion.

The analytics read the stream amounts of the one phase of the run, per unit frontal area. With N_in and N_out the
adsorbate that entered at z = 0 and left at z = L, and n_col = y_in P eps L / (R T) the adsorbate in the gas of the
column (Eqs. 30 to 34 of the paper),

    q_ads        = (N_in - N_out - n_col) / ((1 - eps) rho_wall L)                    [mol/kg]
    productivity = q_ads / t_ads                                                      [mol/(kg s)]
    capture      = q_ads (1 - eps) rho_wall L / N_in                                  [-]
    blower_energy = eps u dP t_ads / (eta_fan q_ads (1 - eps) rho_wall L)             [J/mol]

The pressure drop dP is the one measured over the contactor and its housing (Fig. S3 of the paper), interpolated in the
feed flow on logarithmic axes, plus what the Hagen-Poiseuille drop of the channels, 32 mu u L / w_1^2, changes from
that of the base monolith at the same flow. The measured drop is some thousand times the Hagen-Poiseuille drop, so that
the energy of the blower is that of the test rig; the feed flow stays within the measured range. Without measured
drops (measured_pressure_drop empty), dP is the Hagen-Poiseuille drop of the channels alone.

With a regeneration_temperature the step is one half of a temperature-swing cycle, and the search takes the cycle as
its objective. The regeneration is not simulated: it heats the whole monolith from the adsorption temperature T to
T_reg, desorbs what the step took up, and lasts regeneration_time (Stampi-Bombelli et al. heat to 373 K and find the
monolith regenerated in less than an hour, their Sec. 3.4), without heat recovery:

    regeneration_heat  = c_p (T_reg - T) / q_ads + Q_ads                           [J/mol]
    total_energy       = blower_energy + regeneration_heat                         [J/mol]
    cycle_productivity = q_ads / (t_ads + t_reg)                                   [mol/(kg s)]

with c_p the heat capacity of the monolith per kg and Q_ads the heat of adsorption of the base input. The sensible
heat is paid per cycle, whatever the step took up, so that a step that ends early costs more heat per mole.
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
    "feed_flow": (0.18e-3, 3.0e-3, "log"),  # mol/s, the range of the measured pressure drops
    "stop_fraction": (0.05, 0.95, "linear"),  # [-], outlet over feed fraction of the adsorbate at the end of the step
    "length": (0.05, 0.5, "log"),  # m, at the sorbent mass of the base monolith, which sets the frontal area
    "channel_width": (0.5e-3, 4.0e-3, "log"),  # m
    "wall_thickness": (0.1e-3, 0.8e-3, "log"),  # m
}
# The monolith of Stampi-Bombelli et al. at 2 mmol/s, stopped at 90 % of the breakthrough (t_90).
BASELINE = {"feed_flow": 2.0e-3, "stop_fraction": 0.9, "length": 0.13, "channel_width": 2.0e-3,
            "wall_thickness": 0.4e-3}
# Fig. S3b of Stampi-Bombelli et al.: feed flow in mol/s, pressure drop in Pa.
MEASURED_PRESSURE_DROP = [[0.18e-3, 100.0], [1.0e-3, 1000.0], [2.0e-3, 3200.0], [3.0e-3, 8000.0]]


@dataclass
class MonolithCaptureStep(SimulationRobot):
    """The adsorption step on the monolith of a base input (see the module description).

    base_input is a RUPTURA breakthrough or swing-adsorption input with a Monolith geometry, FixedVelocity, and the
    feed of the step; adsorbate names the component that the monolith captures. capture_target, when given, is the
    share of the fed adsorbate that a step must capture (a constraint of the search). The transport fields are those
    of Tables 4 and 7 of Stampi-Bombelli et al. for the base monolith at reference_flow; measured_pressure_drop
    holds pairs of a feed flow in mol/s and the pressure drop in Pa measured at it, or nothing for the channels alone.
    regeneration_temperature, regeneration_time, and heat_capacity describe the regeneration of a temperature-swing
    cycle, whose productivity and total energy the search then takes as objectives.
    """

    base_input: Path | str
    adsorbate: str = "CO2"
    capture_target: float | None = None
    variables: dict = field(default_factory=lambda: dict(VARIABLES))
    baseline: dict = field(default_factory=lambda: dict(BASELINE))
    grid_points: int = 50
    longest_time: float = 24000.0  # s at reference_flow; the longest step at another flow scales with 1 / flow
    reference_flow: float = 2.0e-3  # mol/s
    film_coefficient: float = 93.0  # 1/s, k_f
    pore_coefficient: float = 237.0  # 1/s, k_p of the wall pores and the coat in series
    solid_coefficient: float = 1.9e4  # 1/s, k_s
    molecular_diffusivity: float = 1.62e-5  # m2/s, D_m
    wall_tortuosity: float = 2.0  # [-], of the mullite wall
    dispersion: tuple = (1.22, 4.0e-4)  # p_1 in s and p_2 in m2/s of D_L = p_1 u^2 + p_2
    fan_efficiency: float = 0.5
    measured_pressure_drop: list = field(default_factory=lambda: [list(pair) for pair in MEASURED_PRESSURE_DROP])
    regeneration_temperature: float | None = None  # K; with it, the objectives are those of the cycle
    regeneration_time: float = 3600.0  # s
    heat_capacity: float = 784.0  # J/(kg K), of the monolith; that of the alumina of Stampi-Bombelli et al.

    analytics = __name__
    robot_fields = ("adsorbate", "fan_efficiency", "measured_pressure_drop", "reference", "regeneration_temperature",
                    "regeneration_time", "heat_capacity")

    def __post_init__(self):
        super().__post_init__()
        # The base monolith: its wall thickness is that of the baseline setup, the rest is in the base input.
        geometry = self.base["Geometry"]
        frontal_area = math.pi * geometry["OuterDiameter"] ** 2 / 4.0
        void_fraction = self.base["ColumnVoidFraction"]
        cell = geometry["InternalChannelDimension"] + self.baseline["wall_thickness"]
        self.reference = {"length": self.base["ColumnLength"], "channel_width": geometry["InternalChannelDimension"],
                          "open_area": void_fraction * frontal_area,
                          "outside_share": frontal_area / (geometry["NumberOfChannels"] * cell ** 2),
                          "sorbent_mass": (1.0 - void_fraction) * self.base["ParticleDensity"] * frontal_area
                          * self.base["ColumnLength"]}

    def result_columns(self):
        """The columns of the lab notebook that the KPIs of an experiment fill."""
        cycle = ["cycle_productivity", "regeneration_heat", "total_energy"] if self.regeneration_temperature else []
        return ["status", "productivity", "blower_energy", *cycle, "capture", "loading", "adsorption_time",
                "pressure_drop", "velocity", "void_fraction", "channels", "sorbent_mass", "mass_transfer_coefficient",
                "wall_time"]

    @staticmethod
    def name(index, setup):
        """An explicit directory name: the experiment number and its setup."""
        return (f"exp_{index:03d}_F{1e3 * setup['feed_flow']:.3f}mmols_stop{setup['stop_fraction']:.2f}"
                f"_L{setup['length']:.3f}m_w{1e3 * setup['channel_width']:.2f}mm"
                f"_wall{1e3 * setup['wall_thickness']:.2f}mm")

    def simulation_input(self, setup):
        """The RUPTURA input of a setup: the base input with the monolith, the flow, and the transport of the setup, as
        one adsorption phase that ends at the stop fraction."""
        data = json.loads(json.dumps(self.base))
        reference = self.reference
        channel, wall, length = setup["channel_width"], setup["wall_thickness"], setup["length"]
        cell_area = reference["outside_share"] * (channel + wall) ** 2  # frontal area per channel
        void_fraction = channel ** 2 / cell_area
        channels = max(1, round(reference["sorbent_mass"] / (
            data["ParticleDensity"] * (1.0 - void_fraction) * length * cell_area)))
        frontal_area = channels * cell_area
        molar_volume = GAS_CONSTANT * data["Temperature"] / data["InletPressure"]
        velocity = setup["feed_flow"] * molar_volume / (void_fraction * frontal_area)

        # The film and wall-pore coefficients of the correlations for the base monolith at the reference flow and
        # for this monolith, in that order; the film coefficient is scaled to the given one of the base monolith.
        widths = np.array([reference["channel_width"], channel])
        inner = widths / math.sqrt(math.pi)
        outer = (widths + np.array([self.baseline["wall_thickness"], wall])) / math.sqrt(math.pi)
        velocities = np.array([self.reference_flow * molar_volume / reference["open_area"], velocity])
        lengths = np.array([reference["length"], length])
        sherwood = 2.696 * (1.0 + 0.139 * 2.0 * inner / lengths
                            * velocities * 2.0 * inner / self.molecular_diffusivity) ** 0.81  # Re Sc = u d / D_m
        film = 4.0 * inner / (outer ** 2 - inner ** 2) * self.molecular_diffusivity * sherwood / (2.0 * inner)
        film *= self.film_coefficient / film[0]
        wall_pores = 24.0 * self.molecular_diffusivity / self.wall_tortuosity * inner / (
            (outer - inner) ** 2 * (5.0 * outer + 3.0 * inner))
        coat = 1.0 / (1.0 / self.pore_coefficient - 1.0 / wall_pores[0])
        base_gas, gas = 1.0 / (1.0 / film + 1.0 / wall_pores + 1.0 / coat)
        adsorbate = next(component for component in data["Components"] if component["Name"] == self.adsorbate)
        base_coefficient = adsorbate["MassTransferCoefficient"]
        coefficient = 1.0 / (1.0 / self.solid_coefficient
                             + (1.0 / base_coefficient - 1.0 / self.solid_coefficient) * base_gas / gas)
        adsorbate["MassTransferCoefficient"] = coefficient
        for site in adsorbate.get("ChemisorptionSites", []):
            parameters = site["RateEquationParameters"]
            parameters["MassTransferCoefficient"] = 1.0 / (
                1.0 / parameters["MassTransferCoefficient"] + 1.0 / coefficient - 1.0 / base_coefficient)
        adsorbate["AxialDispersionCoefficient"] = (
            self.dispersion[1] + self.dispersion[0] * velocity ** 2 * (channel / reference["channel_width"]) ** 2)

        for key in ("SimulationTime", "AutoNumberOfTimeSteps", "NumberOfTimeSteps"):
            data.pop(key, None)
        data["Geometry"].update(InternalChannelDimension=channel, NumberOfChannels=channels,
                                OuterDiameter=math.sqrt(4.0 * frontal_area / math.pi))
        data.update(
            SimulationType="SwingAdsorption",
            ColumnVoidFraction=void_fraction,
            ColumnEntranceVelocity=velocity,
            ColumnLength=length,
            NumberOfGridPoints=self.grid_points,
            NumberOfCycles=1,
            WriteInterval=1.0e7,
            SwingAdsorptionPhases=[{
                "Name": "Adsorption", "Duration": self.longest_time * self.reference_flow / setup["feed_flow"],
                "TimeoutPolicy": "Error",
                "StopCriterion": {"Metric": "MoleFraction", "End": "ProductEnd", "Component": self.adsorbate,
                                  "Operator": ">=", "Value": setup["stop_fraction"] * adsorbate["GasPhaseMolFraction"]},
            }],
        )
        return data

    def scores(self, rows):
        """Objectives (the logarithms of the productivity and of one over the energy; those of the cycle with a
        regeneration_temperature, else those of the step) and, with a capture_target, the capture as the constraint.
        A failed step counts as the worst of the others."""
        gain, cost = (("cycle_productivity", "total_energy") if self.regeneration_temperature
                      else ("productivity", "blower_energy"))
        finished = np.array([row["status"] != "failed" and float(row["productivity"]) > 0.0 for row in rows])
        objectives = np.zeros((len(rows), 2))
        objectives[finished] = [[np.log10(float(row[gain])), -np.log10(float(row[cost]))]
                                for row, done in zip(rows, finished) if done]
        objectives[~finished] = objectives[finished].min(axis=0)
        if self.capture_target is None:
            return objectives, None, None
        capture = np.array([float(row["capture"]) if done else 0.0 for row, done in zip(rows, finished)])
        return objectives, capture, self.capture_target

    def progress(self, rows):
        """A line on the campaign so far: the finished steps, the most productive, and the one of least energy."""
        gain, cost = (("cycle_productivity", "total_energy") if self.regeneration_temperature
                      else ("productivity", "blower_energy"))
        finished = [row for row in rows if row["status"] != "failed" and float(row["productivity"]) > 0.0
                    and (self.capture_target is None or float(row["capture"]) >= self.capture_target)]
        fastest = max(finished, key=lambda row: float(row[gain]))
        leanest = min(finished, key=lambda row: float(row[cost]))
        return (f"{len(finished)} finished, most productive {1e6 * float(fastest[gain]):.2f} umol/(kg s) at "
                f"{1e-6 * float(fastest[cost]):.3f} MJ/mol ({fastest['name']}), least energy "
                f"{1e-6 * float(leanest[cost]):.4f} MJ/mol at {1e6 * float(leanest[gain]):.2f} umol/(kg s)")


def key_performance(records, setup, data, robot):
    """The KPIs of the adsorption step of a run (see the module description for the equations).

    The stream amounts of a record are what entered at z = 0, left at z = 0, entered at z = L, and left at z = L in its
    phase, each per component in mol/m^2 of frontal area.
    """
    names = [component["Name"] for component in data["Components"]]
    adsorbate = names.index(robot.adsorbate)
    record = records[-1]
    streams = np.reshape(record.stream_amounts, (4, len(names)))
    void_fraction, length, velocity = data["ColumnVoidFraction"], data["ColumnLength"], data["ColumnEntranceVelocity"]
    channel = data["Geometry"]["InternalChannelDimension"]
    sorbent_mass = (1.0 - void_fraction) * data["ParticleDensity"] * length  # kg/m^2
    feed_fraction = data["Components"][adsorbate]["GasPhaseMolFraction"]
    in_gas = feed_fraction * data["InletPressure"] * void_fraction * length / (GAS_CONSTANT * data["Temperature"])
    captured = streams[0][adsorbate] - streams[3][adsorbate] - in_gas  # mol/m^2
    time = record.end_time - record.start_time

    # The Hagen-Poiseuille drop of the channels and, with measured drops, the measured drop of the base monolith and
    # its housing at this flow with the channels of this monolith.
    pressure_drop = 32.0 * data["DynamicViscosity"] * velocity * length / channel ** 2
    if robot.measured_pressure_drop:
        flows, drops = np.log(np.array(robot.measured_pressure_drop)).T
        reference = robot.reference
        base_velocity = setup["feed_flow"] * GAS_CONSTANT * data["Temperature"] / (
            data["InletPressure"] * reference["open_area"])
        pressure_drop += float(np.exp(np.interp(np.log(setup["feed_flow"]), flows, drops))) - (
            32.0 * data["DynamicViscosity"] * base_velocity * reference["length"] / reference["channel_width"] ** 2)
    frontal_area = math.pi * data["Geometry"]["OuterDiameter"] ** 2 / 4.0
    blower_energy = void_fraction * velocity * pressure_drop * time / (robot.fan_efficiency * captured)  # J/mol
    cycle = {}
    if getattr(robot, "regeneration_temperature", None):
        # The sensible heat of the monolith per mole that the step took up, and the heat of adsorption.
        heat = (robot.heat_capacity * (robot.regeneration_temperature - data["Temperature"]) * sorbent_mass / captured
                + data["Components"][adsorbate]["HeatOfAdsorption"])
        cycle = {"cycle_productivity": float(captured / (sorbent_mass * (time + robot.regeneration_time))),
                 "regeneration_heat": float(heat), "total_energy": float(blower_energy + heat)}
    return {
        "productivity": float(captured / (sorbent_mass * time)),  # mol/(kg s)
        "blower_energy": float(blower_energy),
        **cycle,
        "capture": float(captured / streams[0][adsorbate]),
        "loading": float(captured / sorbent_mass),  # mol/kg
        "adsorption_time": float(time),
        "pressure_drop": float(pressure_drop),
        "velocity": float(velocity),
        "void_fraction": float(void_fraction),
        "channels": int(data["Geometry"]["NumberOfChannels"]),
        "sorbent_mass": float(sorbent_mass * frontal_area),  # kg
        "mass_transfer_coefficient": float(data["Components"][adsorbate]["MassTransferCoefficient"]),
    }
