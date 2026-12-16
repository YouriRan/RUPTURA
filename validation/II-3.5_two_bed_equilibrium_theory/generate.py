#!/usr/bin/env python3
"""Generate the two-bed cycle of Part II, Fig. 1, in the limit of equilibrium theory.

The cycle is that of the two-bed campaign of Part III (ruptura.selfdriving.psa.TwoBedPressureSwingCycle): feed
pressurization of one bed while the other blows down counter-currently, adsorption with the product going to a tank at
P_H and, through a check valve, as purge to the other bed at P_L, and a pressure equalization from product end to product
end that stops when the receiving bed has risen by a share e of P_H - P_L. Without the equalization (e = 0) it is the
Skarstrom cycle.

The mixture is a trace adsorbate A (mole fraction 1e-3) in a light gas B, both on linear (Henry) isotherms, at one
temperature, with fast mass transfer and no axial dispersion. In this limit the bed follows the equilibrium theory
derived in README.md: every phase moves the characteristics of A by a closed form in the pressures, and analysis.ipynb
compares the profiles of A at the ends of the phases, the amounts of every phase, the purity, and the recovery with it.

Four studies, all at cyclic steady state:

- profiles: the phase list rotated so that the run ends after each phase of a bed (the final state is the output);
- grid: 50 to 400 cells;
- purge: the purge valve from 0.6 to 1.5 times the minimum purge of the theory;
- trace: the reference runs again with a tenth of the feed mole fraction of A, which shrinks the terms of order y_F
  that the theory leaves out.

    python generate.py            # write simulations/ and simulations/index.json
    python generate.py --clean    # delete simulations/ first, including any output

All quantities are SI: Pa, K, s, m, mol/kg.
"""

from __future__ import annotations

import argparse
import json
import math
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SIMULATION_DIR = ROOT / "simulations"

GAS_CONSTANT = 8.314462618  # J/(mol K)
TEMPERATURE = 298.15  # K
HIGH_PRESSURE = 5.0e5  # Pa, adsorption and tank
LOW_PRESSURE = 1.0e5  # Pa, blowdown and purge
LENGTH = 1.0  # m
INTERNAL_DIAMETER = 0.025  # m
OUTER_DIAMETER = 0.04  # m
VOID_FRACTION = 0.4
PARTICLE_DENSITY = 1000.0  # kg/m3
PARTICLE_DIAMETER = 3.0e-3  # m, the Ergun pressure drop stays below 0.1 % of P_L
VISCOSITY = 1.8e-5  # Pa s
FEED_MOLE_FRACTION = 1.0e-3  # of A; the rest is B
TRACE_FEED_MOLE_FRACTION = 1.0e-4  # of A in the trace study
# Dimensionless capacities k = (1 - eps) rho_p K_H R T / eps: adsorbed over gas amount at equilibrium.
CAPACITY_A = 9.0  # beta_A = 1 / (1 + k_A) = 0.1
CAPACITY_B = 1.0  # beta_B = 0.5, beta = beta_A / beta_B = 0.2
MASS_TRANSFER_COEFFICIENT = 100.0  # 1/s, local equilibrium: the fronts smear over about 5 mm
FEED_VELOCITY = 0.05  # m/s, interstitial, of the feed at P_H
RAMP_TIME = 60.0  # s, pressurization and blowdown; also the longest equalization
ADSORPTION_TIME = 60.0  # s, adsorption and purge
PRODUCT_VALVE_DROP = 0.005  # the product valve passes the feed flow at 0.5 % of P_H over the tank
NUMBER_OF_CYCLES = 300
CYCLIC_STEADY_STATE = {"Tolerance": 1.0e-5, "ConsecutiveCycles": 3}

EQUALIZATIONS = (0.0, 0.3)  # share e of P_H - P_L by which the receiving bed rises
PROFILE_GRID_POINTS = 200
GRID_POINTS = (50, 100, 200, 400)
PURGE_FACTORS = (0.6, 0.8, 0.9, 1.0, 1.1, 1.2, 1.5)  # purge over the minimum purge of the theory
REFERENCE_PURGE_FACTOR = 1.5


def henry_coefficient(capacity: float) -> float:
    # mol/(kg Pa): k = (1 - eps) rho_p K_H R T / eps.
    return capacity * VOID_FRACTION / ((1.0 - VOID_FRACTION) * PARTICLE_DENSITY * GAS_CONSTANT * TEMPERATURE)


def minimum_purge_shift(equalization: float) -> float:
    """The distance [m] that the purge has to move the characteristics of A to clean the bed: the front of A at the
    end of the blowdown (README, Equilibrium theory)."""
    beta_a = 1.0 / (1.0 + CAPACITY_A)
    beta = beta_a * (1.0 + CAPACITY_B)
    up = LOW_PRESSURE + equalization * (HIGH_PRESSURE - LOW_PRESSURE)
    down = HIGH_PRESSURE - equalization * (HIGH_PRESSURE - LOW_PRESSURE)
    pressurized = LENGTH * (1.0 - (up / HIGH_PRESSURE) ** beta)
    adsorbed = pressurized + beta_a * FEED_VELOCITY * ADSORPTION_TIME
    equalized = adsorbed * (HIGH_PRESSURE / down) ** beta
    return LENGTH - (LENGTH - equalized) * (down / LOW_PRESSURE) ** beta


def simulation(equalization: float, purge_factor: float, grid_points: int, rotation: int,
               feed_mole_fraction: float) -> dict:
    area = math.pi * INTERNAL_DIAMETER ** 2 / 4.0
    feed = VOID_FRACTION * FEED_VELOCITY * HIGH_PRESSURE / (GAS_CONSTANT * TEMPERATURE) * area  # mol/s
    holdup = VOID_FRACTION * area * LENGTH / (GAS_CONSTANT * TEMPERATURE)  # mol/Pa of gas in one bed
    # The purge moves the characteristics of A by beta_A v_PU t_ads at P_L.
    purge_velocity = purge_factor * minimum_purge_shift(equalization) * (1.0 + CAPACITY_A) / ADSORPTION_TIME
    purge = VOID_FRACTION * purge_velocity * LOW_PRESSURE / (GAS_CONSTANT * TEMPERATURE) * area  # mol/s
    ramp = {"Shape": "Linear", "TimeConstant": RAMP_TIME}
    phases = []
    for bed, other in (("A", "B"), ("B", "A")):
        phases += [
            {"Name": f"Pressurization {bed}, blowdown {other}", "Duration": RAMP_TIME,
             "Columns": {bed: {"FeedEnd": {"Mode": "Pressure", "Pressure": HIGH_PRESSURE, "PressureRamp": ramp}},
                         other: {"FeedEnd": {"Mode": "Pressure", "Pressure": LOW_PRESSURE, "PressureRamp": ramp}}}},
            {"Name": f"Adsorption {bed}, purge {other}", "Duration": ADSORPTION_TIME,
             "Columns": {bed: {"FeedEnd": {"Mode": "Velocity", "Velocity": FEED_VELOCITY, "Pressure": HIGH_PRESSURE}},
                         other: {"FeedEnd": {"Mode": "Pressure", "Pressure": LOW_PRESSURE}}},
             "Connections": [
                 {"Name": "Product", "From": f"{bed}.ProductEnd", "To": "Tank",
                  "Conductance": feed / (PRODUCT_VALVE_DROP * HIGH_PRESSURE), "CheckValve": True},
                 {"Name": "Purge", "From": f"{bed}.ProductEnd", "To": f"{other}.ProductEnd",
                  "Conductance": purge / (HIGH_PRESSURE - LOW_PRESSURE), "CheckValve": True}]},
        ]
        if equalization > 0.0:
            phases.append(
                {"Name": f"Equalization {bed} to {other}", "Duration": RAMP_TIME,
                 "Connections": [{"Name": "Equalization", "From": f"{bed}.ProductEnd", "To": f"{other}.ProductEnd",
                                  "Conductance": 5.0 * holdup / RAMP_TIME, "CheckValve": True}],
                 "StopCriterion": {"Column": other, "Metric": "AveragePressure", "Operator": ">=",
                                   "Value": LOW_PRESSURE + equalization * (HIGH_PRESSURE - LOW_PRESSURE)}})
    phases = phases[rotation:] + phases[:rotation]

    def adsorbate(name: str, mole_fraction: float, molecular_weight: float, capacity: float) -> dict:
        return {"Name": name, "GasPhaseMolFraction": mole_fraction, "MolecularWeight": molecular_weight,
                "MassTransferCoefficient": MASS_TRANSFER_COEFFICIENT, "AxialDispersionCoefficient": 0.0,
                "PhysisorptionSites": [{"Type": "Henry", "Parameters": [henry_coefficient(capacity)]}]}

    return {
        "SimulationType": "SwingAdsorption",
        "DisplayName": f"Two-bed cycle of a trace adsorbate, y_A = {feed_mole_fraction:g}, e = {equalization}, "
                       f"purge {purge_factor} x minimum, {grid_points} cells",
        "BreakthroughIntegrator": "ROS34PW2",
        "MixturePredictionMethod": "IAST",
        "BoundaryCondition": "MomentumBalance",
        "energyBalance": False,
        "NumberOfGridPoints": grid_points,
        "WriteInterval": 1.0e7,  # the final state only
        "Temperature": TEMPERATURE,
        "OutletPressure": LOW_PRESSURE,  # the columns start at rest at P_L, filled with helium
        "ColumnEntranceVelocity": FEED_VELOCITY,
        "NumberOfCycles": NUMBER_OF_CYCLES,
        "CyclicSteadyState": CYCLIC_STEADY_STATE,
        "Performance": {"Product": "B"},
        "ColumnLength": LENGTH,
        "ColumnVoidFraction": VOID_FRACTION,
        "ParticleDensity": PARTICLE_DENSITY,
        "ParticleDiameter": PARTICLE_DIAMETER,
        "DynamicViscosity": VISCOSITY,
        "Geometry": {"Type": "PackedBed", "ColumnVoidFraction": VOID_FRACTION, "ParticleDiameter": PARTICLE_DIAMETER,
                     "InternalDiameter": INTERNAL_DIAMETER, "OuterDiameter": OUTER_DIAMETER},
        "Components": [
            {"Name": "Helium", "GasPhaseMolFraction": 0.0, "MolecularWeight": 0.004, "CarrierGas": True},
            adsorbate("A", feed_mole_fraction, 0.044, CAPACITY_A),
            adsorbate("B", 1.0 - feed_mole_fraction, 0.028, CAPACITY_B),
        ],
        "Columns": ["A", "B"],
        "Buffers": {"Tank": {"Volume": area * LENGTH, "Pressure": HIGH_PRESSURE, "MaximumPressure": HIGH_PRESSURE,
                             "Temperature": TEMPERATURE, "GasPhaseMolFractions": {"B": 1.0}}},
        "SwingAdsorptionPhases": phases,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--clean", action="store_true",
                        help="delete simulations/ first, discarding any Ruptura output already there")
    arguments = parser.parse_args()

    if arguments.clean and SIMULATION_DIR.exists():
        shutil.rmtree(SIMULATION_DIR)
    SIMULATION_DIR.mkdir(parents=True, exist_ok=True)

    runs = {}  # directory name -> setup; the studies share runs
    for equalization in EQUALIZATIONS:
        phases = 6 if equalization > 0.0 else 4
        half = phases // 2
        # Starting the list at phase half + 1 + j ends every cycle after phase half + j of the unrotated list: after
        # each phase of the second half cycle, when bed B pressurizes, adsorbs, or equalizes and bed A does the rest.
        for j in range(half):
            runs[(equalization, REFERENCE_PURGE_FACTOR, PROFILE_GRID_POINTS, (half + 1 + j) % phases,
                  FEED_MOLE_FRACTION)] = "profiles"
        for grid_points in GRID_POINTS:
            runs.setdefault((equalization, REFERENCE_PURGE_FACTOR, grid_points, 0, FEED_MOLE_FRACTION), "grid")
        for purge_factor in PURGE_FACTORS:
            runs.setdefault((equalization, purge_factor, PROFILE_GRID_POINTS, 0, FEED_MOLE_FRACTION), "purge")
        runs[(equalization, REFERENCE_PURGE_FACTOR, PROFILE_GRID_POINTS, 0, TRACE_FEED_MOLE_FRACTION)] = "trace"

    index = []
    for (equalization, purge_factor, grid_points, rotation, feed_mole_fraction), study in runs.items():
        data = simulation(equalization, purge_factor, grid_points, rotation, feed_mole_fraction)
        last = data["SwingAdsorptionPhases"][-1]["Name"].replace(",", "").replace(" ", "_")
        # The feed mole fraction appears in the name only where it differs from FEED_MOLE_FRACTION.
        feed = "" if feed_mole_fraction == FEED_MOLE_FRACTION else f"_feed{feed_mole_fraction:.0e}"
        directory = SIMULATION_DIR / f"eq{equalization:.2f}_purge{purge_factor:.2f}_N{grid_points}{feed}_ends_{last}"
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "simulation.json").write_text(json.dumps(data, indent=4) + "\n")
        index.append({"directory": str(directory.relative_to(ROOT)), "study": study, "equalization": equalization,
                      "purge_factor": purge_factor, "grid_points": grid_points, "rotation": rotation,
                      "feed_mole_fraction": feed_mole_fraction,
                      "last_phase": data["SwingAdsorptionPhases"][-1]["Name"]})

    parameters = {
        "temperature_K": TEMPERATURE, "high_pressure_Pa": HIGH_PRESSURE, "low_pressure_Pa": LOW_PRESSURE,
        "length_m": LENGTH, "internal_diameter_m": INTERNAL_DIAMETER, "void_fraction": VOID_FRACTION,
        "particle_density_kg_per_m3": PARTICLE_DENSITY, "feed_mole_fraction_A": FEED_MOLE_FRACTION,
        "capacity_A": CAPACITY_A, "capacity_B": CAPACITY_B, "feed_velocity_m_per_s": FEED_VELOCITY,
        "ramp_time_s": RAMP_TIME, "adsorption_time_s": ADSORPTION_TIME,
        "minimum_purge_shift_m": {f"{e:.2f}": minimum_purge_shift(e) for e in EQUALIZATIONS},
    }
    (SIMULATION_DIR / "index.json").write_text(json.dumps({"parameters": parameters, "runs": index}, indent=2) + "\n")
    print(f"wrote {len(index)} simulation directories to {SIMULATION_DIR}")


if __name__ == "__main__":
    main()
