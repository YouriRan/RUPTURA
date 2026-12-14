#!/usr/bin/env python3
"""Generate the vacuum-swing validation on zeolite 13X: Haghpanah et al. (2013) and Krishnamurthy et al. (2014).

The cases are those of Shrinjay Sharma's `examples/validation/gas` (his source of 27 November 2026), rewritten for the
input of this code. Both studies separate 15 mol% CO2 from N2 in a cycle of four phases: feed pressurization,
adsorption, co-current blowdown, and counter-current evacuation, in which the CO2 product leaves at the feed end.

- Haghpanah et al., Ind. Eng. Chem. Res. 52 (2013) 4249: a numerical benchmark. The adiabatic breakthrough of its
  Fig. 4(a) with three convection schemes, and the base case of its Tables 2 to 4 run to cyclic steady state.
- Krishnamurthy et al., AIChE J. 60 (2014) 1830: a pilot plant. The breakthrough of its Fig. 4 and the runs 1 (one
  column), 6, and 7 (two columns, the second bed pressurized with light product) of its Table 2.

Four parts of his model are not options of this code, so each run takes the closest setting (README.md, conversions.md):
a helium carrier that the cycles flush out stands in for the nitrogen-filled bed, a large gas-solid heat-transfer
coefficient for the common gas and solid temperature, a constant linear-driving-force coefficient at the feed state
for the pore-diffusion coefficient that follows the local state, and the Ergun law for Darcy's.

    python generate.py            # write simulations/ and simulations/index.json
    python generate.py --clean    # delete simulations/ first, including any output

All quantities are SI: Pa, K, s, m, mol/kg, J/mol.
"""

from __future__ import annotations

import argparse
import json
import math
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SIMULATION_DIR = ROOT / "simulations"

GAS_CONSTANT = 8.31446261815324  # J/(mol K), as in src/utils.h
TEMPERATURE = 298.15  # K: feed, initial bed, surroundings, and reference temperature of the isotherm
FEED_CO2 = 0.15  # mole fraction, balance N2
VISCOSITY = 1.72e-5  # Pa s
GAS_HEAT_CAPACITY = 30.7  # J/(mol K), CO2 and N2 alike in both studies
HELIUM_HEAT_CAPACITY = 20.8  # J/(mol K); helium is only the initial filling
SOLID_HEAT_CAPACITY = 1070.0  # J/(kg K)
WALL_HEAT_CAPACITY = 502.0  # J/(kg K)
WALL_DENSITY = 7800.0  # kg/m3
WALL_CONDUCTIVITY = 16.0  # W/(m K)
GAS_SOLID_HEAT_TRANSFER = 1000.0  # W/(m2 K): gas and solid within 0.1 K of each other (README.md)
AFFINITY_CO2 = (8.65e-7, 2.63e-8)  # m3/mol: b0 and d0 of the dual-site Langmuir isotherm, concentration basis
AFFINITY_N2 = 2.5e-6  # m3/mol: b0 of nitrogen, which adsorbs on the first site only

# Bed and adsorbent of each input set. `capacity`: q_sb and q_sd of CO2 and q_sb of N2 [mol/kg]; `energy`: -dU of the
# same three terms [J/mol]; `heat`: the heat of adsorption of the energy balance [J/mol], the capacity-weighted -dU
# plus R T; `pore_rate`: 15 eps_p D_p / r_p^2 of the pore-diffusion driving force [1/s]; `axial_conductivity`: K_z
# divided by the bed void fraction, because the gas balance of this code multiplies it by that fraction.
HAGHPANAH_TABLE_2 = {  # haghpanah_2013_base: the printed capacities of Table 2
    "length": 1.0, "internal_diameter": 0.289, "outer_diameter": 0.324, "void_fraction": 0.37,
    "particle_diameter": 2.0e-3, "particle_density": 1130.0, "axial_dispersion": 1.0112e-3,
    "axial_conductivity": 0.09 / 0.37, "capacity": (3.09, 2.54, 5.84), "energy": (36641.21, 35690.66, 15800.0),
    "heat": (38691.18416216697, 18278.8191), "pore_rate": 28.0,
}
HAGHPANAH_MOCCA = {  # haghpanah_2013_equations/dcb_adiabatic: the constants of the Mocca.jl reference input
    **HAGHPANAH_TABLE_2, "axial_conductivity": 0.24405405405405406,
    "capacity": (3.088, 2.5419026548672568, 5.8527000000000005), "heat": (38690.992593180876, 19002.32622975046),
}
KRISHNAMURTHY = {  # krishnamurthy_2014: the pilot columns, 41 kg of adsorbent each
    "length": 0.867, "internal_diameter": 0.3, "outer_diameter": 0.34, "void_fraction": 0.428,
    "particle_diameter": 2.1e-3, "particle_density": 1169.5972531217074, "axial_dispersion": 1.0e-3,
    "axial_conductivity": 0.21098130841121496, "capacity": (2.9834543392492834, 2.4558453709886625, 5.654553293749741),
    "energy": (36640.0, 35700.0, 15820.0), "heat": (38694.54592119076, 18298.95618937),
    "pore_rate": 25.396825396825403,
}

HAGHPANAH_VELOCITY = 1.0  # m/s, interstitial
PILOT_BREAKTHROUGH_VELOCITY = 0.6092882613892158  # m/s at 1 bar (conversions.md)
PILOT_CYCLE_VELOCITY = 0.40619217425947723  # m/s at 1.5 bar: 1000 standard L/min
PILOT_HIGH_PRESSURE = 1.5e5  # Pa
PILOT_INITIAL_PRESSURE = 2.0e3  # Pa
# Run: (intermediate pressure, low pressure) [Pa] of blowdown and evacuation.
PILOT_PRESSURES = {"run01": (7.0e3, 2.5e3), "run06": (7.1e3, 2.3e3), "run07": (5.6e3, 2.2e3)}
PILOT_BLOWDOWN = (150.0, 25.0)  # s: duration and time constant of the exponential pressure ramp
PILOT_EVACUATION = (310.0, 100.0)  # s
LIGHT_PRODUCT_CONDUCTANCE = 1.0e-5  # mol/(s Pa), valve between the product ends in runs 6 and 7


def components(bed: dict, feed_pressure: float, co2_rate_factor: float = 1.0) -> list[dict]:
    """Helium carrier (absent from every feed), CO2, and N2 with the dual-site Langmuir isotherm on partial pressures.

    The isotherm of both studies is written in concentrations, b c with b = b0 exp(-dU / (R T)). With c = p / (R T)
    the affinity on a partial pressure is b / (R T), which the VantHoff law follows with the energy -dU + R T_ref
    (exact at T_ref; 1.7% high at 360 K). The mass-transfer coefficients are the pore-diffusion coefficient
    k = pore_rate c / (rho_s q*) at the feed state.
    """
    q_b, q_d, q_n2 = bed["capacity"]
    u_b, u_d, u_n2 = bed["energy"]
    rt = GAS_CONSTANT * TEMPERATURE
    affinity = {"b": AFFINITY_CO2[0] * math.exp(u_b / rt) / rt, "d": AFFINITY_CO2[1] * math.exp(u_d / rt) / rt,
                "n2": AFFINITY_N2 * math.exp(u_n2 / rt) / rt}
    p_co2, p_n2 = FEED_CO2 * feed_pressure, (1.0 - FEED_CO2) * feed_pressure
    first_site = 1.0 + affinity["b"] * p_co2 + affinity["n2"] * p_n2
    q_co2_feed = q_b * affinity["b"] * p_co2 / first_site + q_d * affinity["d"] * p_co2 / (1.0 + affinity["d"] * p_co2)
    q_n2_feed = q_n2 * affinity["n2"] * p_n2 / first_site
    rate = {"CO2": bed["pore_rate"] * p_co2 / (rt * bed["particle_density"] * q_co2_feed) * co2_rate_factor,
            "N2": bed["pore_rate"] * p_n2 / (rt * bed["particle_density"] * q_n2_feed)}

    def law(name: str, energy: float) -> dict:
        return {"Value": affinity[name], "Law": "VantHoff", "Energy": energy + rt, "ReferenceTemperature": TEMPERATURE}

    return [
        {"Name": "Helium", "CarrierGas": True, "GasPhaseMolFraction": 0.0, "MolecularWeight": 0.0040026,
         "GasHeatCapacity": HELIUM_HEAT_CAPACITY, "AxialDispersionCoefficient": bed["axial_dispersion"]},
        {"Name": "CO2", "GasPhaseMolFraction": FEED_CO2, "MolecularWeight": 0.04401,
         "GasHeatCapacity": GAS_HEAT_CAPACITY, "AxialDispersionCoefficient": bed["axial_dispersion"],
         "MassTransferCoefficient": rate["CO2"], "HeatOfAdsorption": bed["heat"][0],
         "PhysisorptionSites": [{"Type": "Langmuir", "Parameters": [q_b, law("b", u_b)]},
                                {"Type": "Langmuir", "Parameters": [q_d, law("d", u_d)]}]},
        {"Name": "N2", "GasPhaseMolFraction": 1.0 - FEED_CO2, "MolecularWeight": 0.028,
         "GasHeatCapacity": GAS_HEAT_CAPACITY, "AxialDispersionCoefficient": bed["axial_dispersion"],
         "MassTransferCoefficient": rate["N2"], "HeatOfAdsorption": bed["heat"][1],
         "PhysisorptionSites": [{"Type": "Langmuir", "Parameters": [q_n2, law("n2", u_n2)]}]},
    ]


def column(name: str, bed: dict, grid_points: int, scheme: str, initial_pressure: float, velocity: float,
           wall_heat_transfer: tuple[float, float], feed_pressure: float, co2_rate_factor: float = 1.0) -> dict:
    """Everything but the phases: the column, the energy balance, and the numerics."""
    return {
        "SimulationType": "SwingAdsorption",
        "DisplayName": name,
        "BreakthroughIntegrator": "ROS34PW2",
        "MixturePredictionMethod": "SCI",
        "BoundaryCondition": "MomentumBalance",
        "InletCondition": "Danckwerts",
        "ConvectionScheme": scheme,
        "energyBalance": True,
        "Temperature": TEMPERATURE,
        "InfluxTemperature": TEMPERATURE,
        "OutletPressure": initial_pressure,
        "ColumnEntranceVelocity": velocity,
        "ColumnLength": bed["length"],
        "NumberOfGridPoints": grid_points,
        "ParticleDensity": bed["particle_density"],
        "DynamicViscosity": VISCOSITY,
        "gasThermalConductivity": bed["axial_conductivity"],
        "heatTransferGasSolid": GAS_SOLID_HEAT_TRANSFER,
        "heatTransferGasWall": wall_heat_transfer[0],
        "heatTransferWallExternal": wall_heat_transfer[1],
        "heatCapacitySolid": SOLID_HEAT_CAPACITY,
        "heatCapacityWall": WALL_HEAT_CAPACITY,
        "wallDensity": WALL_DENSITY,
        "wallThermalConductivity": WALL_CONDUCTIVITY,
        "Geometry": {"Type": "PackedBed", "ColumnVoidFraction": bed["void_fraction"],
                     "ParticleDiameter": bed["particle_diameter"], "InternalDiameter": bed["internal_diameter"],
                     "OuterDiameter": bed["outer_diameter"]},
        "Components": components(bed, feed_pressure, co2_rate_factor),
    }


def breakthrough(name: str, bed: dict, grid_points: int, scheme: str, velocity: float, first_gas: dict,
                 conditioning: float, second_gas: dict, duration: float, outlet_only: bool) -> dict:
    """A column brought to equilibrium with `first_gas`, then fed with `second_gas`, both at 1 bar; no wall exchange."""
    ends = {"FeedEnd": {"Mode": "Velocity", "Velocity": velocity, "Pressure": 1.0e5},
            "ProductEnd": {"Mode": "Pressure", "Pressure": 1.0e5}}
    return {
        **column(name, bed, grid_points, scheme, 1.0e5, velocity, (0.0, 0.0), 1.0e5),
        "WriteInterval": 5.0 if outlet_only else 10.0,
        "WriteOutletOnly": outlet_only,
        "SwingAdsorptionPhases": [
            {"Name": "Conditioning", "Duration": conditioning, "GasPhaseMolFractions": first_gas, **ends},
            {"Name": "Breakthrough", "Duration": duration, "GasPhaseMolFractions": second_gas, **ends},
        ],
    }


def haghpanah_cycle(grid_points: int, co2_rate_factor: float = 1.0) -> dict:
    """Base case of Haghpanah et al.: 15, 15, 30, and 40 s between 1, 0.2, and 0.1 bar, to cyclic steady state."""
    ramp = {"Shape": "Exponential", "TimeConstant": 2.0}  # rate constant 0.5 1/s
    return {
        **column("Haghpanah et al. (2013), VSA base case", HAGHPANAH_TABLE_2, grid_points, "WENO5", 1.0e4,
                 HAGHPANAH_VELOCITY, (8.6, 2.5), 1.0e5, co2_rate_factor),
        "WriteInterval": 1.0e7,
        "NumberOfCycles": 1500,
        "CyclicSteadyState": {"Tolerance": 1.0e-4, "ConsecutiveCycles": 5},
        "Performance": {"Product": "CO2", "End": "FeedEnd", "Phases": ["Evacuation"]},
        "SwingAdsorptionPhases": [
            {"Name": "Feed pressurization", "Duration": 15.0, "ProductEnd": {"Mode": "Closed"},
             "FeedEnd": {"Mode": "Pressure", "Pressure": 1.0e5, "PressureRamp": ramp}},
            {"Name": "Adsorption", "Duration": 15.0,
             "FeedEnd": {"Mode": "Velocity", "Velocity": HAGHPANAH_VELOCITY, "Pressure": 1.0e5},
             "ProductEnd": {"Mode": "Pressure", "Pressure": 1.0e5}},
            {"Name": "Blowdown", "Duration": 30.0, "FeedEnd": {"Mode": "Closed"},
             "ProductEnd": {"Mode": "Pressure", "Pressure": 2.0e4, "PressureRamp": ramp}},
            {"Name": "Evacuation", "Duration": 40.0, "ProductEnd": {"Mode": "Closed"},
             "FeedEnd": {"Mode": "Pressure", "Pressure": 1.0e4, "PressureRamp": ramp}},
        ],
    }


def pilot_cycle(run: str) -> dict:
    """Pilot runs of Krishnamurthy et al.: run 1 with one column, runs 6 and 7 with two columns that swap roles."""
    intermediate, low = PILOT_PRESSURES[run]
    # His blowdown and evacuation ramps are tables of P_end + (P_start - P_end) (e^(-t/tau) - E) / (1 - E) with
    # E = e^(-duration/tau), which is an exponential ramp towards the lower pressure P_end - (P_start - P_end) E/(1-E).
    decay = [math.exp(-duration / constant) for duration, constant in (PILOT_BLOWDOWN, PILOT_EVACUATION)]
    blowdown = {"Mode": "Pressure",
                "Pressure": intermediate - (PILOT_HIGH_PRESSURE - intermediate) * decay[0] / (1.0 - decay[0]),
                "PressureRamp": {"Shape": "Exponential", "TimeConstant": PILOT_BLOWDOWN[1]}}
    evacuation = {"Mode": "Pressure", "Pressure": low - (intermediate - low) * decay[1] / (1.0 - decay[1]),
                  "PressureRamp": {"Shape": "Exponential", "TimeConstant": PILOT_EVACUATION[1]}}
    feed = {"Mode": "Velocity", "Velocity": PILOT_CYCLE_VELOCITY, "Pressure": PILOT_HIGH_PRESSURE}
    product = {"Mode": "Pressure", "Pressure": PILOT_HIGH_PRESSURE}
    base = {
        **column(f"Krishnamurthy et al. (2014), pilot VSA {run}", KRISHNAMURTHY, 30, "WENO3", PILOT_INITIAL_PRESSURE,
                 PILOT_CYCLE_VELOCITY, (0.0, 0.0), PILOT_HIGH_PRESSURE),
        "WriteInterval": 1.0e7,
        "NumberOfCycles": 300,
        "CyclicSteadyState": {"Tolerance": 1.0e-3, "ConsecutiveCycles": 3},
    }
    if run == "run01":
        return {
            **base,
            "Performance": {"Product": "CO2", "End": "FeedEnd", "Phases": ["Evacuation"]},
            "SwingAdsorptionPhases": [
                {"Name": "Feed pressurization", "Duration": 20.0, "ProductEnd": {"Mode": "Closed"},
                 "FeedEnd": {"Mode": "Pressure", "Pressure": PILOT_HIGH_PRESSURE,
                             "PressureRamp": {"Shape": "Linear", "TimeConstant": 20.0}}},
                {"Name": "Adsorption", "Duration": 60.0, "FeedEnd": feed, "ProductEnd": product},
                {"Name": "Blowdown", "Duration": PILOT_BLOWDOWN[0], "FeedEnd": {"Mode": "Closed"},
                 "ProductEnd": blowdown},
                {"Name": "Evacuation", "Duration": PILOT_EVACUATION[0], "FeedEnd": evacuation,
                 "ProductEnd": {"Mode": "Closed"}},
            ],
        }
    phases = []
    for bed, other in (("A", "B"), ("B", "A")):  # an end without a port is closed
        phases += [
            {"Name": f"Adsorption {bed}, light-product pressurization {other}", "Duration": 40.0,
             "Columns": {bed: {"FeedEnd": feed}},
             "Connections": [{"Name": "Light product", "From": f"{bed}.ProductEnd", "To": f"{other}.ProductEnd",
                              "Conductance": LIGHT_PRODUCT_CONDUCTANCE, "CheckValve": True}]},
            {"Name": f"Adsorption {bed}", "Duration": 20.0, "Columns": {bed: {"FeedEnd": feed, "ProductEnd": product}}},
            {"Name": f"Blowdown {bed}", "Duration": PILOT_BLOWDOWN[0], "Columns": {bed: {"ProductEnd": blowdown}}},
            {"Name": f"Evacuation {bed}", "Duration": PILOT_EVACUATION[0], "Columns": {bed: {"FeedEnd": evacuation}}},
        ]
    return {**base, "Columns": ["A", "B"],
            "Performance": {"Product": "CO2", "End": "FeedEnd", "Phases": ["Evacuation A", "Evacuation B"]},
            "SwingAdsorptionPhases": phases}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--clean", action="store_true",
                        help="delete simulations/ first, discarding any Ruptura output already there")
    arguments = parser.parse_args()

    if arguments.clean and SIMULATION_DIR.exists():
        shutil.rmtree(SIMULATION_DIR)

    nitrogen, feed = {"N2": 1.0}, {"CO2": FEED_CO2, "N2": 1.0 - FEED_CO2}
    simulations = {}
    # Haghpanah et al., Fig. 4(a): bed in equilibrium with N2 at 1 bar (6000 s of N2, more than three passages of its
    # thermal wave).
    for scheme in ("Upwind", "TVD", "WENO5"):
        simulations[f"haghpanah_2013/adiabatic_breakthrough_{scheme}_N120"] = breakthrough(
            f"Haghpanah et al. (2013), adiabatic breakthrough, {scheme}", HAGHPANAH_MOCCA, 120, scheme,
            HAGHPANAH_VELOCITY, nitrogen, 6000.0, feed, 8000.0, True)
    simulations["haghpanah_2013/vsa_base_case_WENO5_N120"] = haghpanah_cycle(120)
    simulations["haghpanah_2013/vsa_base_case_WENO5_N30"] = haghpanah_cycle(30)
    # What the constant CO2 coefficient decides: a third and three times its value at the feed state.
    simulations["haghpanah_2013/vsa_base_case_WENO5_N30_CO2_rate_x0.33"] = haghpanah_cycle(30, 1.0 / 3.0)
    simulations["haghpanah_2013/vsa_base_case_WENO5_N30_CO2_rate_x3"] = haghpanah_cycle(30, 3.0)
    # One more cycle from the cyclic steady state of the 120-cell run, with the column profiles twice a second.
    simulations["haghpanah_2013/vsa_base_case_WENO5_N120_steady_cycle_profiles"] = {
        **{key: value for key, value in haghpanah_cycle(120).items() if key != "CyclicSteadyState"},
        "ReadColumnFile": "../vsa_base_case_WENO5_N120/column.json", "ResetClock": True, "NumberOfCycles": 1,
        "WriteInterval": 0.5}

    # Krishnamurthy et al., Fig. 4: adsorption on a bed in equilibrium with N2, and the desorption that follows it.
    for grid_points in (30, 60):
        simulations[f"krishnamurthy_2014/breakthrough_adsorption_WENO3_N{grid_points}"] = breakthrough(
            "Krishnamurthy et al. (2014), pilot adsorption breakthrough", KRISHNAMURTHY, grid_points, "WENO3",
            PILOT_BREAKTHROUGH_VELOCITY, nitrogen, 8000.0, feed, 7000.0, False)
    simulations["krishnamurthy_2014/breakthrough_desorption_WENO3_N30"] = breakthrough(
        "Krishnamurthy et al. (2014), pilot desorption breakthrough", KRISHNAMURTHY, 30, "WENO3",
        PILOT_BREAKTHROUGH_VELOCITY, feed, 12000.0, nitrogen, 20000.0, False)
    simulations["krishnamurthy_2014/vsa_run01_one_column_WENO3_N30"] = pilot_cycle("run01")
    simulations["krishnamurthy_2014/vsa_run06_two_columns_WENO3_N30"] = pilot_cycle("run06")
    simulations["krishnamurthy_2014/vsa_run07_two_columns_WENO3_N30"] = pilot_cycle("run07")

    for name, data in simulations.items():
        directory = SIMULATION_DIR / name
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "simulation.json").write_text(json.dumps(data, indent=4) + "\n")
    (SIMULATION_DIR / "index.json").write_text(json.dumps({"runs": list(simulations)}, indent=2) + "\n")
    print(f"wrote {len(simulations)} simulation directories to {SIMULATION_DIR}")


if __name__ == "__main__":
    main()
