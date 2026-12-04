#!/usr/bin/env python3
"""Write the layered bed of the two-bed H2 PSA of Ahn et al. (2012) as the base input of the self-driving campaign.

S. Ahn, Y.-W. You, D.-G. Lee, K.-H. Kim, M. Oh, C.-H. Lee, Layered two- and four-bed PSA processes for H2 recovery
from coal gas, Chem. Eng. Sci. 68 (2012) 413-423 (ahn_2012_ces_68_413.pdf):

  * feed: coal gas, H2/CO2/CH4/CO/N2 = 38/50/1/1/10 vol%;
  * bed: 100 cm long, 3.5 cm inside diameter, wall of 2.67 mm, activated carbon (Calgon PCB) at the feed end and
    zeolite 5A (W.R. Grace) above it, 7:3 by bed volume (Section 2);
  * equilibrium (Table 2): the loading ratio correlation, the extended Langmuir isotherm
        q_i = q_m,i B_i P_i / (1 + sum_j B_j P_j),   q_m = k1 - k2 T,   B = k3 exp(k4 / T),
    RUPTURA's competitive isotherm (SCI) on one Langmuir site per component, with a Linear law for q_m and an
    uncentred VantHoff law for B (conversions.md, section 2: the sign of k2 and the unit of the heats). EI and SEI
    are size-dependent explicit isotherms and differ from this equation where the q_m differ;
  * gas in the pores of the pellets: the isotherms hold the adsorbed gas only, and the mass balance of RUPTURA holds
    gas in the external void fraction. The pellets hold gas in their pores as well (total void fraction 0.78 and 0.77
    against 0.433 and 0.357 outside the pellets), about as much H2 as the space between them. It is a second,
    linear site of every component, q = eps_p p / (rho_p R T) (conversions.md, section 3);
  * kinetics (Table 2): the linear-driving-force coefficients omega_i;
  * heats of adsorption (Table 2), taken as cal/mol.

The adsorbents are those of J. Yang and C.-H. Lee, AIChE J. 44 (1998) 1325 (yang_lee_1998_aiche_44_1325.pdf), whose
Table 1 gives the pellet densities, external and total void fractions, mesh sizes, and heat capacities of the
adsorbents and of the wall.

Not in these papers (conversions.md, section 4): the bed-to-wall and wall-to-ambient heat-transfer coefficients and
the reference state of the standard litres, which are set from the temperature fronts of the breakthrough experiment
of Fig. 3 of Ahn et al.; and the wall density, the gas viscosity and conductivity, and the molecular diffusivity of
the axial dispersion, which are assumed. The dispersion is that of Edwards and Richardson (Chem. Eng. Sci. 23 (1968)
109) for gases in packed beds; the Wakao equation of the paper spreads the N2 front of the breakthrough experiment
(Fig. 2(c)) over 250 s where the measured one rises in 30 s.

    python generate.py            # (re)write bed.json, the base input of LayeredTwoBedPressureSwingCycle
"""
from __future__ import annotations

import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent

R = 8.31446261815324  # J/(mol K)
BAR = 1.0e5  # Pa
CALORIE = 4.184  # J
REFERENCE_TEMPERATURE = 298.15  # K, of the Linear law of q_m (any temperature gives the same q_m(T))

# Table 2 of Ahn et al. (2012): k1 [mol/kg], k2 [mol/(kg K)], k3 [1/bar], k4 [K], heat [cal/mol], omega [1/s].
TABLE_2 = {
    "activated-carbon": {
        "H2": (16.943, 0.021, 6.248e-5, 1229.0, 2880.0, 0.7),
        "CH4": (23.86, 0.05621, 3.478e-3, 1159.0, 4290.0, 0.195),
        "CO": (33.85, 0.09072, 2.311e-4, 1751.0, 4300.0, 0.15),
        "N2": (1.6441, 0.00073, 0.0545, 326.0, 1660.0, 0.261),
        "CO2": (28.7973, 0.07, 0.01, 1030.0, 5240.0, 0.0355),
    },
    "zeolite-5A": {
        "H2": (4.314, 0.0106, 0.002515, 458.0, 2800.0, 0.7),
        "CH4": (5.833, 0.01192, 6.0507e-4, 1731.0, 5400.0, 0.147),
        "CO": (11.8454, 0.0313, 0.0202, 763.0, 5300.0, 0.063),
        "N2": (4.8133, 0.00668, 5.695e-4, 1531.0, 5470.0, 0.099),
        "CO2": (10.03, 0.01858, 1.5781, 207.0, 9330.0, 0.0135),
    },
}
# Table 1 of Yang and Lee (1998): pellet density [kg/m3], external and total void fraction, mesh range as diameters [m]
# (6-16 and 4-8 mesh), heat capacity [cal/(g K)].
ADSORBENTS = {
    "activated-carbon": {"density": 850.0, "void": 0.433, "total_void": 0.78, "mesh": (1.19e-3, 3.36e-3),
                         "heat_capacity": 0.25},
    "zeolite-5A": {"density": 1160.0, "void": 0.357, "total_void": 0.77, "mesh": (2.38e-3, 4.76e-3),
                   "heat_capacity": 0.22},
}
PORE_SITE_CAPACITY = 1.0e6  # mol/kg: a Langmuir site this large is linear (b p < 1e-6)
FEED = {"H2": 0.38, "CO2": 0.50, "CH4": 0.01, "CO": 0.01, "N2": 0.10}
MOLAR_MASS = {"Helium": 0.0040026, "H2": 0.00201588, "CH4": 0.01604246, "CO": 0.0280101, "N2": 0.0280134,
              "CO2": 0.0440095}
GAS_HEAT_CAPACITY = {"Helium": 20.8, "H2": 28.8, "CH4": 35.7, "CO": 29.1, "N2": 29.1, "CO2": 37.1}  # J/(mol K), 298 K

LENGTH = 1.0  # m
INSIDE_DIAMETER = 0.035  # m
WALL_THICKNESS = 2.67e-3  # m
CARBON_RATIO = 0.7  # activated-carbon layer over bed length (and volume)
WALL_HEAT_CAPACITY = 0.12  # cal/(g K)

# Set from the temperature fronts of the breakthrough experiment (conversions.md, section 4).
STANDARD_TEMPERATURE = 293.15  # K, of the standard litres
HEAT_TRANSFER_BED_WALL = 65.0  # W/(m2 K)
HEAT_TRANSFER_WALL_AMBIENT = 14.2  # W/(m2 K)
# Assumed (conversions.md, section 4).
WALL_DENSITY = 7830.0  # kg/m3, stainless steel
HEAT_TRANSFER_GAS_SOLID = 500.0  # W/(m2 K): gas and adsorbent at one temperature, as in the model of the paper
VISCOSITY = 1.5e-5  # Pa s, coal gas at 298 K
GAS_THERMAL_CONDUCTIVITY = 0.06  # W/(m K)
MOLECULAR_DIFFUSIVITY = 6.5e-5  # m2/s at 1 bar and 298 K (H2 in CO2)
ADSORPTION_PRESSURE = 6.5 * BAR  # for the dispersion coefficient: one value for all phases, as in the paper
FEED_FLOW = 5.0e-3 / 60.0 * 101325.0 / (R * STANDARD_TEMPERATURE)  # mol/s, 5 standard litres per minute


def main():
    area = math.pi * INSIDE_DIAMETER**2 / 4.0
    first = ADSORBENTS["activated-carbon"]
    velocity = FEED_FLOW * R * 298.15 / (ADSORPTION_PRESSURE * area * first["void"])  # interstitial, in the carbon
    adsorbents = []
    for name, share in (("activated-carbon", CARBON_RATIO), ("zeolite-5A", 1.0 - CARBON_RATIO)):
        properties = ADSORBENTS[name]
        radius = 0.25 * sum(properties["mesh"])
        # Edwards and Richardson: D_L = 0.73 D_m + 0.5 u d_p / (1 + 9.7 D_m / (u d_p)), u interstitial.
        diffusivity = MOLECULAR_DIFFUSIVITY * BAR / ADSORPTION_PRESSURE
        convection = velocity * first["void"] / properties["void"] * 2.0 * radius
        dispersion = 0.73 * diffusivity + 0.5 * convection / (1.0 + 9.7 * diffusivity / convection)
        # Gas in the pores of the pellets, per kg of pellet and Pa at the reference temperature.
        pore_gas = ((properties["total_void"] - properties["void"]) / (1.0 - properties["void"])
                    / (properties["density"] * R * REFERENCE_TEMPERATURE))
        parameters = {}
        for gas, (k1, k2, k3, k4, heat, omega) in TABLE_2[name].items():
            parameters[gas] = {
                "MassTransferCoefficient": omega,
                "AxialDispersionCoefficient": dispersion,
                "HeatOfAdsorption": heat * CALORIE,
                "PhysisorptionSites": [{"Type": "Langmuir", "Parameters": [
                    {"Value": k1 - k2 * REFERENCE_TEMPERATURE, "Law": "Linear", "Slope": -k2,
                     "ReferenceTemperature": REFERENCE_TEMPERATURE},
                    {"Value": k3 / BAR, "Law": "VantHoff", "Energy": k4 * R}]},
                    # q = eps_p p / (rho_p R T); the Linear law is 1/T to first order (1 % off at 30 K).
                    {"Type": "Langmuir", "Parameters": [
                        {"Value": PORE_SITE_CAPACITY, "Law": "Linear",
                         "Slope": -PORE_SITE_CAPACITY / REFERENCE_TEMPERATURE,
                         "ReferenceTemperature": REFERENCE_TEMPERATURE},
                        pore_gas / PORE_SITE_CAPACITY]}],
            }
        adsorbents.append({"Name": name, "AdsorbentLength": share * LENGTH, "ColumnVoidFraction": properties["void"],
                           "ParticleDensity": properties["density"], "ParticleDiameter": 2.0 * radius,
                           "ComponentParameters": parameters})
    bed = {
        "SimulationType": "SwingAdsorption",
        "DisplayName": "Ahn et al. (2012) - layered bed of activated carbon and zeolite 5A (7:3) for coal gas",
        "BreakthroughIntegrator": "ROS34PW2",
        "MixturePredictionMethod": "SCI",
        "BoundaryCondition": "MomentumBalance",
        "InletCondition": "Danckwerts",
        "energyBalance": True,
        "NumberOfGridPoints": 50,
        "Temperature": 298.15,
        "InfluxTemperature": 298.15,
        "OutletPressure": 101325.0,
        "ColumnEntranceVelocity": velocity,
        "ColumnLength": LENGTH,
        # The feed end: the valves and the feed flow of the robot are sized with the void fraction of the first layer.
        "ColumnVoidFraction": first["void"],
        "ParticleDensity": first["density"],
        "ParticleDiameter": 0.5 * sum(first["mesh"]),
        "DynamicViscosity": VISCOSITY,
        "gasThermalConductivity": GAS_THERMAL_CONDUCTIVITY,
        "heatTransferGasSolid": HEAT_TRANSFER_GAS_SOLID,
        "heatTransferGasWall": HEAT_TRANSFER_BED_WALL,
        "heatTransferWallExternal": HEAT_TRANSFER_WALL_AMBIENT,
        # One heat capacity for the solids of a column: the mass-weighted mean of the two layers.
        "heatCapacitySolid": sum(
            share * (1.0 - ADSORBENTS[name]["void"]) * ADSORBENTS[name]["density"]
            * ADSORBENTS[name]["heat_capacity"] * 1.0e3 * CALORIE
            for name, share in (("activated-carbon", CARBON_RATIO), ("zeolite-5A", 1.0 - CARBON_RATIO))) / sum(
            share * (1.0 - ADSORBENTS[name]["void"]) * ADSORBENTS[name]["density"]
            for name, share in (("activated-carbon", CARBON_RATIO), ("zeolite-5A", 1.0 - CARBON_RATIO))),
        "heatCapacityWall": WALL_HEAT_CAPACITY * 1.0e3 * CALORIE,
        "wallDensity": WALL_DENSITY,
        "Geometry": {"Type": "PackedBed", "ColumnVoidFraction": first["void"],
                     "ParticleDiameter": 0.5 * sum(first["mesh"]), "InternalDiameter": INSIDE_DIAMETER,
                     "OuterDiameter": INSIDE_DIAMETER + 2.0 * WALL_THICKNESS},
        "Adsorbents": adsorbents,
        # Helium fills the columns at the start; the feed holds none.
        "Components": [{"Name": "Helium", "GasPhaseMolFraction": 0.0, "CarrierGas": True,
                        "MolecularWeight": MOLAR_MASS["Helium"], "GasHeatCapacity": GAS_HEAT_CAPACITY["Helium"]}]
        + [{"Name": gas, "GasPhaseMolFraction": fraction, "MolecularWeight": MOLAR_MASS[gas],
            "GasHeatCapacity": GAS_HEAT_CAPACITY[gas]} for gas, fraction in FEED.items()],
    }
    (ROOT / "bed.json").write_text(json.dumps(bed, indent=2) + "\n", encoding="utf-8")
    mass = area * LENGTH * sum(share * (1.0 - ADSORBENTS[name]["void"]) * ADSORBENTS[name]["density"]
                               for name, share in (("activated-carbon", CARBON_RATIO), ("zeolite-5A", 1.0 - CARBON_RATIO)))
    print(f"bed.json: feed {1e3 * FEED_FLOW:.3f} mmol/s, v = {velocity:.4f} m/s at 6.5 bar, adsorbents {mass:.4f} kg "
          f"per bed, heat capacity of the solids {bed['heatCapacitySolid']:.0f} J/(kg K)")
    for name in TABLE_2:
        for gas, (k1, k2, k3, k4, _, _) in TABLE_2[name].items():
            q_m, b = k1 - k2 * 293.15, k3 * math.exp(k4 / 293.15)
            print(f"  {name:17s} {gas:4s} q_m {q_m:6.3f} mol/kg, B {b:8.4f} 1/bar, pure q(1 bar) {q_m * b / (1 + b):.3f}, "
                  f"q(10 bar) {q_m * 10 * b / (1 + 10 * b):.3f} mol/kg at 293.15 K")


if __name__ == "__main__":
    main()
