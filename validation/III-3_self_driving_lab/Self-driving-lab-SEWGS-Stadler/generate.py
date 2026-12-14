#!/usr/bin/env python3
"""Write the RUPTURA input of one reaction chamber of the pilot plant of Stadler et al. (2022), base case of Table 2.

Stadler, Bender, Pfeifer, Front. Chem. Eng. 4 (2022) 1000064: six reaction chambers, each of seven slits of
4 mm x 50 mm x 300 mm, filled with K-HDMO sorbent and, in the first quarter, 5 wt% Cu/ZnO/Al2O3 catalyst. A chamber
adsorbs (mode M2: 8 bar, 1000 mL/min at STP of CO/H2O/N2 = 0.3/0.6/0.1) until the CO2 fraction at its outlet exceeds
0.05, and is then regenerated (mode M4: 1 bar, 500 mL/min of H2O/N2 = 0.4/0.6) while the other five take their turn.

The flows of Table 2 are taken through ONE slit: with seven, the first adsorption on the fresh bed lasts 469 s and the
bed ends at 97 % of its capacity, against 75 s and 85 % in their Fig. 9C and 9E; with one slit, 58 s and 83 %
(conversions.md, section 2).

The kinetics, the isotherm, the dispersion, and the model settings are those of the laboratory cases of
validation/I-3.2.4_reactions_stadler/stadler/generate.py, which this script imports; conversions.md has the numbers of the
pilot plant. The input is the base input of ruptura.selfdriving.SorptionEnhancedReactionCycle.

    python generate.py            # (re)write pilot_plant_chamber_base_case_8bar-1bar_523K/simulation.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parents[1] / "I-3.2.4_reactions_stadler" / "stadler"))

import generate as laboratory  # noqa: E402, the laboratory cases of Stadler et al.

NUMBER_OF_SLITS = 1           # in the model; a chamber has seven (Table 2), see above
SLIT_GAP = 0.004              # m
SLIT_WIDTH = 0.050            # m
SLIT_LENGTH = 0.300           # m, flow direction
BULK_DENSITY = 1096.0         # kg per m3 of bed, Table 2
CATALYST_FRACTION = 0.05      # kg catalyst per kg of solids in the first quarter, Table 2
CATALYST_SHARE = 0.25         # of the slit length
ADSORPTION_FLOW_STP = 1000.0  # mL/min
ADSORPTION_FEED = {"N2": 0.1, "CO": 0.3, "H2O": 0.6}
REGENERATION_FLOW_STP = 500.0  # mL/min
CARBON_DIOXIDE_LIMIT = 0.05   # mole fraction at the outlet that ends the adsorption (M2 to M4)
LONGEST_ADSORPTION = 600.0    # s, the adsorption after which Stadler et al. take the loading as the maximum
REGENERATION_TIME = 192.5     # s, five times the adsorption time of the cyclic steady state of this input (38.5 s):
#                               one chamber of six adsorbs. Stadler et al. find 53 s and so 265 s (Fig. 9C).
# The Freundlich isotherm has an infinite slope at zero pressure: with the default absolute tolerances (1e-7 mol/m3 and
# 1e-8 mol/kg) the first CO2 on the fresh sorbent holds the steps at 1e-5 s. With these, the adsorption time of the
# first cycle changes by 0.06 % against 1e-3 mol/m3.
ABSOLUTE_TOLERANCES = {"ROS34PW2AbsoluteToleranceConcentration": 1.0e-2, "ROS34PW2AbsoluteToleranceLoading": 1.0e-5}


def main():
    cross_section = NUMBER_OF_SLITS * SLIT_GAP * SLIT_WIDTH
    void_fraction = laboratory.VOID_FRACTION
    # Flow at STP to the superficial velocity in this cross-section (conversions.md, section 2).
    superficial = {
        name: laboratory.P_STP * flow * 1.0e-6 / 60.0 / (laboratory.R * laboratory.T_STP) * laboratory.R
        * laboratory.TEMPERATURE / (pressure * cross_section)
        for name, flow, pressure in (("adsorption", ADSORPTION_FLOW_STP, laboratory.ADSORPTION_PRESSURE),
                                     ("regeneration", REGENERATION_FLOW_STP, laboratory.REGENERATION_PRESSURE))}
    carbon_dioxide = {
        "ChemisorptionSites": [{
            "Type": "Freundlich",
            "Parameters": laboratory.FREUNDLICH,
            "MaximumLoading": laboratory.Q_MAX,
            "RateEquation": "FirstOrder",
            "RateEquationParameters": {
                "MassTransferCoefficient": laboratory.K_ADSORPTION,
                "DesorptionMassTransferCoefficient": laboratory.K1_DESORPTION,
                "DesorptionCoverageEnergy": laboratory.BETA_DESORPTION,
                "CoverageReferenceLoading": laboratory.Q_MAX,
            },
        }],
    }
    particle_density = BULK_DENSITY / (1.0 - void_fraction)
    adsorbent = {"ColumnVoidFraction": void_fraction, "ParticleDiameter": 2.0 * laboratory.PARTICLE_RADIUS}
    simulation = {
        "SimulationType": "SwingAdsorption",
        "DisplayName": "Stadler 2022 - pilot plant chamber - base case of Table 2",
        "Temperature": laboratory.TEMPERATURE,
        "InfluxTemperature": laboratory.TEMPERATURE,
        "ColumnVoidFraction": void_fraction,
        "DynamicViscosity": 2.65e-5,
        "ParticleDiameter": 2.0 * laboratory.PARTICLE_RADIUS,
        "ParticleDensity": particle_density,
        "InletPressure": laboratory.ADSORPTION_PRESSURE,
        "PressureGradient": 0.0,
        "ColumnEntranceVelocity": superficial["adsorption"] / void_fraction,
        "ColumnLength": SLIT_LENGTH,
        "MixturePredictionMethod": "IAST",
        "BoundaryCondition": "FixedVelocity",
        "Geometry": {**laboratory.GEOMETRY, "InternalDiameter": (4.0 * cross_section / 3.141592653589793) ** 0.5},
        **laboratory.CYCLE_INTEGRATION,
        **ABSOLUTE_TOLERANCES,
        "NumberOfCycles": 8,
        "SwingAdsorptionPhases": [
            # The outlet can end the adsorption after one residence time, in which the feed displaces the gas that
            # the regeneration left in the bed.
            {"Name": "Adsorption", "InletPressure": laboratory.ADSORPTION_PRESSURE, "Duration": LONGEST_ADSORPTION,
             "MinimumDuration": SLIT_LENGTH * void_fraction / superficial["adsorption"],
             "StopCriterion": {"Metric": "MoleFraction", "End": "ProductEnd", "Component": "CO2", "Operator": ">=",
                               "Value": CARBON_DIOXIDE_LIMIT}},
            {"Name": "Regeneration", "InletPressure": laboratory.REGENERATION_PRESSURE,
             "ColumnEntranceVelocity": superficial["regeneration"] / void_fraction,
             "GasPhaseMolFractions": laboratory.REGENERATION_FEED, "Duration": REGENERATION_TIME},
        ],
        "Components": laboratory.gas_components(ADSORPTION_FEED, laboratory.TEMPERATURE, laboratory.ADSORPTION_PRESSURE,
                                                superficial["adsorption"], carbon_dioxide),
        # The catalyst takes the place of 5 wt% of the solids of the first quarter.
        "Adsorbents": [{"Name": "catalyst-zone", **adsorbent,
                        "ParticleDensity": (1.0 - CATALYST_FRACTION) * particle_density},
                       {"Name": "sorbent-zone", **adsorbent, "ParticleDensity": particle_density}],
        "ColumnSections": [
            {"Adsorbent": "catalyst-zone", "Length": CATALYST_SHARE * SLIT_LENGTH, "NumberOfGridPoints": 40},
            {"InterfaceLength": 0.0},
            {"Adsorbent": "sorbent-zone", "Length": (1.0 - CATALYST_SHARE) * SLIT_LENGTH, "NumberOfGridPoints": 30},
        ],
        "Reactions": [laboratory.water_gas_shift(laboratory.TEMPERATURE, CATALYST_FRACTION * BULK_DENSITY,
                                                 ["catalyst-zone"])],
    }
    directory = ROOT / "pilot_plant_chamber_base_case_8bar-1bar_523K"
    directory.mkdir(exist_ok=True)
    (directory / "simulation.json").write_text(json.dumps(simulation, indent=2) + "\n", encoding="utf-8")
    print(f"{directory.name}: v_ads={superficial['adsorption'] / void_fraction:.5f} m/s, "
          f"v_reg={superficial['regeneration'] / void_fraction:.5f} m/s, rho_p={particle_density:.1f} kg/m3, "
          f"solids={BULK_DENSITY * cross_section * SLIT_LENGTH:.4f} kg per slit")


if __name__ == "__main__":
    main()
