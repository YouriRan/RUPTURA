#!/usr/bin/env python3
"""Generate the three liquid-phase validations: Slaney (1995), Cremasco et al. (2001), and Bourneuf et al. (2016).

The Cremasco and Bourneuf cases are those of Shrinjay Sharma's `examples/validation/liquid` (his source of 27 November
2026), rewritten for the input of this code; the Slaney case, whose input he did not send, is rebuilt from the
conditions in Part I of the paper.

- Slaney, MSc thesis, Massey University (1995): breakthrough of aqueous pentachlorophenol on granular activated carbon
  at three flow rates, with the batch Freundlich isotherm and the surface diffusivity of a spinning-basket experiment.
- Cremasco et al., Braz. J. Chem. Eng. 18 (2001) 181: a 0.5 mL pulse of NaCl through a porous resin at two flow
  rates; the salt does not adsorb and is stored in the pore water of the particles.
- Bourneuf et al., Int. J. Environ. Sci. Technol. 13 (2016) 1: three cycles of 2 g/L methyldiethanolamine and
  water washing on activated carbon, with the Freundlich fit of their Table 1 and with the capacity of 48.3 mg/g
  that their text quotes.

A fourth run checks the film and the radial diffusion on the uptake of one sphere at a Biot number of one, for which
Crank, The Mathematics of Diffusion (1975), gives a series.

All three have a liquid film in front of the particle (`ParticleTransport` `FilmMassTransferCoefficient`), with
homogeneous surface diffusion behind it (Slaney, Cremasco) or a linear driving force (Bourneuf), as in his model.

    python generate.py            # write simulations/ and simulations/index.json
    python generate.py --clean    # delete simulations/ first, including any output

All quantities are SI: Pa, K, s, m, mol/m3, mol/kg.
"""

from __future__ import annotations

import argparse
import json
import math
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SIMULATION_DIR = ROOT / "simulations"

LIQUID_DENSITY = 1000.0  # kg/m3
VISCOSITY = 1.0e-3  # Pa s
PRESSURE = 101325.0  # Pa; the liquid has a constant density, so the level of the pressure changes nothing

# Slaney: pentachlorophenol on activated carbon (Table tab:slaney_hsdm of Part I).
PCP_MOLAR_MASS = 0.26634  # kg/mol
SLANEY_LENGTH = 0.063  # m
SLANEY_DIAMETER = 0.010  # m
SLANEY_PARTICLE_DIAMETER = 0.725e-3  # m
SLANEY_PARTICLE_DENSITY = 811.0  # kg/m3, apparent
SLANEY_TEMPERATURE = 298.0  # K
SLANEY_FREUNDLICH = (95.0, 0.18)  # q = 95 C^0.18 with q in mg/g and C in mg/L
SLANEY_SURFACE_DIFFUSIVITY = 2.26e-13  # m2/s
# Flow [mL/min]: feed [mg/L], bed void fraction, D_ax [m2/s], film coefficient [m/s], simulated time [s].
SLANEY_RUNS = {
    "5.07": (200.0, 0.42, 3.686e-6, 1.699e-5, 15.0 * 3600.0),
    "6.15": (200.0, 0.39, 4.832e-6, 1.554e-5, 13.0 * 3600.0),
    "2.80": (199.0, 0.38, 2.244e-6, 1.128e-5, 30.0 * 3600.0),
}

# Cremasco: NaCl through Reillex-HP resin.
NACL_MOLAR_MASS = 0.05844  # kg/mol
CREMASCO_LENGTH = 0.125  # m
CREMASCO_DIAMETER = 0.015  # m
CREMASCO_PARTICLE_DIAMETER = 0.36e-3  # m
CREMASCO_VOID_FRACTION = 0.37
CREMASCO_PARTICLE_POROSITY = 0.55
CREMASCO_PARTICLE_DENSITY = 1000.0  # kg/m3, a reference value that cancels (conversions.md)
CREMASCO_TEMPERATURE = 298.15  # K
CREMASCO_FEED = 3.0  # kg/m3
CREMASCO_PULSE_VOLUME = 0.5e-6  # m3
CREMASCO_PORE_DIFFUSIVITY = 2.27e-8 / 60.0  # m2/s (2.27e-4 cm2/min)
CREMASCO_FREE_DIFFUSIVITY = 9.2e-8 / 60.0  # m2/s (9.2e-4 cm2/min), for the film coefficient
CREMASCO_DISPERSIVITY = 1.57e-3  # m: D_ax = 0.157 cm times the interstitial velocity
CREMASCO_RUNS = {"1.0": 3600.0, "2.5": 1800.0}  # flow [mL/min]: simulated time [s]

# Bourneuf: methyldiethanolamine on GAC 1240.
MDEA_MOLAR_MASS = 0.1192  # kg/mol
BOURNEUF_LENGTH = 0.12  # m
BOURNEUF_DIAMETER = 0.015  # m
BOURNEUF_PARTICLE_DIAMETER = 1.0e-3  # m
BOURNEUF_VOID_FRACTION = 0.40  # assumed
BOURNEUF_CARBON_MASS = 0.010  # kg
BOURNEUF_TEMPERATURE = 294.15  # K
BOURNEUF_FLOW = 4.0e-6 / 60.0  # m3/s
BOURNEUF_FEED = 2.0  # kg/m3
BOURNEUF_FREUNDLICH = (2.2, 0.44)  # q = 2.2 C^0.44 with q in mg/g and C in mg/L (their Table 1)
BOURNEUF_QUOTED_CAPACITY = 48.3e-3  # kg/kg at the feed concentration, as their text quotes
BOURNEUF_DISPERSION = 4.2e-6  # m2/s
BOURNEUF_FILM = 5.9e-6  # m/s
BOURNEUF_PARTICLE_RATE = 6.4e-4  # 1/s, linear driving force in the particle
BOURNEUF_FEED_TIME = 300.0 * 60.0  # s
BOURNEUF_WASH_TIME = 1020.0 * 60.0  # s


def column(name: str, temperature: float, length: float, diameter: float, void_fraction: float,
           particle_diameter: float, particle_density: float, flow: float, grid_points: int,
           write_interval: float) -> dict:
    """A liquid column fed with a volume flow [m3/s], integrated as his runs: CVODE, TVD convection."""
    return {
        "DisplayName": name,
        "FluidPhase": "Liquid",
        "LiquidDensity": LIQUID_DENSITY,
        "DynamicViscosity": VISCOSITY,
        "Temperature": temperature,
        "MixturePredictionMethod": "SPI",
        "BreakthroughIntegrator": "CVODE",
        "CVODERelativeTolerance": 1.0e-6,
        "CVODEAbsoluteToleranceConcentration": 1.0e-8,
        "CVODEAbsoluteToleranceLoading": 1.0e-9,
        "ConvectionScheme": "TVD",
        "InletCondition": "Danckwerts",
        "BoundaryCondition": "InletPressureInletVelocity",
        "InletPressure": PRESSURE,
        "ColumnEntranceVelocity": flow / (math.pi * diameter**2 / 4.0 * void_fraction),
        "ColumnLength": length,
        "NumberOfGridPoints": grid_points,
        "ParticleDensity": particle_density,
        "WriteInterval": write_interval,
        "WriteOutletOnly": True,
        "Geometry": {"Type": "PackedBed", "ColumnVoidFraction": void_fraction, "ParticleDiameter": particle_diameter,
                     "InternalDiameter": diameter},
    }


def slaney(flow_label: str, grid_points: int, radial_cells: int) -> dict:
    feed, void_fraction, dispersion, film, duration = SLANEY_RUNS[flow_label]
    capacity, exponent = SLANEY_FREUNDLICH
    molar_mass_g = 1.0e3 * PCP_MOLAR_MASS  # g/mol: 1 mol/m3 is this many mg/L, and 1 mg/g is 1/this mol/kg
    return {
        "SimulationType": "Breakthrough",
        **column(f"Slaney (1995), pentachlorophenol on activated carbon, {flow_label} mL/min", SLANEY_TEMPERATURE,
                 SLANEY_LENGTH, SLANEY_DIAMETER, void_fraction, SLANEY_PARTICLE_DIAMETER, SLANEY_PARTICLE_DENSITY,
                 float(flow_label) * 1.0e-6 / 60.0, grid_points, 60.0),
        "SimulationTime": duration,
        "ParticleTransport": {"Model": "HSDM", "RadialCells": radial_cells,
                              "FilmMassTransferCoefficient": {"PCP": film}},
        "Components": [{
            "Name": "PCP", "MolecularWeight": PCP_MOLAR_MASS,
            "LiquidPhaseConcentration": feed / molar_mass_g, "InitialLiquidPhaseConcentration": 0.0,
            "AxialDispersionCoefficient": dispersion,
            # Surface diffusion as D_s / R^2 = k / 15.
            "MassTransferCoefficient": 15.0 * SLANEY_SURFACE_DIFFUSIVITY / (SLANEY_PARTICLE_DIAMETER / 2.0) ** 2,
            "PhysisorptionSites": [{"Type": "Freundlich",
                                    "Parameters": [capacity * molar_mass_g ** (exponent - 1.0), 1.0 / exponent]}],
        }],
    }


def sphere_at_a_biot_number_of_one(radial_cells: int) -> dict:
    """A sphere with a linear isotherm behind a film, in a liquid that stays at its feed concentration.

    The column starts at the feed concentration and holds so little sorbent (rho_p K = 1e-6) that the liquid keeps it.
    With D_s / R^2 = 0.01 1/s the 12 s of the run are D_s t / R^2 = 0.12, and k_f = rho_p K D_s / R makes the Biot
    number k_f R / (rho_p K D_s) one.
    """
    radius, particle_density, henry, diffusion_rate = 0.5e-3, 1.0e-3, 1.0e-3, 0.01  # m, kg/m3, m3/kg, 1/s
    return {
        "SimulationType": "Breakthrough",
        **column("Sphere behind a film at a Biot number of one (Crank, 1975)", 298.15, 0.1, 0.015, 0.4, 2.0 * radius,
                 particle_density, 0.01 * math.pi * 0.015**2 / 4.0 * 0.4, 6, 12.0),
        "SimulationTime": 12.0,
        "ParticleTransport": {"Model": "HSDM", "RadialCells": radial_cells,
                              "FilmMassTransferCoefficient": {"Solute": particle_density * henry * diffusion_rate * radius}},
        "Components": [{
            "Name": "Solute", "MolecularWeight": 0.1,
            "LiquidPhaseConcentration": 2.0, "InitialLiquidPhaseConcentration": 2.0,
            "AxialDispersionCoefficient": 1.0e-7,
            "MassTransferCoefficient": 15.0 * diffusion_rate,
            "PhysisorptionSites": [{"Type": "Henry", "Parameters": [henry]}],
        }],
    }


def cremasco(flow_label: str, grid_points: int, radial_cells: int) -> dict:
    flow = float(flow_label) * 1.0e-6 / 60.0
    velocity = flow / (math.pi * CREMASCO_DIAMETER**2 / 4.0 * CREMASCO_VOID_FRACTION)
    injection = round(CREMASCO_PULSE_VOLUME / flow, 9)  # 30 s and 12 s
    # Film: Wilson and Geankoplis, k_f d_p / D_m = (1.09 / eps_b) (d_p u_s / D_m)^(1/3), with the superficial velocity.
    peclet = CREMASCO_PARTICLE_DIAMETER * velocity * CREMASCO_VOID_FRACTION / CREMASCO_FREE_DIFFUSIVITY
    film = 1.09 / CREMASCO_VOID_FRACTION * peclet ** (1.0 / 3.0) * CREMASCO_FREE_DIFFUSIVITY / CREMASCO_PARTICLE_DIAMETER
    return {
        "SimulationType": "SwingAdsorption",
        **column(f"Cremasco et al. (2001), NaCl pulse at {flow_label} mL/min", CREMASCO_TEMPERATURE, CREMASCO_LENGTH,
                 CREMASCO_DIAMETER, CREMASCO_VOID_FRACTION, CREMASCO_PARTICLE_DIAMETER, CREMASCO_PARTICLE_DENSITY, flow,
                 grid_points, 5.0),
        "ParticleTransport": {"Model": "HSDM", "RadialCells": radial_cells,
                              "FilmMassTransferCoefficient": {"NaCl": film}},
        "Components": [{
            "Name": "NaCl", "MolecularWeight": NACL_MOLAR_MASS,
            "LiquidPhaseConcentration": CREMASCO_FEED / NACL_MOLAR_MASS, "InitialLiquidPhaseConcentration": 0.0,
            "AxialDispersionCoefficient": CREMASCO_DISPERSIVITY * velocity,
            # Pore diffusion as the radial diffusion of the particle, D_p / R^2 = k / 15.
            "MassTransferCoefficient": 15.0 * CREMASCO_PORE_DIFFUSIVITY / (CREMASCO_PARTICLE_DIAMETER / 2.0) ** 2,
            # The salt in the pore water as a loading: q = eps_p c / rho_p.
            "PhysisorptionSites": [{"Type": "Henry",
                                    "Parameters": [CREMASCO_PARTICLE_POROSITY / CREMASCO_PARTICLE_DENSITY]}],
        }],
        "SwingAdsorptionPhases": [
            {"Name": "Injection", "Duration": injection},
            {"Name": "Elution", "Duration": CREMASCO_RUNS[flow_label] - injection,
             "LiquidPhaseConcentrations": {"NaCl": 0.0}},
        ],
    }


def bourneuf(quoted_capacity: bool) -> dict:
    bed_volume = math.pi * BOURNEUF_DIAMETER**2 / 4.0 * BOURNEUF_LENGTH
    particle_density = BOURNEUF_CARBON_MASS / (bed_volume * (1.0 - BOURNEUF_VOID_FRACTION))
    feed = BOURNEUF_FEED / MDEA_MOLAR_MASS  # mol/m3
    capacity, exponent = BOURNEUF_FREUNDLICH
    molar_mass_g = 1.0e3 * MDEA_MOLAR_MASS
    # Freundlich prefactor in mol/kg per (mol/m3)^exponent: Table 1, or through the quoted capacity at the feed.
    prefactor = (BOURNEUF_QUOTED_CAPACITY / MDEA_MOLAR_MASS / feed**exponent if quoted_capacity
                 else capacity * molar_mass_g ** (exponent - 1.0))
    label = "quoted capacity of 48.3 mg/g" if quoted_capacity else "Freundlich fit of Table 1"
    return {
        "SimulationType": "SwingAdsorption",
        **column(f"Bourneuf et al. (2016), MDEA feed and water wash, {label}", BOURNEUF_TEMPERATURE, BOURNEUF_LENGTH,
                 BOURNEUF_DIAMETER, BOURNEUF_VOID_FRACTION, BOURNEUF_PARTICLE_DIAMETER, particle_density, BOURNEUF_FLOW,
                 36, 180.0),
        "NumberOfCycles": 3,
        "ParticleTransport": {"Model": "LDF", "FilmMassTransferCoefficient": {"MDEA": BOURNEUF_FILM}},
        "Components": [{
            "Name": "MDEA", "MolecularWeight": MDEA_MOLAR_MASS,
            "LiquidPhaseConcentration": feed, "InitialLiquidPhaseConcentration": 0.0,
            "AxialDispersionCoefficient": BOURNEUF_DISPERSION,
            "MassTransferCoefficient": BOURNEUF_PARTICLE_RATE,
            "PhysisorptionSites": [{"Type": "Freundlich", "Parameters": [prefactor, 1.0 / exponent]}],
        }],
        "SwingAdsorptionPhases": [
            {"Name": "Feed", "Duration": BOURNEUF_FEED_TIME},
            {"Name": "Water wash", "Duration": BOURNEUF_WASH_TIME, "LiquidPhaseConcentrations": {"MDEA": 0.0}},
        ],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--clean", action="store_true",
                        help="delete simulations/ first, discarding any Ruptura output already there")
    arguments = parser.parse_args()

    if arguments.clean and SIMULATION_DIR.exists():
        shutil.rmtree(SIMULATION_DIR)

    simulations = {}
    for flow in SLANEY_RUNS:  # 72 cells and 24 radial cells as in the paper, and its refinement
        simulations[f"slaney_1995/pcp_breakthrough_{flow}mL_min_N72_shells24"] = slaney(flow, 72, 24)
    for flow in ("5.07", "6.15"):
        simulations[f"slaney_1995/pcp_breakthrough_{flow}mL_min_N108_shells36"] = slaney(flow, 108, 36)
    # The film coefficient that Eq. 6.18 of the thesis gives at 5.07 mL/min, in place of the tabulated one.
    correlation = slaney("5.07", 72, 24)
    correlation["ParticleTransport"]["FilmMassTransferCoefficient"]["PCP"] = 1.35e-5
    simulations["slaney_1995/pcp_breakthrough_5.07mL_min_N72_shells24_film_1.35e-5m_s"] = correlation
    simulations["crank_1975/sphere_uptake_biot_1_shells64"] = sphere_at_a_biot_number_of_one(64)
    for flow in CREMASCO_RUNS:  # baseline and refined grid
        simulations[f"cremasco_2001/nacl_pulse_{flow}mL_min_N48_shells10"] = cremasco(flow, 48, 10)
        simulations[f"cremasco_2001/nacl_pulse_{flow}mL_min_N96_shells20"] = cremasco(flow, 96, 20)
    simulations["bourneuf_2016/mdea_three_cycles_freundlich_table1"] = bourneuf(False)
    simulations["bourneuf_2016/mdea_three_cycles_capacity_48.3mg_g"] = bourneuf(True)

    for name, data in simulations.items():
        directory = SIMULATION_DIR / name
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "simulation.json").write_text(json.dumps(data, indent=4) + "\n")
    (SIMULATION_DIR / "index.json").write_text(json.dumps({"runs": list(simulations)}, indent=2) + "\n")
    print(f"wrote {len(simulations)} simulation directories to {SIMULATION_DIR}")


if __name__ == "__main__":
    main()
