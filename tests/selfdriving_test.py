"""The self-driving laboratory: brain, robot input, analytics, and a small campaign through the Python interface."""

import csv
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip("scipy")

from ruptura.selfdriving import (Campaign, LayeredTwoBedPressureSwingCycle, MonolithCaptureStep,
                                 PressureSwingCycle, PurificationStep, SorptionEnhancedReactionCycle,
                                 TwoBedPressureSwingCycle, hypervolume, key_performance, monolith, pareto_front,
                                 propose_batch, reactor, step)
from ruptura.selfdriving.psa import GAS_CONSTANT, Robot

ROOT = Path(__file__).resolve().parents[1]
BASE_INPUT = ROOT / "examples" / "PSA-H2-activated-carbon" / "simulation.json"
TWO_BED_INPUT = ROOT / "examples" / "PSA-H2-activated-carbon-two-beds" / "simulation.json"
MONOLITH_INPUT = (ROOT / "validation" / "I-3.2.2_monoliths_stampi_bombelli" / "stampi-bombelli" / "dl_from_stampibombelli"
                  / "monolith_400ppm_2mmol" / "simulation.json")
TERNARY_INPUTS = ROOT / "validation" / "I-3.2.1_energy_balance_marx" / "marx2" / "ternary"
REACTOR_INPUT = (ROOT / "validation" / "III-3_self_driving_lab" / "Self-driving-lab-SEWGS-Stadler"
                 / "pilot_plant_chamber_base_case_8bar-1bar_523K" / "simulation.json")
LAYERED_INPUT = ROOT / "validation" / "III-3_self_driving_lab" / "Self-driving-lab-H2-PSA-layered-bed-Ahn" / "bed.json"


def test_pareto_front_and_hypervolume_of_a_known_set():
    points = np.array([[1.0, 3.0], [2.0, 2.0], [3.0, 1.0], [1.5, 1.5], [2.0, 1.0]])
    assert pareto_front(points).tolist() == [True, True, True, False, False]
    # The staircase of the front above (0, 0): 3 x 1 + 2 x (2 - 1) + 1 x (3 - 2); above (1, 1) only (2, 2) counts.
    assert hypervolume(points, np.zeros(2)) == pytest.approx(6.0)
    assert hypervolume(points, np.array([1.0, 1.0])) == pytest.approx(1.0)


def test_propose_batch_stays_in_the_cube_and_spreads_the_batch():
    rng = np.random.default_rng(1)
    inputs = rng.random((20, 3))
    objectives = np.column_stack([inputs[:, 0], 1.0 - inputs[:, 0] + 0.1 * inputs[:, 1]])
    constraint = 3.0 * inputs[:, 2]
    batch = propose_batch(inputs, objectives, constraint, 1.5, 4, rng)
    assert batch.shape == (4, 3)
    assert np.all((batch >= 0.0) & (batch <= 1.0))
    assert np.min(np.linalg.norm(batch[:, None, :] - batch[None, :, :], axis=-1) + np.eye(4)) > 1.0e-3
    # Two constraints, and a setup that still runs, which the batch avoids.
    pair = propose_batch(inputs, objectives, np.column_stack([constraint, inputs[:, 1]]), [1.5, 0.2], 2, rng,
                         pending=batch[:1])
    assert pair.shape == (2, 3) and np.min(np.linalg.norm(pair - batch[0], axis=-1)) > 1.0e-3


def test_propose_batch_without_a_constraint():
    rng = np.random.default_rng(2)
    inputs = rng.random((20, 3))
    objectives = np.column_stack([inputs[:, 0], 1.0 - inputs[:, 0] + 0.1 * inputs[:, 1]])
    batch = propose_batch(inputs, objectives, None, None, 3, rng)
    assert batch.shape == (3, 3) and np.all((batch >= 0.0) & (batch <= 1.0))


def test_cycle_input_has_the_five_steps_their_ramps_and_the_purge_flow():
    cycle = PressureSwingCycle(BASE_INPUT, product="H2")
    phases = cycle.simulation_input(cycle.baseline)["SwingAdsorptionPhases"]
    # Without backfill the cycle is the Skarstrom cycle, with 40 s ramps on the 1.2 m column between 10 and 1 bar.
    assert [phase["Name"] for phase in phases] == ["Pressurization", "Adsorption", "Blowdown", "Purge"]
    assert phases[0]["Duration"] == pytest.approx(40.0)
    assert phases[3]["ColumnEntranceVelocity"] == pytest.approx(0.08)
    assert phases[3]["GasPhaseMolFractions"] == {"H2": 1.0}

    setup = {**cycle.baseline, "backfill": 0.25, "length": 2.4}
    data = cycle.simulation_input(setup)
    backfill, pressurization = data["SwingAdsorptionPhases"][:2]
    # Four times the ramp time for twice the length; the diameter keeps the sorbent mass.
    assert backfill["Duration"] + pressurization["Duration"] == pytest.approx(160.0)
    assert backfill["Duration"] == pytest.approx(40.0)
    assert backfill["ClosedEnd"] == "FeedEnd" and pressurization["ClosedEnd"] == "ProductEnd"
    assert backfill["InletPressure"] == pytest.approx(1.0e5 + 0.25 * 9.0e5)
    assert data["Geometry"]["InternalDiameter"] == pytest.approx(0.025 / np.sqrt(2.0))
    assert data["BreakthroughIntegrator"] == "ROS34PW2" and data["ROS34PW2RelativeTolerance"] == 1.0e-5


def test_unit_cube_round_trip():
    cycle = PressureSwingCycle(BASE_INPUT)
    unit = cycle.to_unit([cycle.baseline])
    assert np.all((unit >= 0.0) & (unit <= 1.0))
    assert cycle.from_unit(unit)[0] == pytest.approx(cycle.baseline)


def test_key_performance_from_the_stream_amounts():
    # One component of each kind: helium (no feed), a strong adsorbate A, and the product H2, fed 0.5 / 0.5.
    data = {"Components": [{"Name": "Helium", "GasPhaseMolFraction": 0.0}, {"Name": "A", "GasPhaseMolFraction": 0.5},
                           {"Name": "H2", "GasPhaseMolFraction": 0.5}],
            "ColumnVoidFraction": 0.4, "ParticleDensity": 500.0,
            "SwingAdsorptionPhases": [{"Name": name} for name in ("Backfill", "Pressurization", "Adsorption", "Purge")]}

    def record(name, start, **streams):  # entered or left at z = 0 or z = L, per component
        amounts = [streams.get(key, [0.0, 0.0, 0.0]) for key in ("entered_0", "left_0", "entered_L", "left_L")]
        return SimpleNamespace(name=name + " (cycle 2)", start_time=start, end_time=start + 10.0,
                               stream_amounts=np.ravel(amounts).tolist(), gas_deviation=1.0e-3)

    cycle = [record("Backfill", 0.0, entered_L=[0.0, 0.0, 10.0]),
             record("Pressurization", 10.0, entered_0=[0.0, 25.0, 25.0]),
             record("Adsorption", 20.0, entered_0=[0.0, 200.0, 200.0], left_L=[0.0, 1.0, 180.0]),
             record("Purge", 30.0, entered_L=[0.0, 0.0, 40.0], left_0=[0.0, 224.0, 75.0])]
    kpis = key_performance(cycle + cycle, {"length": 1.0}, data, Robot(product="H2", purity_target=0.99))
    net = 180.0 - 40.0 - 10.0
    assert kpis["purity"] == pytest.approx(180.0 / 181.0)
    assert kpis["product_fraction_A"] == pytest.approx(1.0 / 181.0)
    assert kpis["recovery"] == pytest.approx(net / (200.0 + 25.0))
    assert kpis["productivity"] == pytest.approx(net / (0.6 * 500.0 * 40.0))
    assert kpis["backfill_to_feed"] == pytest.approx(10.0 / 400.0)
    assert kpis["cycle_time"] == pytest.approx(40.0)


def test_small_campaign_runs_resumes_and_rewrites_its_inputs(tmp_path):
    pytest.importorskip("ruptura._ruptura")
    cycle = PressureSwingCycle(BASE_INPUT, grid_points=12, maximum_cycles=2)
    campaign = Campaign(cycle, tmp_path / "campaign", rounds=1, batch_size=2, start_size=4, workers=4)
    rows = campaign.run(verbose=False)
    assert [int(row["round"]) for row in rows] == [0, 0, 0, 0, 1, 1]
    assert all(row["status"] in ("converged", "not_converged") for row in rows)
    assert 0.99 < float(rows[0]["purity"]) <= 1.0  # the baseline cycle
    # A finished campaign runs nothing more, and its inputs can be written again.
    assert campaign.run(verbose=False) == rows
    first = tmp_path / "campaign" / "round_00" / rows[0]["name"] / "simulation.json"
    before = first.read_text(encoding="utf-8")
    first.unlink()
    campaign.write_inputs()
    assert first.read_text(encoding="utf-8") == before
    assert json.loads((first.parent / "robot.json").read_text(encoding="utf-8"))["product"] == "H2"


def test_small_asynchronous_campaign_runs_and_resumes_its_pending_experiment(tmp_path):
    pytest.importorskip("ruptura._ruptura")
    cycle = PressureSwingCycle(BASE_INPUT, grid_points=12, maximum_cycles=2)
    campaign = Campaign(cycle, tmp_path / "campaign", rounds=1, batch_size=2, start_size=4, workers=4,
                        asynchronous=True)
    rows = campaign.run(verbose=False)
    assert [int(row["round"]) for row in rows] == [0, 0, 0, 0, 1, 1]
    assert all(row["status"] in ("converged", "not_converged") for row in rows)
    # An experiment left pending by an interruption runs again, at its setup.
    rows[-1].update(status="pending", purity="")
    with campaign.log.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    resumed = campaign.run(verbose=False)
    assert len(resumed) == 6 and resumed[-1]["status"] in ("converged", "not_converged")
    assert resumed[-1]["length"] == rows[-1]["length"] and resumed[-1]["purity"] != ""


def test_two_bed_input_sizes_its_valves_from_the_feed():
    cycle = TwoBedPressureSwingCycle(TWO_BED_INPUT)
    data = cycle.simulation_input({**cycle.baseline, "equalization": 0.3})
    phases = data["SwingAdsorptionPhases"]
    assert [phase["Name"] for phase in phases] == [
        "Pressurization A, blowdown B", "Adsorption A, purge B", "Equalization A to B",
        "Pressurization B, blowdown A", "Adsorption B, purge A", "Equalization B to A"]
    assert data["Columns"] == ["A", "B"] and data["Buffers"]["Tank"]["MaximumPressure"] == 1.0e6
    assert "InletPressure" not in data and data["OutletPressure"] == 1.0e5
    assert phases[0]["Duration"] == pytest.approx(40.0) and phases[1]["Duration"] == pytest.approx(30.0)
    # The product valve passes the feed flow at 2 % over the tank, the purge valve G times it between P_H and P_L.
    feed = data["ColumnVoidFraction"] * 0.03 * 1.0e6 / (GAS_CONSTANT * 298.0) * np.pi * 0.025 ** 2 / 4.0
    product, purge = phases[1]["Connections"]
    assert product["Conductance"] * 0.02e6 == pytest.approx(feed) and product["To"] == "Tank"
    assert purge["Conductance"] * 9.0e5 == pytest.approx(cycle.baseline["purge_to_feed"] * feed)
    assert purge["From"] == "A.ProductEnd" and purge["To"] == "B.ProductEnd"
    assert phases[2]["StopCriterion"]["Column"] == "B"
    assert phases[2]["StopCriterion"]["Value"] == pytest.approx(1.0e5 + 0.3 * 9.0e5)
    assert phases[4]["Columns"]["B"]["FeedEnd"] == {"Mode": "Velocity", "Velocity": 0.03, "Pressure": 1.0e6}
    # Without equalization it is the Skarstrom cycle on two beds.
    assert len(cycle.simulation_input(cycle.baseline)["SwingAdsorptionPhases"]) == 4
    assert "backfill_to_feed" not in cycle.result_columns() and "equalization" in cycle.variables
    assert cycle.name(3, {**cycle.baseline, "equalization": 0.3}).endswith("_EQ0.30")


def test_key_performance_of_two_beds_counts_what_reaches_the_tank():
    data = {"Columns": ["A", "B"],
            "Components": [{"Name": "Helium", "GasPhaseMolFraction": 0.0}, {"Name": "A", "GasPhaseMolFraction": 0.5},
                           {"Name": "H2", "GasPhaseMolFraction": 0.5}],
            "ColumnVoidFraction": 0.4, "ParticleDensity": 500.0, "SwingAdsorptionPhases": [{}, {}, {}, {}]}
    zero = [0.0, 0.0, 0.0]

    def record(phase, entered_0=zero, left_0=zero, entered_L=zero, left_L=zero):
        return SimpleNamespace(name=f"Phase {phase} (cycle 2)", start_time=10.0 * phase, end_time=10.0 * phase + 10.0,
                               stream_amounts=np.ravel([entered_0, left_0, entered_L, left_L]).tolist(),
                               gas_deviation=0.0)

    # Pressurization of one bed and blowdown of the other, then adsorption in it while it purges the other with 10 % of
    # what leaves it; the second half the other way round.
    cycle = []
    for half in (0, 1):
        pressurized = record(2 * half, entered_0=[0.0, 10.0, 10.0])
        blown_down = record(2 * half, left_0=[0.0, 8.0, 2.0])
        adsorbing = record(2 * half + 1, entered_0=[0.0, 200.0, 200.0], left_L=[0.0, 2.0, 180.0])
        purged = record(2 * half + 1, entered_L=[0.0, 0.2, 18.0], left_0=[0.0, 150.0, 40.0])
        cycle += [pressurized, blown_down, adsorbing, purged] if half == 0 else [blown_down, pressurized, purged,
                                                                                adsorbing]
    kpis = key_performance(cycle + cycle, {"length": 1.0}, data, Robot(product="H2", purity_target=0.99))
    product = 2.0 * (180.0 - 18.0)
    assert kpis["purity"] == pytest.approx(product / (product + 2.0 * 1.8))
    assert kpis["recovery"] == pytest.approx(product / 420.0)
    assert kpis["productivity"] == pytest.approx(product / (2.0 * 0.6 * 500.0 * 40.0))
    assert "backfill_to_feed" not in kpis
    # The purge takes back what the adsorption sent, up to rounding: no product, so no purity (B-PY-11).
    for purged in cycle:
        amounts = np.reshape(purged.stream_amounts, (4, 3))
        if amounts[2].any():
            amounts[2] = [0.0, 2.0 + 1.0e-13, 180.0 - 3.0e-13]
            purged.stream_amounts = amounts.ravel().tolist()
    kpis = key_performance(cycle + cycle, {"length": 1.0}, data, Robot(product="H2", purity_target=0.99))
    assert kpis["purity"] == 0.0 and abs(kpis["recovery"]) < 1.0e-12


def test_small_two_bed_campaign_runs(tmp_path):
    pytest.importorskip("ruptura._ruptura")
    cycle = TwoBedPressureSwingCycle(TWO_BED_INPUT, grid_points=12, maximum_cycles=2)
    rows = Campaign(cycle, tmp_path / "campaign", rounds=1, batch_size=2, start_size=4, workers=4).run(verbose=False)
    assert [int(row["round"]) for row in rows] == [0, 0, 0, 0, 1, 1]
    assert all(row["status"] in ("converged", "not_converged") for row in rows)
    assert 0.9 < float(rows[0]["purity"]) <= 1.0 and float(rows[0]["recovery"]) > 0.0  # the baseline cycle
    assert (tmp_path / "campaign" / "round_00" / rows[0]["name"] / "A" / "phases.data").exists()


def test_monolith_step_input_is_the_base_monolith_and_follows_the_setup():
    robot = MonolithCaptureStep(MONOLITH_INPUT)
    base = json.loads(MONOLITH_INPUT.read_text(encoding="utf-8"))
    data = robot.simulation_input(robot.baseline)
    # The baseline is the validated input of Stampi-Bombelli et al. at 2 mmol/s, as one phase that ends at 90 %.
    for key in ("ColumnVoidFraction", "ColumnEntranceVelocity", "ColumnLength"):
        assert data[key] == pytest.approx(base[key])
    assert data["Geometry"]["NumberOfChannels"] == 144
    carbon_dioxide, base_carbon_dioxide = data["Components"][1], base["Components"][1]
    for key in ("MassTransferCoefficient", "AxialDispersionCoefficient"):
        assert carbon_dioxide[key] == pytest.approx(base_carbon_dioxide[key])
    phase, = data["SwingAdsorptionPhases"]
    assert phase["StopCriterion"]["Value"] == pytest.approx(0.9 * 0.0004) and phase["TimeoutPolicy"] == "Error"
    assert data["SimulationType"] == "SwingAdsorption" and "SimulationTime" not in data

    # Twice the length at the same sorbent mass: half the channels and twice the velocity; thinner walls and narrower
    # channels shorten the diffusion paths, so that the mass-transfer coefficient rises.
    longer = robot.simulation_input({**robot.baseline, "length": 0.26})
    assert longer["Geometry"]["NumberOfChannels"] == 72
    assert longer["ColumnEntranceVelocity"] == pytest.approx(2.0 * base["ColumnEntranceVelocity"])
    finer = robot.simulation_input({**robot.baseline, "channel_width": 1.0e-3, "wall_thickness": 0.2e-3})
    assert finer["Components"][1]["MassTransferCoefficient"] > 1.5 * base_carbon_dioxide["MassTransferCoefficient"]
    assert finer["ColumnVoidFraction"] == pytest.approx(base["ColumnVoidFraction"])
    assert robot.name(7, robot.baseline) == "exp_007_F2.000mmols_stop0.90_L0.130m_w2.00mm_wall0.40mm"


def test_monolith_key_performance_from_the_stream_amounts():
    robot = MonolithCaptureStep(MONOLITH_INPUT)
    data = robot.simulation_input(robot.baseline)
    void, velocity = data["ColumnVoidFraction"], data["ColumnEntranceVelocity"]
    record = SimpleNamespace(start_time=0.0, end_time=2000.0,
                             stream_amounts=np.ravel([[4000.0, 2.0], [0.0, 0.0], [0.0, 0.0], [4000.0, 0.8]]).tolist())
    fields = SimpleNamespace(**{name: getattr(robot, name) for name in robot.robot_fields})
    kpis = monolith.key_performance([record], robot.baseline, data, fields)
    mass = (1.0 - void) * data["ParticleDensity"] * 0.13
    in_gas = 0.0004 * 101325.0 * void * 0.13 / (GAS_CONSTANT * 295.15)
    captured = 2.0 - 0.8 - in_gas
    assert kpis["productivity"] == pytest.approx(captured / (mass * 2000.0))
    assert kpis["capture"] == pytest.approx(captured / 2.0)
    # At 2 mmol/s the pressure drop is the measured 3200 Pa: the monolith is the base monolith.
    assert kpis["pressure_drop"] == pytest.approx(3200.0)
    assert kpis["blower_energy"] == pytest.approx(void * velocity * 3200.0 * 2000.0 / (0.5 * captured))
    assert kpis["sorbent_mass"] == pytest.approx(0.05782)
    assert "total_energy" not in kpis
    # Without measured drops, the Hagen-Poiseuille drop of the channels.
    fields.measured_pressure_drop = []
    channels = monolith.key_performance([record], robot.baseline, data, fields)
    assert channels["pressure_drop"] == pytest.approx(32.0 * 1.8e-5 * velocity * 0.13 / 0.002 ** 2)

    # With a regeneration, the cycle: the monolith is heated by 78 K per cycle, and the cycle lasts an hour longer.
    cycle = MonolithCaptureStep(MONOLITH_INPUT, regeneration_temperature=373.15)
    fields = SimpleNamespace(**{name: getattr(cycle, name) for name in cycle.robot_fields})
    kpis = monolith.key_performance([record], cycle.baseline, data, fields)
    assert kpis["regeneration_heat"] == pytest.approx(784.0 * 78.0 * mass / captured + 70000.0)
    assert kpis["total_energy"] == pytest.approx(kpis["blower_energy"] + kpis["regeneration_heat"])
    assert kpis["cycle_productivity"] == pytest.approx(captured / (mass * 5600.0))
    assert {"cycle_productivity", "total_energy"} <= set(cycle.result_columns())
    rows = [{"status": "finished", **{key: str(value) for key, value in kpis.items()}}]
    objectives, constraint, _ = cycle.scores(rows)
    assert objectives[0] == pytest.approx([np.log10(kpis["cycle_productivity"]), -np.log10(kpis["total_energy"])])
    assert constraint is None


def test_purification_step_input_is_that_of_the_experiment_at_its_conditions():
    robot = PurificationStep(TERNARY_INPUTS / "T15" / "simulation.json")
    # Experiment T23 of Marx et al.: 318 K, 10 bar, and three times the flow of T15, on the same column.
    stored = json.loads((TERNARY_INPUTS / "T23" / "simulation.json").read_text(encoding="utf-8"))
    data = robot.simulation_input({"temperature": 318.0, "pressure": 1.0e6,
                                   "feed_velocity": stored["ColumnEntranceVelocity"], "length": 1.2})
    for key in ("heatTransferGasSolid", "heatTransferGasWall"):
        assert data[key] == pytest.approx(stored[key], rel=2.0e-3)
    assert [component.get("MassTransferCoefficient") for component in data["Components"]] == [
        component.get("MassTransferCoefficient") for component in stored["Components"]]
    assert data["Geometry"] == stored["Geometry"] and data["Temperature"] == 318.0
    phase, = data["SwingAdsorptionPhases"]
    assert [entry["Component"] for entry in phase["StopCriterion"]["Any"]] == ["CO2", "N2"]
    assert all(entry["Value"] == pytest.approx(1.0e-3) for entry in phase["StopCriterion"]["Any"])
    # Twice the length at the sorbent mass of the column.
    longer = robot.simulation_input({**robot.baseline, "length": 2.4})
    assert longer["Geometry"]["InternalDiameter"] == pytest.approx(0.025 / np.sqrt(2.0))
    assert phase["Duration"] * 3.0 == pytest.approx(longer["SwingAdsorptionPhases"][0]["Duration"] / 2.0)


def test_purification_key_performance_from_the_stream_amounts():
    data = {"Components": [{"Name": "Helium", "GasPhaseMolFraction": 0.0}, {"Name": "A", "GasPhaseMolFraction": 0.5},
                           {"Name": "H2", "GasPhaseMolFraction": 0.5}],
            "ColumnVoidFraction": 0.4, "ParticleDensity": 500.0}
    record = SimpleNamespace(start_time=0.0, end_time=50.0, gas_deviation=1.0e-5, stream_amounts=np.ravel(
        [[0.0, 100.0, 100.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [80.0, 0.03, 60.0]]).tolist())
    kpis = step.key_performance([record], {"length": 2.0}, data, SimpleNamespace(product="H2"))
    assert kpis["purity"] == pytest.approx(60.0 / 60.03)  # free of the helium that filled the column
    assert kpis["product_fraction_A"] == pytest.approx(0.03 / 60.03)
    assert kpis["recovery"] == pytest.approx(0.6)
    assert kpis["productivity"] == pytest.approx(60.0 / (0.6 * 500.0 * 2.0 * 50.0))


def test_reaction_cycle_input_vents_the_regeneration_at_its_pressure():
    robot = SorptionEnhancedReactionCycle(REACTOR_INPUT)
    base = json.loads(REACTOR_INPUT.read_text(encoding="utf-8"))
    data = robot.simulation_input(robot.baseline)
    adsorption, regeneration = data["SwingAdsorptionPhases"]
    assert adsorption["StopCriterion"]["Value"] == 0.05 and adsorption["StopCriterion"]["Component"] == "CO2"
    assert adsorption["MinimumDuration"] == pytest.approx(0.3 / robot.baseline["feed_velocity"])
    # Half the molar flow of the feed as purge gas, entering above 1 bar by its Ergun pressure drop (12 kPa).
    assert regeneration["InletPressure"] == pytest.approx(1.1217e5, rel=1.0e-3)
    assert regeneration["ColumnEntranceVelocity"] * regeneration["InletPressure"] == pytest.approx(
        0.5 * robot.baseline["feed_velocity"] * 8.0e5)
    assert data["Reactions"] == base["Reactions"] and data["ColumnSections"] == base["ColumnSections"]
    assert data["CyclicSteadyState"] == {"Tolerance": 2.0e-3}

    # Three times the length at the mass of solids, and four times the catalyst.
    setup = {**robot.baseline, "length": 0.9, "catalyst_fraction": 0.2}
    longer = robot.simulation_input(setup)
    assert [section.get("Length") for section in longer["ColumnSections"]] == pytest.approx([0.225, None, 0.675])
    assert longer["Geometry"]["InternalDiameter"] == pytest.approx(base["Geometry"]["InternalDiameter"] / np.sqrt(3.0))
    assert longer["Reactions"][0]["Kinetics"]["ForwardRateCoefficient"]["Value"] == pytest.approx(
        4.0 * base["Reactions"][0]["Kinetics"]["ForwardRateCoefficient"]["Value"])
    assert longer["Adsorbents"][0]["ParticleDensity"] == pytest.approx(0.8 * base["Adsorbents"][1]["ParticleDensity"])
    assert robot.name(3, setup) == "exp_003_vf0.0505ms_PF0.500_treg190s_L0.900m_wcat0.200"


def test_reaction_cycle_key_performance_from_the_stream_amounts():
    robot = SorptionEnhancedReactionCycle(REACTOR_INPUT)
    data = robot.simulation_input(robot.baseline)
    zero = [0.0] * 5  # N2, CO, CO2, H2, H2O

    def record(start, end, entered, left, adsorbed):
        return SimpleNamespace(start_time=start, end_time=end, stream_amounts=np.ravel([entered, zero, zero, left]),
                               adsorbed_at_start=adsorbed[0], adsorbed_at_end=adsorbed[1], pressure_at_zero=1.1e5,
                               pressure_at_length=1.0e5)

    cycle = [record(0.0, 40.0, [15.0, 45.0, 0.0, 0.0, 90.0], [15.0, 0.5, 0.5, 36.0, 40.0],
                    ([0.0, 0.0, 20.0, 0.0, 0.0], [0.0, 0.0, 60.0, 0.0, 0.0])),
             record(40.0, 240.0, [216.0, 0.0, 0.0, 0.0, 144.0], [216.0, 0.0, 40.0, 4.0, 190.0],
                    ([0.0, 0.0, 60.0, 0.0, 0.0], [0.0, 0.0, 20.0, 0.0, 0.0]))]
    fields = SimpleNamespace(**{name: getattr(robot, name) for name in robot.robot_fields})
    kpis = reactor.key_performance(cycle + cycle, robot.baseline, data, fields)
    solids = 1096.0 * 0.3  # kg/m^2, the bulk density of Table 2 of Stadler et al.
    assert kpis["productivity"] == pytest.approx(36.0 / (solids * 240.0))
    assert kpis["product_per_purge"] == pytest.approx(36.0 / 360.0)
    assert kpis["yield"] == pytest.approx(0.8)
    assert kpis["by_product_fraction"] == pytest.approx(0.5 / 52.0)  # of the product gas without the steam
    assert kpis["working_capacity"] == pytest.approx(40.0 / (solids * (1.0 - 0.25 * 0.05)))
    assert kpis["chambers"] == pytest.approx(6.0)


@pytest.mark.parametrize("make, columns", [
    (lambda: MonolithCaptureStep(MONOLITH_INPUT, grid_points=10), ("productivity", "blower_energy")),
    (lambda: PurificationStep(TERNARY_INPUTS / "T15" / "simulation.json", grid_points=15), ("productivity", "recovery")),
    (lambda: SorptionEnhancedReactionCycle(REACTOR_INPUT, maximum_cycles=2), ("productivity", "product_per_purge")),
])
def test_small_campaigns_of_the_step_and_reactor_robots_run(tmp_path, make, columns):
    pytest.importorskip("ruptura._ruptura")
    robot = make()
    rows = Campaign(robot, tmp_path / "campaign", rounds=1, batch_size=2, start_size=4, workers=4).run(verbose=False)
    assert [int(row["round"]) for row in rows] == [0, 0, 0, 0, 1, 1]
    assert rows[0]["status"] in ("finished", "converged", "not_converged")  # the baseline
    assert all(float(rows[0][column]) > 0.0 for column in columns)
    experiment = tmp_path / "campaign" / "round_00" / rows[0]["name"]
    assert json.loads((experiment / "robot.json").read_text(encoding="utf-8"))["analytics"] == robot.analytics


def test_layered_two_bed_input_splits_the_column_and_weighs_the_heat_capacity():
    # The bed of Ahn et al. (2012): activated carbon at the feed end, zeolite 5A above it.
    cycle = LayeredTwoBedPressureSwingCycle(LAYERED_INPUT, layer_heat_capacities=(1046.0, 920.48))
    setup = {**cycle.baseline, "length": 2.0, "first_layer_share": 0.7, "equalization": 0.5}
    data = cycle.simulation_input(setup)
    carbon, zeolite = data["Adsorbents"]
    assert carbon["Name"] == "activated-carbon" and zeolite["Name"] == "zeolite-5A"
    assert carbon["AdsorbentLength"] == pytest.approx(1.4) and zeolite["AdsorbentLength"] == pytest.approx(0.6)
    masses = np.array([0.7 * 0.567 * 850.0, 0.3 * 0.643 * 1160.0])
    assert data["heatCapacitySolid"] == pytest.approx(masses @ [1046.0, 920.48] / masses.sum())
    # The cycle is that of two beds: twice the length at the bed volume of the base input.
    assert data["Columns"] == ["A", "B"] and len(data["SwingAdsorptionPhases"]) == 6
    assert data["Geometry"]["InternalDiameter"] == pytest.approx(0.035 / np.sqrt(2.0))
    assert "first_layer_share" in cycle.variables and cycle.name(1, setup).endswith("_EQ0.50_S0.70")
    # Without heat capacities of the layers, that of the base input stays.
    plain = LayeredTwoBedPressureSwingCycle(LAYERED_INPUT).simulation_input(setup)
    assert plain["heatCapacitySolid"] == json.loads(LAYERED_INPUT.read_text(encoding="utf-8"))["heatCapacitySolid"]


def test_key_performance_of_layers_takes_the_sorbent_of_both():
    data = {"Columns": ["A", "B"],
            "Components": [{"Name": "A", "GasPhaseMolFraction": 0.5}, {"Name": "H2", "GasPhaseMolFraction": 0.5}],
            "ColumnVoidFraction": 0.4, "ParticleDensity": 500.0, "SwingAdsorptionPhases": [{}, {}],
            "Adsorbents": [{"ColumnVoidFraction": 0.4, "ParticleDensity": 500.0, "AdsorbentLength": 0.7},
                           {"ColumnVoidFraction": 0.5, "ParticleDensity": 1000.0, "AdsorbentLength": 0.3}]}
    zero = [0.0, 0.0]

    def record(phase, entered_0=zero, left_L=zero):
        return SimpleNamespace(name=f"Phase {phase}", start_time=10.0 * phase, end_time=10.0 * phase + 10.0,
                               stream_amounts=np.ravel([entered_0, zero, zero, left_L]).tolist(), gas_deviation=0.0)

    cycle = [record(0, [100.0, 100.0], [1.0, 90.0]), record(0), record(1), record(1, [100.0, 100.0], [1.0, 90.0])]
    kpis = key_performance(cycle, {"length": 1.0}, data, Robot(product="H2", purity_target=0.99))
    sorbent = 2.0 * (0.6 * 500.0 * 0.7 + 0.5 * 1000.0 * 0.3)
    assert kpis["productivity"] == pytest.approx(180.0 / (sorbent * 20.0))
    assert kpis["recovery"] == pytest.approx(0.9)


def test_an_input_with_optimization_runs_as_a_campaign_of_the_core(tmp_path, monkeypatch):
    import ruptura

    # The isothermal Skarstrom cycle of T15 on 10 cells, with the time of adsorption and purge and the purge velocity
    # to optimize: four start experiments and one batch of two.
    data = json.loads((ROOT / "tests" / "data" / "marx_t15_reference_settings.json").read_text(encoding="utf-8"))
    del data["SimulationTime"]
    data.update(SimulationType="SwingAdsorption", BreakthroughIntegrator="ROS34PW2", NumberOfGridPoints=10,
                energyBalance=False, InletPressure=1.0e5, WriteInterval=1000.0, NumberOfCycles=3)
    closed = lambda pressure: {"Name": "ProductEnd closed", "ClosedEnd": "ProductEnd", "InletPressure": pressure,
                               "Duration": 30.0, "PressureRamp": {"Shape": "Linear", "TimeConstant": 20.0}}
    time = {"Value": 60.0, "Optimize": [30.0, 90.0], "Name": "time"}
    data["SwingAdsorptionPhases"] = [
        closed(1.0e6),
        {"Name": "Adsorption", "InletPressure": 1.0e6, "ColumnEntranceVelocity": 0.03, "Duration": time},
        closed(1.0e5),
        {"Name": "Purge", "InletPressure": 1.0e5, "FlowDirection": "Reverse", "GasPhaseMolFractions": "Adsorption",
         "ColumnEntranceVelocity": {"Value": 0.05, "Optimize": [0.02, 0.2, "Log"], "Name": "purge"}, "Duration": time}]
    data["Performance"] = {"Product": "H2"}
    data["Optimization"] = {"Objectives": ["Productivity", "Recovery"], "Constraint": {"Purity": 0.9}, "Rounds": 1,
                            "BatchSize": 2, "StartSize": 4, "Workers": 2, "Seed": 7}
    monkeypatch.chdir(tmp_path)
    Path("simulation.json").write_text(json.dumps(data), encoding="utf-8")

    optimization = ruptura.load_simulation("simulation.json")
    optimization.run()
    assert optimization.variables == ["time", "purge"]
    assert [experiment.round for experiment in optimization.experiments] == [0, 0, 0, 0, 1, 1]
    assert optimization.experiments[0].setup == [60.0, 0.05]
    assert all(experiment.status == "finished" for experiment in optimization.experiments)
    assert any(optimization.front())
    rows = Path("experiments.csv").read_text(encoding="utf-8").splitlines()
    assert rows[0] == "index,round,status,time,purge,Purity,Recovery,Productivity,Heat,Work" and len(rows) == 7

    # The first experiment is the input at its Values: its directory runs by itself to the same performance, with the
    # purity, recovery, and productivity of a Skarstrom cycle on this column.
    monkeypatch.chdir(tmp_path / "round_00" / "experiment_000")
    swing = ruptura.load_simulation("simulation.json")
    swing.run()
    purity, recovery, productivity, heat, work = swing.performance()
    assert list(swing.performance()) == list(optimization.experiments[0].performance)
    assert 0.9 < purity < 1.0 and 0.2 < recovery < 0.6 and 1.0e-3 < productivity < 3.0e-3 and heat == work == 0.0
