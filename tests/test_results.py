"""The stored results must still be what the current code computes."""

import itertools
from typing import Any

import numpy as np
import pytest

from wingmdo import aero, experiments, problem
from wingmdo.design import LOWER, N_GEOMETRY, REFERENCE, REFERENCE_FUEL, UPPER, Design


def stored_optima() -> list[tuple[str, dict[str, Any]]]:
    runs = [(f"freedom:{key}", run) for key, run in experiments.read("freedoms")["runs"].items()]
    runs += [(f"start:{run['label']}", run) for run in experiments.read("starts")["runs"]]
    runs += [(f"architecture:{key}", run) for key, run in experiments.read("architectures").items()]
    return runs


OPTIMA = stored_optima()


@pytest.mark.parametrize(("name", "run"), OPTIMA, ids=[name for name, _ in OPTIMA])
def test_stored_optimum_is_a_consistent_feasible_aircraft(name: str, run: dict[str, Any]) -> None:
    design = Design(np.array(run["x"]))
    analysis = problem.analyse(design)
    assert run["success"], run["message"]
    np.testing.assert_allclose(problem.consistency(analysis), 0.0, atol=1e-7)
    assert np.min(problem.margins(design)) > -1e-7
    assert np.all(design.x >= LOWER - 1e-9 * np.abs(LOWER)) and np.all(
        design.x <= UPPER + 1e-9 * np.abs(UPPER)
    )
    assert design.fuel == pytest.approx(run["fuel"], rel=1e-6)
    assert analysis.lift_to_drag == pytest.approx(run["lift_to_drag"], rel=1e-6)
    assert analysis.wing_mass == pytest.approx(run["wing_mass"], rel=1e-6)
    assert design.planform.span == pytest.approx(run["span"], rel=1e-6)
    assert run["fuel"] < REFERENCE_FUEL


def test_reference_result() -> None:
    reference = experiments.read("reference")
    np.testing.assert_allclose(reference["x"][:N_GEOMETRY], REFERENCE[:N_GEOMETRY], rtol=1e-12)
    assert reference["fuel"] == pytest.approx(REFERENCE_FUEL, rel=1e-6)
    assert reference["lift_to_drag"] == pytest.approx(16.0, rel=1e-6)
    assert reference["fuel_without_wave_drag"] == pytest.approx(
        experiments.fuel_without_wave_drag(), rel=1e-6
    )
    assert reference["calibration"]["wing_mass"] == pytest.approx(
        problem.calibration().reference_wing_mass, rel=1e-6
    )


def test_each_run_frees_only_its_own_variables() -> None:
    runs = {key: np.array(run["x"]) for key, run in experiments.read("freedoms")["runs"].items()}
    assert list(runs) == [key for key, _ in experiments.FREEDOMS]
    np.testing.assert_allclose(
        runs["twist"][:40], REFERENCE[:40], rtol=1e-6
    )  # planform and airfoils frozen
    np.testing.assert_allclose(runs["airfoils"][:4], REFERENCE[:4], rtol=1e-6)  # planform frozen
    np.testing.assert_allclose(
        runs["planform"][4:40], REFERENCE[4:40], rtol=1e-6
    )  # airfoils frozen
    assert not np.allclose(runs["airfoils"][4:40], REFERENCE[4:40])
    assert not np.allclose(runs["planform"][:4], REFERENCE[:4])
    assert 2.0 * runs["gate"][3] <= experiments.GATE_SPAN + 1e-9
    assert "semi_span" in experiments.freedom("gate")["at_upper_bound"]  # at the gate limit
    assert [experiments.freedom(key)["free_geometry_variables"] for key in runs] == [
        2,
        38,
        6,
        42,
        42,
    ]
    assert all(x[40] == 0.0 for x in runs.values())  # the root twist is fixed
    for key in runs:
        lower, upper = experiments.bounds(key)
        assert np.all(runs[key] >= lower - 1e-6 * np.abs(lower)) and np.all(
            runs[key] <= upper + 1e-6 * np.abs(upper)
        )


def test_more_freedom_never_costs_fuel() -> None:
    fuel = {key: run["fuel"] for key, run in experiments.read("freedoms")["runs"].items()}
    for smaller, larger in (
        ("twist", "airfoils"),
        ("twist", "planform"),
        ("airfoils", "full"),
        ("planform", "full"),
        ("gate", "full"),
    ):
        assert fuel[larger] <= fuel[smaller] + 1.0
    assert fuel["gate"] <= fuel["airfoils"] + 1.0


def test_starts_are_scattered_and_end_together() -> None:
    runs = experiments.read("starts")["runs"]
    assert len(runs) == 1 + experiments.N_STARTS
    starts = np.array([run["start"]["x"][:N_GEOMETRY] for run in runs[1:]])
    assert np.all(np.std(starts[:, :4], axis=0) > 0.1)  # the planforms really differ
    fuel = np.array([run["fuel"] for run in runs])
    assert np.ptp(fuel) / fuel.mean() < 1e-3


def test_architectures_agree() -> None:
    data = experiments.read("architectures")
    assert data["mdf"]["fuel"] == pytest.approx(data["idf"]["fuel"], rel=5e-4)
    assert data["mdf"]["passes"] > 3 * data["idf"]["passes"]
    assert data["idf"]["history"][0]["fuel"] == pytest.approx(REFERENCE_FUEL, rel=1e-6)
    assert data["idf"]["history"][-1]["fuel"] == pytest.approx(data["idf"]["fuel"], rel=1e-6)
    assert all(a["passes"] <= b["passes"] for a, b in itertools.pairwise(data["mdf"]["history"]))


def test_wave_drag_sensitivity() -> None:
    variants = experiments.read("sensitivity")["wave_drag"]
    assert [variant["factor"] for variant in variants] == [10.0, 20.0, 40.0]
    assert all(variant["success"] for variant in variants)
    # More wave drag on the reference means more to gain.
    fuel = [variant["fuel"] for variant in variants]
    assert fuel[0] > fuel[1] > fuel[2]
    assert variants[1]["fuel"] == pytest.approx(experiments.freedom("full")["fuel"], rel=1e-9)
    assert aero.SETTINGS.wave_drag_factor == 20.0
    # Lock's law is linear in its constant: at the same design the wave drag doubles.
    assert variants[2]["reference_cd_wave"] == pytest.approx(
        2.0 * variants[1]["reference_cd_wave"], rel=1e-6
    )
    assert variants[0]["reference_cd_wave"] == pytest.approx(
        0.5 * variants[1]["reference_cd_wave"], rel=1e-6
    )


@pytest.mark.parametrize("position", [0, 2])
def test_wave_drag_variant_is_a_consistent_feasible_aircraft(position: int) -> None:
    """The optima for the other two constants, analysed again with their constant set."""
    variant = experiments.read("sensitivity")["wave_drag"][position]
    aero.SETTINGS.wave_drag_factor = variant["factor"]
    problem.calibration.cache_clear()
    try:
        design = Design(np.array(variant["x"]))
        analysis = problem.analyse(design)
        np.testing.assert_allclose(problem.consistency(analysis), 0.0, atol=1e-7)
        assert np.min(problem.margins(design)) > -1e-7
        assert problem.analyse(Design.reference()).lift_to_drag == pytest.approx(16.0, rel=1e-6)
        assert problem.calibration().reference_wing_drag == pytest.approx(
            variant["reference_wing_drag"], rel=1e-6
        )
    finally:
        aero.SETTINGS.wave_drag_factor = aero.Settings().wave_drag_factor
        problem.calibration.cache_clear()
    assert problem.calibration().reference_wing_drag == pytest.approx(
        experiments.read("reference")["calibration"]["wing_drag"], rel=1e-6
    )


def test_relaxed_sweep_bound() -> None:
    relaxed = experiments.read("sensitivity")["relaxed_sweep"]
    full = experiments.freedom("full")
    design = Design(np.array(relaxed["x"]))
    assert relaxed["success"]
    np.testing.assert_allclose(problem.consistency(problem.analyse(design)), 0.0, atol=1e-7)
    assert np.min(problem.margins(design)) > -1e-7
    assert relaxed["tip_bound"] == experiments.RELAXED_TIP_BOUND == 0.7
    assert (
        design.x[2] >= 0.7 * REFERENCE[2] - 1e-9 and design.x[2] < LOWER[2]
    )  # beyond the ordinary bound
    assert relaxed["fuel"] < full["fuel"]
    assert relaxed["sweep_quarter_chord_outboard_deg"] < full["sweep_quarter_chord_outboard_deg"]


def test_what_ifs_are_recomputable() -> None:
    data = experiments.read("sensitivity")
    full = Design(np.array(experiments.freedom("full")["x"]))
    assert experiments.with_reference_airfoils(full)["wing_mass"] == pytest.approx(
        data["optimum_with_reference_airfoils"]["wing_mass"], rel=1e-6
    )
    offset = experiments.reference_mass_offset()
    assert offset == pytest.approx(data["reference_mass"]["offset"], rel=1e-6)
    for key, stored_design in data["reference_mass"]["designs"].items():
        design = Design(np.array(experiments.freedom(key)["x"]))
        fresh = experiments.with_mass_offset(design, offset)
        assert fresh["fuel"] == pytest.approx(stored_design["fuel"], rel=1e-6)
        assert fresh["wing_mass"] == pytest.approx(stored_design["wing_mass"], rel=1e-6)
        assert fresh["fuel"] > design.fuel  # more fixed mass, more fuel
        assert experiments.with_mass_offset(design, 0.0)["fuel"] == pytest.approx(
            design.fuel, rel=1e-6
        )
    again = experiments.what_ifs(experiments.read("freedoms")["runs"], data["wave_drag"])
    both = data["reference_mass"]["with_lowest_wave_drag_constant"]
    assert again["reference_mass"]["with_lowest_wave_drag_constant"]["fuel"] == pytest.approx(
        both["fuel"], rel=1e-6
    )
    assert both["fuel"] > data["wave_drag"][0]["fuel"]
    assert both["fuel"] > data["reference_mass"]["designs"]["full"]["fuel"]
    assert aero.SETTINGS.wave_drag_factor == 20.0
    stored = data["aerodynamic_twist"]
    twist = again["aerodynamic_twist"]
    assert stored["success"] and twist["success"]
    np.testing.assert_allclose(twist["twist_deg"], stored["twist_deg"], atol=2e-3)
    assert twist["fuel"] == pytest.approx(stored["fuel"], rel=1e-6)
    assert twist["wing_mass"] == pytest.approx(stored["wing_mass"], rel=1e-5)


def test_stored_validation_matches_the_models() -> None:
    """The distinct recorded designs, a sample of them evaluated again."""
    data = experiments.read("validation")
    designs, recorded_ratio, recorded_mass = experiments.recorded_evaluations()
    distinct = experiments.distinct_designs(designs)
    assert data["n_recorded"] == len(designs) == 1563
    assert data["n_distinct_designs"] == len(distinct)
    with_mass = distinct[np.isfinite(recorded_mass[distinct])]
    with_ratio = distinct[np.isfinite(recorded_ratio[distinct])]
    assert data["wing_mass"]["n"] == len(with_mass) and data["lift_to_drag"]["n"] == len(with_ratio)
    for position in range(0, len(with_mass), 13):
        design = Design(designs[with_mass[position]])
        assert problem.wing_box(design, design.mtow).wing_mass == pytest.approx(
            data["wing_mass"]["model"][position], rel=1e-6
        )
        assert recorded_mass[with_mass[position]] == pytest.approx(
            data["wing_mass"]["recorded"][position], rel=1e-6
        )
    for position in range(0, len(with_ratio), 7):
        design = Design(designs[with_ratio[position]])
        ratio, _, _ = problem.lift_to_drag(design, design.mtow, design.fuel)
        assert ratio == pytest.approx(data["lift_to_drag"]["model"][position], rel=1e-6)
    for key in ("wing_mass", "lift_to_drag"):
        part = data[key]
        assert (
            part["others"]["n"] + part["near_last"]["n"] == part["n"] == len(part["is_near_last"])
        )
        assert sum(part["is_near_last"]) == part["near_last"]["n"]


def test_distinct_designs_are_not_steps_or_repeats_of_earlier_evaluations() -> None:
    designs, _, _ = experiments.recorded_evaluations()
    distinct = experiments.distinct_designs(designs)
    inputs = np.delete(designs, N_GEOMETRY, axis=1)
    assert distinct[0] == 0 and np.all(np.diff(distinct) > 0)
    for i in distinct[1:]:
        changed = np.sum(
            np.abs(inputs[:i] - inputs[i])
            > experiments.SAME_INPUT * np.maximum(1.0, np.abs(inputs[i])),
            axis=1,
        )
        assert changed.min() > 1
    # ... and every evaluation left out is a repeat or a one-variable step of an earlier one.
    left_out = np.setdiff1d(np.arange(len(designs)), distinct)
    for i in left_out[::37]:
        changed = np.sum(
            np.abs(inputs[:i] - inputs[i])
            > experiments.SAME_INPUT * np.maximum(1.0, np.abs(inputs[i])),
            axis=1,
        )
        assert changed.min() <= 1
    assert len(distinct) < 0.1 * len(designs)


def test_designs_near_the_last_recorded_one() -> None:
    designs, _, _ = experiments.recorded_evaluations()
    case = experiments._case_design()
    close = experiments.near(designs, case)
    assert close[-1] and not close[0]
    np.testing.assert_allclose(designs[-1, :N_GEOMETRY], case[:N_GEOMETRY], rtol=1e-6)


def test_steps_in_one_airfoil_coefficient() -> None:
    designs, recorded, _ = experiments.recorded_evaluations()
    pairs = experiments.coefficient_steps(designs, recorded)
    assert len(pairs) == experiments.read("validation")["lift_to_drag"]["coefficient_steps"]["n"]
    assert len({i for i, _ in pairs}) == len(pairs)  # every step once
    inputs = np.delete(designs, N_GEOMETRY, axis=1)
    for i, j in pairs[::29]:
        differs = np.flatnonzero(
            np.abs(inputs[i] - inputs[j])
            > experiments.SAME_INPUT * np.maximum(1.0, np.abs(inputs[i]))
        )
        assert j < i and len(differs) == 1 and 4 <= differs[0] < 40
