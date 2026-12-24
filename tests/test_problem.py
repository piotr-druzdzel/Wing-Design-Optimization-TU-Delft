import numpy as np
import pytest

from wingmdo import optimize, problem
from wingmdo.design import (
    LOWER,
    REFERENCE,
    REFERENCE_FUEL,
    REFERENCE_LIFT_TO_DRAG,
    REFERENCE_MTOW,
    UPPER,
    Design,
)
from wingmdo.experiments import bounds


def test_reference_fuel_is_the_breguet_fuel() -> None:
    assert problem.breguet_fuel(REFERENCE_LIFT_TO_DRAG, REFERENCE_MTOW) == pytest.approx(
        REFERENCE_FUEL, rel=1e-12
    )
    assert abs(REFERENCE_FUEL - 24_600.0) < 10.0


def test_better_aerodynamics_needs_less_fuel() -> None:
    assert problem.breguet_fuel(18.0, 89_000.0) < problem.breguet_fuel(16.0, 89_000.0)
    assert problem.breguet_fuel(16.0, 80_000.0) == pytest.approx(
        problem.breguet_fuel(16.0, 89_000.0) * 80 / 89
    )


def test_reference_aircraft_is_consistent_and_feasible() -> None:
    design = Design.reference()
    analysis = problem.analyse(design)
    np.testing.assert_allclose(problem.consistency(analysis), 0.0, atol=1e-6)
    margins = problem.margins(design)
    assert len(margins) == len(problem.CONSTRAINT_NAMES) == 58
    assert np.min(margins) > -1e-9
    assert analysis.lift_to_drag == pytest.approx(REFERENCE_LIFT_TO_DRAG, rel=1e-6)
    assert analysis.mtow == pytest.approx(REFERENCE_MTOW, rel=1e-9)


def test_calibration_closes_the_reference_mass() -> None:
    cal = problem.calibration()
    assert cal.rest_mass + cal.reference_wing_mass + REFERENCE_FUEL == pytest.approx(REFERENCE_MTOW)
    assert cal.rest_drag_area > 0.0


def test_repeated_substitution_finds_the_consistent_aircraft() -> None:
    start = Design.reference().with_coupling(14.0, 95_000.0, 28_000.0)
    consistent, passes = problem.converge(start)
    assert 5 < passes < 60
    np.testing.assert_allclose(consistent.x[-3:], REFERENCE[-3:], rtol=1e-6)
    np.testing.assert_allclose(problem.consistency(problem.analyse(consistent)), 0.0, atol=1e-9)


def test_a_violated_constraint_shows_as_a_negative_margin() -> None:
    x = REFERENCE.copy()
    x[2] = x[1] + 0.5  # tip chord of 0.5 m
    margins = dict(zip(problem.CONSTRAINT_NAMES, problem.margins(Design(x)), strict=True))
    assert margins["tip_chord_min"] == pytest.approx(-0.5)
    x = REFERENCE.copy()
    x[4:40] *= 0.7  # airfoils at 70 % of their thickness
    margins = dict(zip(problem.CONSTRAINT_NAMES, problem.margins(Design(x)), strict=True))
    assert margins["thickness_root_5"] == pytest.approx(0.7 - problem.MIN_THICKNESS_RATIO)
    assert margins["tank_volume"] < 0.0


def test_both_architectures_find_the_same_twist() -> None:
    """A small problem (only the two twist angles free) solved both ways."""
    lower, upper = bounds("twist")
    reference = Design.reference()
    idf = optimize.optimise_idf(reference, lower, upper, max_iterations=100)
    mdf = optimize.optimise_mdf(reference, lower, upper, max_iterations=100)
    assert idf.success and mdf.success
    assert idf.design.fuel < REFERENCE_FUEL - 100.0
    assert mdf.design.fuel == pytest.approx(idf.design.fuel, rel=2e-5)
    np.testing.assert_allclose(mdf.design.twist, idf.design.twist, atol=0.02)
    np.testing.assert_allclose(problem.consistency(problem.analyse(idf.design)), 0.0, atol=1e-6)
    assert np.min(problem.margins(idf.design)) > -1e-6
    assert np.all(idf.design.x >= LOWER - 1e-9) and np.all(idf.design.x <= UPPER + 1e-9)
    assert idf.history[0].fuel == pytest.approx(REFERENCE_FUEL)
    assert idf.history[-1].passes == idf.passes
