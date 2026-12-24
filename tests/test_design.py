import numpy as np
import pytest

from wingmdo import airfoil
from wingmdo.design import (
    KINK_ETA,
    LOWER,
    N_VARIABLES,
    NAMES,
    REFERENCE,
    REFERENCE_AREA,
    SCALE,
    UPPER,
    Design,
)


def test_vector_layout() -> None:
    assert len(NAMES) == len(set(NAMES)) == N_VARIABLES
    assert REFERENCE.shape == LOWER.shape == UPPER.shape == SCALE.shape == (N_VARIABLES,)
    assert np.all(LOWER <= REFERENCE) and np.all(REFERENCE <= UPPER)


def test_wrong_length_is_rejected() -> None:
    with pytest.raises(ValueError, match="46 values"):
        Design(np.zeros(45))


def test_reference_planform() -> None:
    planform = Design.reference().planform
    assert planform.area == pytest.approx(REFERENCE_AREA, rel=1e-6)
    assert planform.span == pytest.approx(33.9)
    # The inboard trailing edge is unswept: root and kink trailing edges share one x.
    trailing = planform.x_le + planform.chord
    assert trailing[0] == pytest.approx(trailing[1])
    assert np.degrees(planform.sweep(0.25)[1]) == pytest.approx(25.06, abs=0.01)


def test_named_parts_point_into_the_vector() -> None:
    design = Design.reference()
    assert design.upper.shape == design.lower.shape == (3, 6)
    assert design.upper[1, 0] == REFERENCE[16]
    assert design.lower[2, 5] == REFERENCE[39]
    assert design.with_coupling(17.0, 8e4, 2e4).x[-3:].tolist() == [17.0, 8e4, 2e4]


def test_section_shape_matches_the_stations_and_is_a_ruled_surface() -> None:
    design = Design.reference()
    upper, lower = design.section_coefficients(np.array([0.0, KINK_ETA, 1.0]))
    np.testing.assert_allclose(upper, design.upper)
    np.testing.assert_allclose(lower, design.lower)
    # Halfway along the outer panel the surface height is the mean of kink and tip heights.
    eta = np.array([0.5 * (KINK_ETA + 1.0)])
    x = np.linspace(0.05, 0.95, 7)
    chord = design.planform.chord
    mid_upper, _ = design.section_coefficients(eta)
    height = airfoil.surface(mid_upper[0], x) * design.planform.chord_at(eta)[0]
    expected = 0.5 * (
        airfoil.surface(design.upper[1], x) * chord[1]
        + airfoil.surface(design.upper[2], x) * chord[2]
    )
    np.testing.assert_allclose(height, expected, rtol=1e-12)


def test_twist_is_linear_between_stations() -> None:
    x = REFERENCE.copy()
    x[40:43] = [0.0, -2.0, -5.0]
    twist = Design(x).twist_at(np.array([0.0, 0.185, 0.37, 0.685, 1.0]))
    np.testing.assert_allclose(twist, [0.0, -1.0, -2.0, -3.5, -5.0])
