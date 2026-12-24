import numpy as np
import pytest
from scipy.integrate import quad

from wingmdo import airfoil
from wingmdo.design import Design

X = np.linspace(0.0, 1.0, 101)


def test_bernstein_basis_sums_to_one() -> None:
    np.testing.assert_allclose(airfoil.bernstein(5, X).sum(axis=1), 1.0)


def test_surface_starts_and_ends_on_the_chord_line() -> None:
    design = Design.reference()
    surface = airfoil.surface(design.upper, X)
    assert surface.shape == (3, 101)
    np.testing.assert_allclose(surface[:, [0, -1]], 0.0, atol=1e-15)


def test_degree_elevation_keeps_the_shape() -> None:
    design = Design.reference()
    eight = airfoil.elevate(design.upper, 8)
    assert eight.shape == (3, 8)
    np.testing.assert_allclose(
        airfoil.surface(eight, X), airfoil.surface(design.upper, X), atol=1e-14
    )


def test_reference_thickness() -> None:
    design = Design.reference()
    thickness = airfoil.max_thickness(design.upper, design.lower)
    np.testing.assert_allclose(thickness, [0.1362, 0.0802, 0.1064], atol=2e-4)
    assert np.all(airfoil.thickness(design.upper, design.lower, X[1:-1]) > 0.0)


def test_box_area_matches_a_fine_trapezoid_sum() -> None:
    design = Design.reference()
    x = np.linspace(0.18, 0.58, 4001)
    expected = np.trapezoid(airfoil.thickness(design.upper, design.lower, x), x, axis=-1)
    np.testing.assert_allclose(
        airfoil.box_area(design.upper, design.lower, 0.18, 0.58), expected, rtol=1e-7
    )


def test_symmetric_airfoil_has_no_zero_lift_angle_and_no_moment() -> None:
    upper = np.array([0.17, 0.16, 0.15, 0.14, 0.15, 0.16])
    assert airfoil.zero_lift_angle(upper, -upper) == pytest.approx(0.0, abs=1e-15)
    assert airfoil.moment_quarter_chord(upper, -upper) == pytest.approx(0.0, abs=1e-15)


@pytest.mark.parametrize("section", [0, 1, 2])
def test_thin_airfoil_integrals_against_independent_quadrature(section: int) -> None:
    design = Design.reference()
    upper, lower = design.upper[section], design.lower[section]

    def camber(x: float) -> float:
        point = np.array([x])
        return float(0.5 * (airfoil.surface(upper, point)[0] + airfoil.surface(lower, point)[0]))

    def slope(theta: float) -> float:
        x, h = 0.5 * (1.0 - np.cos(theta)), 1e-6
        return (camber(min(x + h, 1.0)) - camber(max(x - h, 0.0))) / (
            min(x + h, 1.0) - max(x - h, 0.0)
        )

    zero_lift = (
        -quad(lambda t: slope(t) * (np.cos(t) - 1.0), 1e-4, np.pi - 1e-4, limit=400)[0] / np.pi
    )
    moment = (
        0.5
        * quad(lambda t: slope(t) * (np.cos(2 * t) - np.cos(t)), 1e-4, np.pi - 1e-4, limit=400)[0]
    )
    assert airfoil.zero_lift_angle(upper, lower) == pytest.approx(zero_lift, abs=2e-5)
    assert airfoil.moment_quarter_chord(upper, lower) == pytest.approx(moment, abs=2e-5)
    # Aft-cambered sections: negative zero-lift angle, nose-down moment.
    assert (
        airfoil.zero_lift_angle(upper, lower) < 0.0
        and airfoil.moment_quarter_chord(upper, lower) < 0.0
    )
