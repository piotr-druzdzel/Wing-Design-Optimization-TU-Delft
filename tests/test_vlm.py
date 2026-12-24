import numpy as np
import pytest

from wingmdo import vlm
from wingmdo.design import KINK_ETA, Design


def plain_wing(n: int, semi_span: float, chord: float, sweep_deg: float) -> vlm.Lattice:
    edges = np.linspace(0.0, 1.0, n + 1)
    centres = 0.5 * (edges[1:] + edges[:-1])
    tangent = np.tan(np.radians(sweep_deg))
    return vlm.Lattice(
        eta=centres,
        y=centres * semi_span,
        width=np.diff(edges) * semi_span,
        chord=np.full(n, chord),
        x_quarter=centres * semi_span * tangent + 0.25 * chord,
        y_edge=edges * semi_span,
        x_quarter_edge=edges * semi_span * tangent + 0.25 * chord,
        x_control=centres * semi_span * tangent + 0.75 * chord,
    )


def test_textbook_swept_wing() -> None:
    """The worked vortex-lattice example of Bertin and Smith, Aerodynamics for Engineers:
    aspect ratio 5, 45 degrees of sweep, four panels per half-wing give a lift-curve slope
    of 3.443 per radian."""
    result = vlm.solve(plain_wing(4, 0.5, 0.2, 45.0), np.zeros(4), 1.0, 0.0, area=0.2)
    assert 1.0 / result.alpha == pytest.approx(3.443, abs=0.002)


def test_lift_asked_for_is_lift_delivered() -> None:
    planform = Design.reference().planform
    lattice = vlm.build_lattice(planform)
    result = vlm.solve(lattice, np.linspace(0.05, 0.0, 30), 0.66, 0.76, planform.area)
    assert result.lift_coefficient == pytest.approx(0.66)
    assert np.sum(lattice.chord * lattice.width) * 2.0 == pytest.approx(planform.area, rel=2e-3)


def test_elliptical_loading_has_minimum_induced_drag() -> None:
    lattice = plain_wing(60, 4.0, 1.0, 0.0)
    circulation = np.sqrt(1.0 - lattice.eta**2)
    downwash = vlm.far_wake_downwash(lattice) @ circulation
    cl = 4.0 * np.sum(circulation * lattice.width) / 8.0
    cdi = -2.0 * np.sum(circulation * downwash * lattice.width) / 8.0
    assert cl**2 / (np.pi * 8.0 * cdi) == pytest.approx(1.0, abs=0.01)


def test_span_efficiency_of_the_reference_wing_is_plausible() -> None:
    planform = Design.reference().planform
    result = vlm.solve(vlm.build_lattice(planform), np.zeros(30), 0.66, 0.76, planform.area)
    assert 0.9 < result.span_efficiency < 1.0
    assert result.induced_drag_coefficient > 0.0


def test_result_does_not_depend_much_on_the_number_of_strips() -> None:
    planform = Design.reference().planform
    coarse = vlm.solve(vlm.build_lattice(planform, 10, 20), np.zeros(30), 0.66, 0.76, planform.area)
    fine = vlm.solve(vlm.build_lattice(planform, 40, 80), np.zeros(120), 0.66, 0.76, planform.area)
    assert coarse.induced_drag_coefficient == pytest.approx(fine.induced_drag_coefficient, rel=0.01)


def test_compressibility_raises_the_lift_slope() -> None:
    lattice = plain_wing(40, 20.0, 1.0, 0.0)  # aspect ratio 40: close to two-dimensional
    slow = vlm.solve(lattice, np.zeros(40), 0.5, 0.0, area=40.0)
    fast = vlm.solve(lattice, np.zeros(40), 0.5, 0.6, area=40.0)
    assert slow.alpha / fast.alpha == pytest.approx(1.0 / 0.8, rel=0.05)
    assert 0.5 / slow.alpha == pytest.approx(2 * np.pi * 40 / 42, rel=0.03)


def test_strips_break_at_the_kink() -> None:
    edges = vlm.strip_edges(10, 20)
    centres = vlm.strip_centres(10, 20)
    assert edges[10] == pytest.approx(KINK_ETA)
    assert np.all(np.diff(edges) > 0.0)
    assert np.all((centres > edges[:-1]) & (centres <= edges[1:]))
