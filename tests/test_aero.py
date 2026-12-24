import aerosandbox as asb
import numpy as np
import pytest

from wingmdo import aero, airfoil
from wingmdo.design import Design


def test_critical_mach_of_a_classic_section() -> None:
    # NACA 0012 at zero lift: lowest pressure coefficient about -0.41, critical Mach about 0.73.
    assert aero.critical_mach(np.array([-0.41]))[0] == pytest.approx(0.73, abs=0.01)
    assert np.all(np.diff(aero.critical_mach(np.array([-2.0, -1.0, -0.5, -0.2]))) > 0.0)


def test_wave_drag_follows_locks_law() -> None:
    critical = np.array([0.6])
    assert aero.wave_drag(np.array([0.55]), critical)[0] == 0.0
    assert aero.wave_drag(np.array([0.7]), critical)[0] == pytest.approx(20.0 * 0.1**4)
    # Drag divergence is where the drag rises by 0.1 per unit Mach number.
    divergence = 0.6 + aero.drag_divergence_margin()
    h = 1e-6
    slope = (
        aero.wave_drag(np.array([divergence + h]), critical)
        - aero.wave_drag(np.array([divergence - h]), critical)
    ) / (2 * h)
    assert slope[0] == pytest.approx(0.1, rel=1e-6)
    assert aero.drag_divergence_margin() == pytest.approx(0.108, abs=0.001)


def test_compressibility_is_prandtl_glauert() -> None:
    np.testing.assert_allclose(
        aero.compressibility_factor(np.array([0.0, 0.6, 0.8])), [1.0, 0.8, 0.6]
    )


@pytest.mark.parametrize(("alpha", "mach"), [(1.0, 0.3), (2.0, 0.6), (0.5, 0.66)])
def test_critical_mach_agrees_with_aerosandbox(alpha: float, mach: float) -> None:
    """The critical Mach number of a section is AeroSandbox's, and so is the drag as long as
    there is no wave drag. (Lift and wave drag are modelled differently on purpose:
    Prandtl-Glauert and Lock's law with its textbook constant.)"""
    design = Design.reference()
    upper, lower = design.upper[2], design.lower[2]
    own = aero.section_aero(
        upper[None, :], lower[None, :], np.array([alpha]), np.array([2e7]), np.array([mach])
    )
    theirs = asb.KulfanAirfoil(
        upper_weights=airfoil.elevate(upper, 8),
        lower_weights=airfoil.elevate(lower, 8),
        leading_edge_weight=0.0,
        TE_thickness=0.0,
    ).get_aero_from_neuralfoil(
        alpha=alpha,
        Re=2e7,
        mach=mach,
        xtr_upper=aero.TRANSITION,
        xtr_lower=aero.TRANSITION,
        model_size=aero.NEURALFOIL_MODEL,
        include_360_deg_effects=False,
    )
    assert own.mach_critical[0] == pytest.approx(float(np.squeeze(theirs["mach_crit"])), abs=1e-6)
    if mach < own.mach_critical[0]:
        assert own.wave_drag[0] == 0.0
        assert own.viscous_drag[0] == pytest.approx(float(np.squeeze(theirs["CD"])), rel=1e-6)


def test_strips_are_analysed_normal_to_the_sweep_line() -> None:
    """Simple sweep theory: the section normal to the sweep line has all ordinates divided
    by cos(sweep), flies at the Mach number times cos and carries the lift over cos^2."""
    design = Design.reference()
    wing = aero.wing_aero(design, 0.5)
    lattice = wing.lift.lattice
    strip = slice(20, 21)
    upper, lower = design.section_coefficients(lattice.eta[strip])
    cos = np.cos(wing.sweep[strip])
    reynolds = (
        aero.CRUISE.density * aero.CRUISE.speed * lattice.chord[strip] / aero.CRUISE.viscosity
    )
    direct = aero.section_aero_at_lift(
        upper / cos[:, None],
        lower / cos[:, None],
        wing.lift.section_lift_coefficient[strip] / cos**2,
        reynolds,
        aero.CRUISE.mach * cos,
    )
    assert wing.sections.mach_critical[20] == pytest.approx(direct.mach_critical[0], rel=1e-9)
    assert wing.sections.viscous_drag[20] == pytest.approx(direct.viscous_drag[0], rel=1e-9)
    assert wing.section_drag[20] == pytest.approx(
        direct.viscous_drag[0] + direct.wave_drag[0] * cos[0] ** 3, rel=1e-9
    )
    assert np.degrees(wing.sweep[20]) == pytest.approx(25.06, abs=0.01)


def test_sections_reach_the_lift_asked_for() -> None:
    design = Design.reference()
    eta = np.array([0.1, 0.5, 0.9])
    upper, lower = design.section_coefficients(eta)
    target = np.array([0.4, 0.7, 0.9])
    result = aero.section_aero_at_lift(upper, lower, target, np.full(3, 2e7), np.full(3, 0.68))
    np.testing.assert_allclose(result.lift, target, atol=1e-8)
    assert np.all(result.viscous_drag > 0.004) and np.all(result.viscous_drag < 0.012)
    assert np.all(result.confidence > 0.5)


def test_wing_drag_adds_up() -> None:
    design = Design.reference()
    cl = aero.cruise_lift_coefficient(design, design.mtow, design.fuel)
    wing = aero.wing_aero(design, cl)
    assert wing.cl == pytest.approx(cl)
    assert wing.cd == pytest.approx(wing.cd_induced + wing.cd_viscous + wing.cd_wave)
    assert 0.6 < cl < 0.7
    # Mostly induced drag at this lift coefficient; all parts positive.
    assert wing.cd_induced > wing.cd_viscous > 0.0 and wing.cd_wave > 0.0


def test_more_span_means_less_induced_drag() -> None:
    reference = Design.reference()
    longer = reference.x.copy()
    longer[3] *= 1.1
    cl = 0.6
    assert aero.wing_aero(Design(longer), cl).cd_induced < aero.wing_aero(reference, cl).cd_induced


def test_pull_up_lift_carries_the_aircraft() -> None:
    design = Design.reference()
    loads = aero.pull_up_loads(design, design.mtow)
    total = 2.0 * np.sum(loads.lift * loads.width)
    assert total == pytest.approx(aero.PULL_UP_LOAD_FACTOR * design.mtow * aero.GRAVITY, rel=1e-9)
    assert np.all(loads.moment < 0.0)  # cambered sections pitch nose down
