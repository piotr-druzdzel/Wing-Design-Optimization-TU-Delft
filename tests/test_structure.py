import json

import numpy as np
import pytest

from wingmdo import aero, experiments, structure
from wingmdo.design import Design


def test_internal_loads_of_a_uniformly_loaded_beam() -> None:
    n, length, load = 200, 10.0, 1000.0  # N/m
    width = np.full(n, length / n)
    arc = (np.arange(n) + 0.5) * length / n
    shear, bending, torque = structure._internal_loads(arc, load * width, np.zeros(n))
    outboard = length - arc
    np.testing.assert_allclose(shear, load * outboard, rtol=1e-12)
    np.testing.assert_allclose(bending, 0.5 * load * outboard**2, atol=load * (length / n) ** 2)
    np.testing.assert_allclose(torque, 0.0)


def test_regression_from_box_to_wing() -> None:
    assert structure.wing_mass_from_box(5392.0) == pytest.approx(11276.0, rel=1e-3)


def test_box_of_the_reference_wing() -> None:
    design = Design.reference()
    box = structure.size_wing_box(design, aero.pull_up_loads(design, design.mtow))
    assert np.all(np.diff(box.bending) < 0.0)  # bending moment falls towards the tip
    assert box.bending[-1] < 1e-3 * box.bending[0]
    assert np.all(box.upper >= box.lower - 1e-12)  # the compressed panel is never the thinner one
    assert np.all(box.upper >= structure.MINIMUM_GAUGE) and np.all(
        box.front_spar >= structure.MINIMUM_GAUGE
    )
    assert box.upper[-1] == pytest.approx(structure.MINIMUM_GAUGE)
    assert 0.12 < box.wing_mass / design.mtow < 0.20
    assert box.wing_mass == pytest.approx(structure.wing_mass_from_box(box.box_mass))


def test_heavier_aircraft_needs_a_heavier_wing() -> None:
    design = Design.reference()
    light = structure.size_wing_box(design, aero.pull_up_loads(design, 80_000.0)).wing_mass
    heavy = structure.size_wing_box(design, aero.pull_up_loads(design, 90_000.0)).wing_mass
    assert heavy > light


def test_thinner_airfoils_make_the_wing_heavier() -> None:
    reference = Design.reference()
    thin = reference.x.copy()
    thin[4:40] *= 0.9
    mass = [
        structure.size_wing_box(d, aero.pull_up_loads(d, 89_000.0)).wing_mass
        for d in (reference, Design(thin))
    ]
    assert mass[1] > mass[0]


def test_tank_volume_scales_with_the_wing() -> None:
    reference = Design.reference()
    scaled = reference.x.copy()
    scaled[:4] *= 1.1  # every length 10 % longer
    assert structure.tank_volume(Design(scaled)) == pytest.approx(
        1.1**3 * structure.tank_volume(reference), rel=1e-9
    )
    assert structure.tank_capacity(reference) == pytest.approx(
        structure.TANK_USABLE * structure.FUEL_DENSITY * structure.tank_volume(reference)
    )


def test_recorded_sizing_is_reproduced_for_the_same_loads() -> None:
    """Same loads in, panel thickness out: the one recorded EMWET sizing."""
    case = experiments.emwet_case()
    eta = np.array(case["eta"])
    loaded = (eta > 0.05) & (eta < 0.75)  # where the panels are sized by stress
    ratio = np.array(case["model_upper_mm"])[loaded] / np.array(case["recorded_upper_mm"])[loaded]
    assert np.all(np.abs(ratio - 1.0) < 0.17)
    assert np.mean(np.abs(ratio - 1.0)) < 0.07
    assert case["model_wing_mass_recorded_loads"] == pytest.approx(
        case["recorded_wing_mass"], rel=0.03
    )
    design = Design(
        np.array(
            json.loads((experiments.ROOT / "reference" / "emwet_case" / "design.json").read_text())[
                "x"
            ]
        )
    )
    assert design.planform.area == pytest.approx(156.05, abs=0.01)
