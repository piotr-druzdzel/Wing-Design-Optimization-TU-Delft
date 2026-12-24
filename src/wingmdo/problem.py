"""The coupled design problem: three disciplines, their couplings and the constraints.

* Aerodynamics turns the geometry, the take-off mass and the fuel mass (they set the lift
  needed in cruise) into the lift-to-drag ratio.
* Structures turns the geometry and the take-off mass (it sets the pull-up loads) into the
  wing mass, and with it the take-off mass.
* Performance turns the lift-to-drag ratio and the take-off mass into the fuel mass
  (Breguet's range equation).

Each discipline needs a result of another one, so the three values have to be made
consistent. Two classical ways of doing that are implemented in ``wingmdo.optimize``; this
module holds what they share.

Everything about the aircraft that is not the wing is constant. As in the original
assignment, those constants are found at the reference design: the drag of the rest of the
aircraft is what makes the reference lift-to-drag ratio 16, and the mass of the rest is
what makes the reference take-off mass 89 t.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import cache
from typing import Final

import numpy as np

from wingmdo import aero, airfoil, structure
from wingmdo.design import (
    REFERENCE_AREA,
    REFERENCE_FUEL,
    REFERENCE_LIFT_TO_DRAG,
    REFERENCE_MTOW,
    Design,
    FloatArray,
)

RANGE: Final = 5.0e6  # m
THRUST_SPECIFIC_FUEL_CONSUMPTION: Final = 1.8639e-4  # 1/s
CRUISE_FUEL_FRACTION: Final = 0.938  # take-off, climb, descent and reserves outside the cruise
MAX_WING_LOADING: Final = REFERENCE_MTOW / REFERENCE_AREA  # kg/m2
THICKNESS_STATIONS: Final[FloatArray] = np.linspace(0.0, 1.0, 20)[1:-1]
MIN_THICKNESS_RATIO: Final = 0.75  # of the reference airfoil's thickness at the same station
MIN_TIP_CHORD: Final = 1.0  # m


def breguet_fuel(lift_to_drag: float, mtow: float) -> float:
    """Fuel mass for the design range [kg]."""
    exponent = RANGE * THRUST_SPECIFIC_FUEL_CONSUMPTION / (aero.CRUISE.speed * lift_to_drag)
    return float((1.0 - CRUISE_FUEL_FRACTION * np.exp(-exponent)) * mtow)


@dataclass(frozen=True)
class Calibration:
    """Constants of the rest of the aircraft, found at the reference design."""

    rest_drag_area: (
        float  # drag coefficient of everything but the wing times the reference area [m2]
    )
    rest_mass: float  # everything but the wing and the fuel [kg]
    reference_wing_drag: float
    reference_wing_mass: float  # kg
    reference_tank_volume: float  # m3
    reference_thickness: FloatArray  # thickness of the three reference airfoils at the stations


@cache
def calibration() -> Calibration:
    reference = Design.reference()
    cl = aero.cruise_lift_coefficient(reference, REFERENCE_MTOW, REFERENCE_FUEL)
    wing = aero.wing_aero(reference, cl)
    box = structure.size_wing_box(reference, aero.pull_up_loads(reference, REFERENCE_MTOW))
    return Calibration(
        rest_drag_area=(cl / REFERENCE_LIFT_TO_DRAG - wing.cd) * REFERENCE_AREA,
        rest_mass=REFERENCE_MTOW - REFERENCE_FUEL - box.wing_mass,
        reference_wing_drag=wing.cd,
        reference_wing_mass=box.wing_mass,
        reference_tank_volume=structure.tank_volume(reference),
        reference_thickness=airfoil.thickness(reference.upper, reference.lower, THICKNESS_STATIONS),
    )


@dataclass(frozen=True)
class Analysis:
    """All three disciplines evaluated once for one design and one set of coupling values."""

    design: Design
    wing: aero.WingAero
    box: structure.WingBox
    lift_to_drag: float  # from aerodynamics
    wing_mass: float  # from structures [kg]
    mtow: float  # wing + rest + fuel [kg]
    fuel: float  # from performance [kg]
    cd_rest: float  # drag coefficient of the rest of the aircraft on this wing's area


def lift_to_drag(design: Design, mtow: float, fuel: float) -> tuple[float, aero.WingAero, float]:
    """Aerodynamics: lift-to-drag ratio of the aircraft in mid-cruise."""
    cl = aero.cruise_lift_coefficient(design, mtow, fuel)
    wing = aero.wing_aero(design, cl)
    cd_rest = calibration().rest_drag_area / design.planform.area
    return cl / (wing.cd + cd_rest), wing, cd_rest


def wing_box(design: Design, mtow: float) -> structure.WingBox:
    """Structures: the wing box sized for the pull-up at the given take-off mass."""
    return structure.size_wing_box(design, aero.pull_up_loads(design, mtow))


def analyse(design: Design) -> Analysis:
    """Run every discipline once with the coupling values stored in the design vector."""
    ratio, wing, cd_rest = lift_to_drag(design, design.mtow, design.fuel)
    box = wing_box(design, design.mtow)
    return Analysis(
        design=design,
        wing=wing,
        box=box,
        lift_to_drag=ratio,
        wing_mass=box.wing_mass,
        mtow=box.wing_mass + calibration().rest_mass + design.fuel,
        fuel=breguet_fuel(design.lift_to_drag, design.mtow),
        cd_rest=cd_rest,
    )


def consistency(analysis: Analysis) -> FloatArray:
    """Relative gaps between the coupling values assumed and the ones computed (zero when consistent)."""
    design = analysis.design
    return np.array(
        [
            analysis.lift_to_drag / design.lift_to_drag - 1.0,
            analysis.mtow / design.mtow - 1.0,
            analysis.fuel / design.fuel - 1.0,
        ]
    )


CONSTRAINT_NAMES: Final[tuple[str, ...]] = (
    *(
        f"thickness_{section}_{k + 1}"
        for section in ("root", "kink", "tip")
        for k in range(len(THICKNESS_STATIONS))
    ),
    "tank_volume",
    "wing_loading",
    "tip_chord_min",
    "tip_chord_below_kink",
)


def margins(design: Design) -> FloatArray:
    """Inequality constraints as margins: every value must be zero or positive.

    * the three airfoils keep at least 75 % of the reference thickness at 18 chord stations;
    * the wing tanks hold at least the reference share of the fuel;
    * the wing loading does not exceed the reference (take-off and landing performance);
    * the tip chord is at least 1 m and not larger than the kink chord.
    """
    cal = calibration()
    planform = design.planform
    thickness = airfoil.thickness(design.upper, design.lower, THICKNESS_STATIONS)
    thickness_margin = (thickness / cal.reference_thickness - MIN_THICKNESS_RATIO).ravel()
    tank = structure.tank_volume(design) / cal.reference_tank_volume - design.fuel / REFERENCE_FUEL
    loading = 1.0 - (design.mtow / planform.area) / MAX_WING_LOADING
    tip = planform.chord[2] / MIN_TIP_CHORD - 1.0
    taper = 1.0 - planform.chord[2] / planform.chord[1]
    return np.concatenate([thickness_margin, [tank, loading, tip, taper]])


def converge(
    design: Design, tolerance: float = 1e-11, max_iterations: int = 100
) -> tuple[Design, int]:
    """Make the coupling values of a design consistent by repeated substitution.

    Returns the design with consistent lift-to-drag ratio, take-off mass and fuel mass, and
    the number of passes through the disciplines.
    """
    current = design
    for iteration in range(1, max_iterations + 1):
        ratio, _, _ = lift_to_drag(current, current.mtow, current.fuel)
        box = wing_box(current, current.mtow)
        fuel = breguet_fuel(ratio, current.mtow)
        mtow = box.wing_mass + calibration().rest_mass + fuel
        change = max(
            abs(ratio / current.lift_to_drag - 1.0),
            abs(mtow / current.mtow - 1.0),
            abs(fuel / current.fuel - 1.0),
        )
        current = current.with_coupling(ratio, mtow, fuel)
        if change < tolerance:
            return current, iteration
    raise RuntimeError("the coupled analysis did not converge")
