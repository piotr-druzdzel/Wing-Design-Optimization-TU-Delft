"""Wing mass from the loads the wing box has to carry.

The primary structure is a box between the front and rear spars: an upper and a lower
stiffened panel and two spar webs. Along the span the box is sized, station by station,
for the 2.5 g pull-up at ultimate load:

* the panels carry the bending moment: the lower one is sized by the allowable tensile
  stress, the upper one by the allowable compressive stress or by buckling between the
  ribs, whichever asks for more material;
* the spar webs carry the shear force and the torque;
* nothing is thinner than a minimum gauge.

The mass of the engine and of the wing itself act against the lift and relieve the bending.
The mass of the complete wing (ribs, leading and trailing edges, control
surfaces, attachments) follows from the box mass by the regression of the EMWET method
(Elham, La Rocca and van Tooren, 2013).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Final

import numpy as np

from wingmdo import airfoil
from wingmdo.aero import GRAVITY, PULL_UP_LOAD_FACTOR, PullUpLoads
from wingmdo.design import KINK_ETA, Design, FloatArray

FRONT_SPAR: Final = 0.18
REAR_SPAR: Final = 0.58
ELASTIC_AXIS: Final = 0.5 * (FRONT_SPAR + REAR_SPAR)
TANK_START: Final = 0.10
TANK_END: Final = 0.85
TANK_USABLE: Final = 0.93
FUEL_DENSITY: Final = 817.15  # kg/m3
ENGINE_ETA: Final = 0.34
ENGINE_MASS: Final = 3808.0  # kg, dry mass of a CFM56-5B3 times 1.6 for the installation

YOUNG: Final = 70.1e9  # Pa, aluminium alloy
DENSITY: Final = 2800.0  # kg/m3
STRENGTH: Final = 295.0e6  # Pa, tension and compression
# Margin between the strength and the stress allowed at ultimate load. Set once, by
# matching the panel thicknesses of a recorded sizing by the EMWET tool for the same loads.
STRESS_MARGIN: Final = 1.5
ALLOWABLE_STRESS: Final = STRENGTH / STRESS_MARGIN
ALLOWABLE_SHEAR: Final = ALLOWABLE_STRESS / np.sqrt(3.0)
PANEL_EFFICIENCY: Final = 1.02  # integral Z-stiffened panel
RIB_PITCH: Final = 0.5  # m
MINIMUM_GAUGE: Final = 0.8e-3  # m
ULTIMATE_FACTOR: Final = 1.5

REGRESSION_FACTOR: Final = 10.147
REGRESSION_EXPONENT: Final = 0.8162


def wing_mass_from_box(box_mass: float) -> float:
    """Mass of the complete wing from the mass of the sized box material [kg]."""
    return float(REGRESSION_FACTOR * box_mass**REGRESSION_EXPONENT)


def tank_section_area(design: Design, eta: FloatArray) -> FloatArray:
    """Cross-section of the box between the spars at span fractions ``eta`` [m2]."""
    upper, lower = design.section_coefficients(eta)
    chord = design.planform.chord_at(eta)
    return np.asarray(chord**2 * airfoil.box_area(upper, lower, FRONT_SPAR, REAR_SPAR))


def tank_volume(design: Design, n: int = 60) -> float:
    """Volume of the box of both half-wings between the tank limits [m3]."""
    edges = np.sort(np.concatenate([np.linspace(TANK_START, TANK_END, n + 1), [KINK_ETA]]))
    centres = 0.5 * (edges[:-1] + edges[1:])
    area = tank_section_area(design, centres)
    return float(2.0 * np.sum(area * np.diff(edges)) * design.planform.semi_span)


def tank_capacity(design: Design) -> float:
    """Fuel mass that fits in the wing tanks [kg]."""
    return TANK_USABLE * FUEL_DENSITY * tank_volume(design)


@dataclass(frozen=True)
class WingBox:
    """Sized wing box of one half-wing, station by station."""

    eta: FloatArray
    bending: FloatArray  # limit bending moment about the box axis [N m]
    shear: FloatArray  # limit shear force [N]
    torque: FloatArray  # limit torque about the box axis, nose up [N m]
    upper: FloatArray  # equivalent thickness of the upper panel [m]
    lower: FloatArray  # equivalent thickness of the lower panel [m]
    front_spar: FloatArray  # web thickness [m]
    rear_spar: FloatArray  # web thickness [m]
    mass_per_span: FloatArray  # box material per metre of span [kg/m]
    box_mass: float  # box material of both half-wings [kg]
    wing_mass: float  # complete wing, both halves [kg]


def _internal_loads(
    arc: FloatArray, force: FloatArray, couple: FloatArray
) -> tuple[FloatArray, FloatArray, FloatArray]:
    """Shear, bending moment and torque at each station from everything outboard of it.

    The box is treated as a beam along its own axis: ``arc`` is the distance of the
    stations along that axis [m], ``force`` the vertical forces of the strips [N] and
    ``couple`` their nose-up couples about the axis [N m]. Half of a station's own strip
    counts as outboard; the small lever arm it would have is neglected.
    """
    outboard = np.triu(np.ones((len(arc), len(arc))), k=1) + 0.5 * np.eye(len(arc))
    lever = arc[None, :] - arc[:, None]
    return outboard @ force, np.sum(outboard * lever * force[None, :], axis=1), outboard @ couple


def size_wing_box(
    design: Design,
    loads: PullUpLoads,
    load_factor: float = PULL_UP_LOAD_FACTOR,
    relief_iterations: int = 4,
) -> WingBox:
    """Size the box for the given air loads and return its mass.

    The engine and the wing's own mass act against the lift and relieve the bending. Fuel
    in the wing would do the same, but it is not counted: the wing must also carry the
    pull-up with empty tanks.
    """
    planform = design.planform
    eta, width = loads.eta, loads.width
    chord = planform.chord_at(eta)
    x_axis = planform.x_le_at(eta) + ELASTIC_AXIS * chord
    sweep = planform.sweep_at(eta, ELASTIC_AXIS)
    upper, lower = design.section_coefficients(eta)

    box_width = (REAR_SPAR - FRONT_SPAR) * chord * np.cos(sweep)
    box_height = (
        chord * airfoil.box_area(upper, lower, FRONT_SPAR, REAR_SPAR) / (REAR_SPAR - FRONT_SPAR)
    )
    front_height = chord * airfoil.thickness(upper, lower, np.array([FRONT_SPAR]))[:, 0]
    rear_height = chord * airfoil.thickness(upper, lower, np.array([REAR_SPAR]))[:, 0]
    cell_area = box_width * box_height

    engine_mass = np.zeros_like(eta)
    engine_mass[int(np.argmin(np.abs(eta - ENGINE_ETA)))] = ENGINE_MASS
    structure_shape = chord**2 * width / np.sum(chord**2 * width)

    # Distance along the box axis, and the loads of each strip: lift acts at the quarter
    # chord, ahead of the box axis, and so twists the box nose up; masses sit on the axis.
    arc = np.cumsum(width / np.cos(sweep)) - 0.5 * width / np.cos(sweep)
    air_force = loads.lift * width
    couple = (loads.moment * width + air_force * (x_axis - loads.x_quarter)) * np.cos(sweep)
    wing_mass = 0.12 * float(np.sum(air_force)) * 2.0 / (load_factor * GRAVITY)  # first guess
    for _ in range(relief_iterations):
        inertia = engine_mass + 0.5 * wing_mass * structure_shape
        shear, bending, torque = _internal_loads(
            arc, air_force - load_factor * GRAVITY * inertia, couple
        )

        running_load = ULTIMATE_FACTOR * np.abs(bending) / (box_height * box_width)  # N/m
        t_lower = np.maximum(running_load / ALLOWABLE_STRESS, MINIMUM_GAUGE)
        t_buckling = np.sqrt(running_load * RIB_PITCH / YOUNG) / PANEL_EFFICIENCY
        t_upper = np.maximum(np.maximum(running_load / ALLOWABLE_STRESS, t_buckling), MINIMUM_GAUGE)

        flow_shear = ULTIMATE_FACTOR * shear / (front_height + rear_height)
        flow_torque = ULTIMATE_FACTOR * torque / (2.0 * cell_area)
        t_front = np.maximum(np.abs(flow_shear + flow_torque) / ALLOWABLE_SHEAR, MINIMUM_GAUGE)
        t_rear = np.maximum(np.abs(flow_shear - flow_torque) / ALLOWABLE_SHEAR, MINIMUM_GAUGE)

        section = box_width * (t_upper + t_lower) + front_height * t_front + rear_height * t_rear
        mass_per_span = DENSITY * section / np.cos(sweep)
        box_mass = 2.0 * float(np.sum(mass_per_span * width))
        wing_mass = wing_mass_from_box(box_mass)

    return WingBox(
        eta=eta,
        bending=bending,
        shear=shear,
        torque=torque,
        upper=t_upper,
        lower=t_lower,
        front_spar=t_front,
        rear_spar=t_rear,
        mass_per_span=mass_per_span,
        box_mass=box_mass,
        wing_mass=wing_mass,
    )
