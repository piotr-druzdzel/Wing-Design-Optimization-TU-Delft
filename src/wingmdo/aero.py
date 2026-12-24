"""Aerodynamics of the wing: lift distribution, drag in cruise and loads in a pull-up.

The model has two levels, in the way quasi-three-dimensional methods work:

1. the lifting-line model (``wingmdo.vlm``) gives the spanwise lift distribution and
   the induced drag;
2. each spanwise strip is then treated as an airfoil in the flow normal to the local
   quarter-chord line (simple sweep theory). Its viscous drag comes from NeuralFoil, a
   neural-network surrogate of XFOIL; its wave drag follows from the critical Mach number
   of the section by Lock's fourth-power law.

Strip drag is integrated along the span and added to the induced drag.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Final

import neuralfoil
import numpy as np
from scipy.special import logsumexp

from wingmdo import airfoil, vlm
from wingmdo.design import Design, FloatArray

GRAVITY: Final = 9.80665  # m/s2
SWEEP_LINE: Final = 0.25  # chord fraction of the line that defines the local sweep
TRANSITION: Final = 0.05  # boundary layers are turbulent from 5 % chord on a swept transport wing
NEURALFOIL_MODEL: Final = "large"


@dataclass
class Settings:
    """The one model constant that the sensitivity study varies."""

    # Lock's fourth-power law for the transonic drag rise of a section:
    # cd = factor * (M - M_critical)^4. 20 is the value given by Mason (1990).
    wave_drag_factor: float = 20.0


SETTINGS: Final = Settings()


def drag_divergence_margin() -> float:
    """How far past the critical Mach number the drag rises by 0.1 per unit Mach number,
    the usual definition of drag divergence."""
    return float((0.1 / (4.0 * SETTINGS.wave_drag_factor)) ** (1.0 / 3.0))


@dataclass(frozen=True)
class FlightCondition:
    mach: float
    speed_of_sound: float = 295.2  # m/s at 11 km
    density: float = 0.364  # kg/m3
    viscosity: float = 1.44e-5  # Pa s

    @property
    def speed(self) -> float:
        return self.mach * self.speed_of_sound

    @property
    def dynamic_pressure(self) -> float:
        return 0.5 * self.density * self.speed**2


CRUISE: Final = FlightCondition(mach=0.76)
PULL_UP: Final = FlightCondition(mach=0.82)
PULL_UP_LOAD_FACTOR: Final = 2.5


def _soft_min(values: FloatArray, softness: float, axis: int) -> FloatArray:
    return np.asarray(-softness * logsumexp(-values / softness, axis=axis))


def compressibility_factor(mach: FloatArray) -> FloatArray:
    """Prandtl-Glauert factor ``sqrt(1 - M^2)``, the same rule the lifting-line model uses."""
    return np.asarray(np.sqrt(1.0 - np.asarray(mach, dtype=np.float64) ** 2))


def critical_mach(cp_min_incompressible: FloatArray) -> FloatArray:
    """Free-stream Mach number at which the flow first turns sonic on the section.

    The input is the lowest pressure coefficient of the section in incompressible flow.
    The relation is AeroSandbox's fit of a compressibility rule combined with the sonic
    pressure coefficient.
    """
    cp = _soft_min(
        np.stack([np.asarray(cp_min_incompressible), np.zeros_like(cp_min_incompressible)]),
        0.001,
        0,
    )
    return np.asarray(
        (1.011571026701678 - cp + 0.6582431351007195 * (-cp) ** 0.6724789439840343)
        ** -0.5504677038358711
    )


def wave_drag(mach: FloatArray, mach_critical: FloatArray) -> FloatArray:
    """Section wave-drag coefficient by Lock's fourth-power law: zero up to the critical
    Mach number, then rising with the fourth power of the excess."""
    excess = np.maximum(np.asarray(mach) - np.asarray(mach_critical), 0.0)
    return np.asarray(SETTINGS.wave_drag_factor * excess**4)


@dataclass(frozen=True)
class SectionAero:
    """Airfoil results for a batch of sections, in the plane normal to the sweep line."""

    alpha: FloatArray  # deg
    lift: FloatArray  # compressible lift coefficient
    viscous_drag: FloatArray
    wave_drag: FloatArray
    mach_critical: FloatArray
    confidence: FloatArray  # NeuralFoil's estimate that the case is inside its training range
    # Flow speed at the edge of the boundary layer over the free-stream speed, in
    # incompressible flow, at the 32 chord stations ``neuralfoil.bl_x_points``; shape (n, 32).
    edge_speed_upper: FloatArray
    edge_speed_lower: FloatArray


def section_aero(
    upper: FloatArray, lower: FloatArray, alpha: FloatArray, reynolds: FloatArray, mach: FloatArray
) -> SectionAero:
    """Airfoil aerodynamics of a batch of sections at given angles of attack.

    ``upper`` and ``lower`` have shape (n, 6); the other inputs have shape (n,).
    """
    upper8 = airfoil.elevate(upper, 8)
    lower8 = airfoil.elevate(lower, 8)
    raw = neuralfoil.get_aero_from_kulfan_parameters(
        kulfan_parameters={
            "upper_weights": upper8.T,
            "lower_weights": lower8.T,
            "leading_edge_weight": np.zeros(len(alpha)),
            "TE_thickness": np.zeros(len(alpha)),
        },
        alpha=alpha,
        Re=reynolds,
        xtr_upper=TRANSITION,
        xtr_lower=TRANSITION,
        model_size=NEURALFOIL_MODEL,
    )
    edge_speed_upper = np.stack([raw[f"upper_bl_ue/vinf_{i}"] for i in range(32)], axis=-1)
    edge_speed_lower = np.stack([raw[f"lower_bl_ue/vinf_{i}"] for i in range(32)], axis=-1)
    edge_speed = np.concatenate([edge_speed_upper, edge_speed_lower], axis=-1).T
    cp_min = _soft_min(1.0 - edge_speed**2, 0.01, 0)
    mach_critical = critical_mach(cp_min)
    return SectionAero(
        alpha=np.asarray(alpha, dtype=np.float64),
        lift=np.asarray(raw["CL"]) / compressibility_factor(mach),
        viscous_drag=np.asarray(raw["CD"], dtype=np.float64),
        wave_drag=wave_drag(mach, mach_critical),
        mach_critical=mach_critical,
        confidence=np.asarray(raw["analysis_confidence"], dtype=np.float64),
        edge_speed_upper=np.asarray(edge_speed_upper, dtype=np.float64),
        edge_speed_lower=np.asarray(edge_speed_lower, dtype=np.float64),
    )


def section_aero_at_lift(
    upper: FloatArray,
    lower: FloatArray,
    lift: FloatArray,
    reynolds: FloatArray,
    mach: FloatArray,
    iterations: int = 8,
) -> SectionAero:
    """Airfoil aerodynamics at given lift coefficients: finds the angle of attack of each
    section with a fixed number of secant steps, so the result stays a smooth function of
    the inputs.
    """
    step = 0.5
    alpha = np.degrees(lift * compressibility_factor(mach) / (2.0 * np.pi)) - 3.0
    for _ in range(iterations):
        both = section_aero(
            np.concatenate([upper, upper]),
            np.concatenate([lower, lower]),
            np.concatenate([alpha, alpha + step]),
            np.concatenate([reynolds, reynolds]),
            np.concatenate([mach, mach]),
        )
        n = len(alpha)
        slope = (both.lift[n:] - both.lift[:n]) / step
        slope = np.maximum(slope, 0.02)  # keeps the step bounded if a section nears stall
        alpha = alpha + np.clip((lift - both.lift[:n]) / slope, -3.0, 3.0)
    return section_aero(upper, lower, alpha, reynolds, mach)


@dataclass(frozen=True)
class WingAero:
    """Aerodynamics of the wing at one flight point."""

    lift: vlm.LiftDistribution
    sections: SectionAero
    sweep: FloatArray  # sweep used for each strip [rad]
    section_drag: FloatArray  # viscous plus wave drag of each strip, in the flight direction
    cd_induced: float
    cd_viscous: float
    cd_wave: float

    @property
    def cl(self) -> float:
        return self.lift.lift_coefficient

    @property
    def cd(self) -> float:
        return self.cd_induced + self.cd_viscous + self.cd_wave


def local_incidence(design: Design, eta: FloatArray) -> FloatArray:
    """Twist minus the zero-lift angle of the local airfoil [rad]."""
    upper, lower = design.section_coefficients(eta)
    return np.radians(design.twist_at(eta)) - airfoil.zero_lift_angle(upper, lower)


def lift_distribution(
    design: Design, lift_coefficient: float, condition: FlightCondition
) -> vlm.LiftDistribution:
    planform = design.planform
    lattice = vlm.build_lattice(planform)
    incidence = local_incidence(design, lattice.eta)
    return vlm.solve(lattice, incidence, lift_coefficient, condition.mach, planform.area)


def wing_aero(
    design: Design, lift_coefficient: float, condition: FlightCondition = CRUISE
) -> WingAero:
    """Lift distribution and drag of the wing at a given lift coefficient."""
    planform = design.planform
    lift = lift_distribution(design, lift_coefficient, condition)
    lattice = lift.lattice
    sweep = planform.sweep_at(lattice.eta, SWEEP_LINE)
    cos = np.cos(sweep)
    upper, lower = design.section_coefficients(lattice.eta)
    reynolds = condition.density * condition.speed * lattice.chord / condition.viscosity
    # Simple sweep theory: the section cut normal to the sweep line has a chord shorter by
    # cos, so it is thicker by 1/cos; it sees the Mach number times cos and has to carry the
    # lift coefficient over cos^2. The Reynolds number is kept on the streamwise chord.
    sections = section_aero_at_lift(
        upper / cos[:, None],
        lower / cos[:, None],
        lift=lift.section_lift_coefficient / cos**2,
        reynolds=reynolds,
        mach=condition.mach * cos,
    )
    # Friction acts along the flow, so the viscous drag is taken as it is; wave drag is a
    # pressure force normal to the sweep line: referred to the flight direction it scales
    # with cos^3.
    wave = sections.wave_drag * cos**3
    weight = 2.0 * lattice.chord * lattice.width / planform.area
    return WingAero(
        lift=lift,
        sections=sections,
        sweep=sweep,
        section_drag=sections.viscous_drag + wave,
        cd_induced=lift.induced_drag_coefficient,
        cd_viscous=float(weight @ sections.viscous_drag),
        cd_wave=float(weight @ wave),
    )


def cruise_lift_coefficient(design: Design, mtow: float, fuel: float) -> float:
    """Lift coefficient in mid-cruise: weight is the geometric mean of take-off and zero-fuel."""
    weight = np.sqrt(mtow * (mtow - fuel)) * GRAVITY
    return float(weight / (CRUISE.dynamic_pressure * design.planform.area))


@dataclass(frozen=True)
class PullUpLoads:
    """Air loads on one half-wing in the 2.5 g pull-up that sizes the structure."""

    eta: FloatArray
    y: FloatArray  # [m]
    width: FloatArray  # strip widths [m]
    x_quarter: FloatArray  # where the lift acts [m]
    lift: FloatArray  # lift per unit span [N/m]
    moment: FloatArray  # pitching moment about the quarter chord per unit span, nose up [N]


def pull_up_loads(design: Design, mtow: float) -> PullUpLoads:
    condition = PULL_UP
    planform = design.planform
    q = condition.dynamic_pressure
    cl = PULL_UP_LOAD_FACTOR * mtow * GRAVITY / (q * planform.area)
    lift = lift_distribution(design, cl, condition)
    lattice = lift.lattice
    upper, lower = design.section_coefficients(lattice.eta)
    cm = airfoil.moment_quarter_chord(upper, lower) / np.sqrt(1.0 - condition.mach**2)
    return PullUpLoads(
        eta=lattice.eta,
        y=lattice.y,
        width=lattice.width,
        x_quarter=lattice.x_quarter,
        lift=q * lattice.chord * lift.section_lift_coefficient,
        moment=q * lattice.chord**2 * cm,
    )
