"""The design vector: what each of the 46 numbers means, its bounds and the reference wing.

The wing is a cranked (kinked) planform of an A321-class aircraft, described per half-wing:

* four planform variables: root chord, x of the tip leading edge (sweep), x of the tip
  trailing edge (so tip chord = trailing minus leading) and the semi-span;
* three airfoils (root, kink, tip), each with six upper and six lower CST coefficients;
* three twist angles (root, kink, tip);
* three coupling variables that the disciplines exchange: lift-to-drag ratio, maximum
  take-off mass and fuel mass.

The kink sits at 37 % of the semi-span and the inboard trailing edge is unswept, so the
kink chord follows from the root chord and the sweep.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Final

import numpy as np
from numpy.typing import NDArray

FloatArray = NDArray[np.float64]

N_VARIABLES: Final = 46
N_GEOMETRY: Final = 43
N_CST: Final = 6
KINK_ETA: Final = 0.37
SECTION_ETA: Final = (0.0, KINK_ETA, 1.0)
SECTION_NAMES: Final = ("root", "kink", "tip")

# Positions in the design vector.
I_ROOT_CHORD: Final = 0
I_TIP_LE_X: Final = 1
I_TIP_TE_X: Final = 2
I_SEMI_SPAN: Final = 3
I_CST: Final = slice(4, 40)
I_TWIST: Final = slice(40, 43)
I_LIFT_TO_DRAG: Final = 43
I_MTOW: Final = 44
I_FUEL: Final = 45

REFERENCE_AREA: Final = 122.4  # m2, both wings
REFERENCE_LIFT_TO_DRAG: Final = 16.0
REFERENCE_MTOW: Final = 89_000.0  # kg
# Fuel for the design range at the reference lift-to-drag ratio and take-off mass
# (Breguet's equation in ``wingmdo.problem``), so that the reference aircraft is consistent.
REFERENCE_FUEL: Final = 24606.781398835356  # kg

_REFERENCE_CST: Final = (
    # root: upper, lower
    (0.171532967973578, 0.401179832933232, 0.0531848086076108, 0.497431745457744, 0.100368626946100, 0.300641902860719),
    (-0.111985423009203, -0.188888116471069, 0.0228509335166110, -0.112488997348303, 0.0598958966755855, -0.0827224147205521),
    # kink: upper, lower
    (0.165304052301377, 0.122879445800336, 0.185189183026725, 0.162592899064516, 0.234377843933174, 0.171125701924061),
    (-0.0476912070163436, -0.0597546459872032, 0.0123870699588853, -0.170646646065291, 0.109334630114753, 0.0527239039499488),
    # tip: upper, lower
    (0.168418510137478, 0.262029639366784, 0.119186995817168, 0.330012322261130, 0.167373235439637, 0.235883802392390),
    (-0.0798383150127733, -0.124321381229136, 0.0176190017377482, -0.141567821706797, 0.0846152633951693, -0.0149992553853016),
)  # fmt: skip

REFERENCE: Final[FloatArray] = np.array(
    [7.00, 8.83886, 10.27, 16.95]
    + [value for row in _REFERENCE_CST for value in row]
    + [0.0, 0.0, 0.0]
    + [REFERENCE_LIFT_TO_DRAG, REFERENCE_MTOW, REFERENCE_FUEL]
)
REFERENCE.setflags(write=False)

# Scale that brings every variable to order one for the optimiser.
SCALE: Final[FloatArray] = np.array(
    [7.00, 8.83886, 10.27, 16.95]
    + [0.1] * 36
    + [10.0] * 3
    + [REFERENCE_LIFT_TO_DRAG, REFERENCE_MTOW, REFERENCE_FUEL]
)
SCALE.setflags(write=False)

_CST_LOWER: Final = (
    (0.01, 0.01, 0.01, 0.01, 0.01, 0.01), (-0.5, -0.5, -0.3, -0.5, -0.3, -0.5),
    (0.01, 0.01, 0.01, 0.01, 0.01, 0.01), (-0.5, -0.5, -0.5, -0.5, 0.01, -0.1),
    (0.01, 0.01, 0.01, 0.01, 0.01, 0.01), (-0.5, -0.5, 0.01, -0.5, 0.01, -0.5),
)  # fmt: skip
_CST_UPPER: Final = (
    (0.5, 0.8, 0.2, 0.8, 0.5, 0.6), (-0.01, -0.01, 0.3, 0.01, 0.5, 0.01),
    (0.5, 0.5, 0.5, 0.5, 0.6, 0.5), (0.1, 0.1, 0.3, 0.01, 0.5, 0.5),
    (0.5, 0.5, 0.5, 0.6, 0.5, 0.5), (0.01, 0.1, 0.5, 0.1, 0.5, 0.1),
)  # fmt: skip

LOWER: Final[FloatArray] = np.array(
    [0.8 * 7.00, 0.8 * 8.83886, 0.8 * 10.27, 0.8 * 16.95]
    + [value for row in _CST_LOWER for value in row]
    + [0.0, -3.0, -10.0]
    + [0.6 * REFERENCE_LIFT_TO_DRAG, 0.7 * REFERENCE_MTOW, 0.5 * REFERENCE_FUEL]
)
LOWER.setflags(write=False)

UPPER: Final[FloatArray] = np.array(
    [1.2 * 7.00, 1.2 * 8.83886, 1.2 * 10.27, 1.2 * 16.95]
    + [value for row in _CST_UPPER for value in row]
    + [0.0, 1.0, 1.0]
    + [1.6 * REFERENCE_LIFT_TO_DRAG, 1.1 * REFERENCE_MTOW, 1.1 * REFERENCE_FUEL]
)
UPPER.setflags(write=False)
# The root twist is fixed: the angle of attack of the wing is free, so only the twist
# relative to the root matters.

NAMES: Final[tuple[str, ...]] = (
    "root_chord",
    "tip_le_x",
    "tip_te_x",
    "semi_span",
    *(
        f"{section}_{surface}_{k + 1}"
        for section in SECTION_NAMES
        for surface in ("upper", "lower")
        for k in range(N_CST)
    ),
    "twist_root",
    "twist_kink",
    "twist_tip",
    "lift_to_drag",
    "mtow",
    "fuel",
)


@dataclass(frozen=True)
class Planform:
    """One half-wing seen from above: three stations joined by straight edges."""

    y: FloatArray  # spanwise position of root, kink, tip [m]
    x_le: FloatArray  # leading-edge x of the three stations [m]
    chord: FloatArray  # streamwise chord of the three stations [m]

    @property
    def semi_span(self) -> float:
        return float(self.y[2])

    @property
    def span(self) -> float:
        return 2.0 * self.semi_span

    @property
    def area(self) -> float:
        """Reference area of both half-wings [m2]."""
        return float(2.0 * np.sum(0.5 * (self.chord[:-1] + self.chord[1:]) * np.diff(self.y)))

    @property
    def aspect_ratio(self) -> float:
        return self.span**2 / self.area

    def chord_at(self, eta: FloatArray) -> FloatArray:
        """Streamwise chord at span fractions ``eta`` [m]."""
        return np.interp(np.asarray(eta) * self.semi_span, self.y, self.chord)

    def x_le_at(self, eta: FloatArray) -> FloatArray:
        """Leading-edge x at span fractions ``eta`` [m]."""
        return np.interp(np.asarray(eta) * self.semi_span, self.y, self.x_le)

    def sweep(self, chord_fraction: float) -> FloatArray:
        """Sweep angle of the line at ``chord_fraction`` for the two panels [rad]."""
        x = self.x_le + chord_fraction * self.chord
        return np.asarray(np.arctan2(np.diff(x), np.diff(self.y)), dtype=np.float64)

    def sweep_at(self, eta: FloatArray, chord_fraction: float) -> FloatArray:
        """Sweep of the panel that holds each span fraction ``eta`` [rad]."""
        sweep = self.sweep(chord_fraction)
        return np.asarray(
            np.where(np.asarray(eta) < KINK_ETA, sweep[0], sweep[1]), dtype=np.float64
        )


@dataclass(frozen=True)
class Design:
    """A design vector with named access to its parts."""

    x: FloatArray

    def __post_init__(self) -> None:
        if self.x.shape != (N_VARIABLES,):
            raise ValueError(f"a design vector has {N_VARIABLES} values, got shape {self.x.shape}")

    @classmethod
    def reference(cls) -> Design:
        return cls(REFERENCE.copy())

    @property
    def planform(self) -> Planform:
        root, tip_le, tip_te, semi_span = self.x[:4]
        return Planform(
            y=np.array([0.0, KINK_ETA * semi_span, semi_span]),
            x_le=np.array([0.0, KINK_ETA * tip_le, tip_le]),
            chord=np.array([root, root - KINK_ETA * tip_le, tip_te - tip_le]),
        )

    @property
    def upper(self) -> FloatArray:
        """Upper-surface CST coefficients of root, kink and tip, shape (3, 6)."""
        return self.x[I_CST].reshape(3, 2, N_CST)[:, 0, :]

    @property
    def lower(self) -> FloatArray:
        """Lower-surface CST coefficients of root, kink and tip, shape (3, 6)."""
        return self.x[I_CST].reshape(3, 2, N_CST)[:, 1, :]

    @property
    def twist(self) -> FloatArray:
        """Twist of root, kink and tip, positive nose up [deg]."""
        return self.x[I_TWIST]

    @property
    def lift_to_drag(self) -> float:
        return float(self.x[I_LIFT_TO_DRAG])

    @property
    def mtow(self) -> float:
        return float(self.x[I_MTOW])

    @property
    def fuel(self) -> float:
        return float(self.x[I_FUEL])

    def with_coupling(self, lift_to_drag: float, mtow: float, fuel: float) -> Design:
        """The same geometry with other values of the three coupling variables."""
        x = self.x.copy()
        x[I_LIFT_TO_DRAG], x[I_MTOW], x[I_FUEL] = lift_to_drag, mtow, fuel
        return Design(x)

    def twist_at(self, eta: FloatArray) -> FloatArray:
        """Twist at span fractions ``eta``, linear between the stations [deg]."""
        return np.interp(np.asarray(eta), SECTION_ETA, self.twist)

    def section_coefficients(self, eta: FloatArray) -> tuple[FloatArray, FloatArray]:
        """CST coefficients of the airfoil at span fractions ``eta``.

        The surface between two stations is ruled (straight lines join points at the same
        chord fraction), so the local shape is the chord-weighted mean of the two station
        shapes. CST is linear in its coefficients, so the same weights apply to them.

        Returns the upper and lower coefficients, each of shape (len(eta), 6).
        """
        eta = np.atleast_1d(np.asarray(eta, dtype=np.float64))
        chord = self.planform.chord
        inboard = eta < KINK_ETA
        a = np.where(inboard, 0, 1)
        eta_a = np.where(inboard, 0.0, KINK_ETA)
        eta_b = np.where(inboard, KINK_ETA, 1.0)
        s = (eta - eta_a) / (eta_b - eta_a)
        weight_b = s * chord[a + 1] / ((1.0 - s) * chord[a] + s * chord[a + 1])
        upper = (1.0 - weight_b)[:, None] * self.upper[a] + weight_b[:, None] * self.upper[a + 1]
        lower = (1.0 - weight_b)[:, None] * self.lower[a] + weight_b[:, None] * self.lower[a + 1]
        return upper, lower
