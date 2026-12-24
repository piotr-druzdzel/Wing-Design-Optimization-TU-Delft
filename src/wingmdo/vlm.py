"""Lifting-line model of a swept wing: a row of horseshoe vortices (Weissinger's L-method).

Each spanwise strip carries one horseshoe vortex: a bound segment on the quarter-chord line
and two legs trailing downstream. The strength of every vortex follows from one condition
per strip: no flow through the wing at the three-quarter-chord point. That gives the
spanwise lift distribution, and the wake far downstream (the Trefftz plane) gives the
induced drag.

Compressibility enters through the Prandtl-Glauert rule: the same problem is solved on a
wing stretched in the flow direction by ``1 / sqrt(1 - M^2)``.

Lengths are in metres, circulation is per unit flight speed (so it has the unit metre).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from wingmdo.design import KINK_ETA, FloatArray, Planform


@dataclass(frozen=True)
class Lattice:
    """Spanwise strips of one half-wing."""

    eta: FloatArray  # span fraction of the strip centres
    y: FloatArray  # y of the strip centres [m]
    width: FloatArray  # strip widths [m]
    chord: FloatArray  # chord at the strip centres [m]
    x_quarter: FloatArray  # x of the quarter chord at the strip centres [m]
    y_edge: FloatArray  # y of the strip edges [m], one more than strips
    x_quarter_edge: FloatArray  # x of the quarter chord at the strip edges [m]
    x_control: FloatArray  # x of the three-quarter chord at the strip centres [m]


def strip_edges(n_inboard: int, n_outboard: int) -> FloatArray:
    """Span fractions of the strip edges: even inboard of the kink, denser towards the tip."""
    inboard = np.linspace(0.0, KINK_ETA, n_inboard + 1)
    theta = np.linspace(0.0, 0.5 * np.pi, n_outboard + 1)
    outboard = KINK_ETA + (1.0 - KINK_ETA) * np.sin(theta)
    return np.concatenate([inboard, outboard[1:]])


def strip_centres(n_inboard: int, n_outboard: int) -> FloatArray:
    """Span fractions where each strip is evaluated (mid-angle points on the outboard part)."""
    inboard = (np.arange(n_inboard) + 0.5) * KINK_ETA / n_inboard
    theta = (np.arange(n_outboard) + 0.5) * 0.5 * np.pi / n_outboard
    outboard = KINK_ETA + (1.0 - KINK_ETA) * np.sin(theta)
    return np.concatenate([inboard, outboard])


def build_lattice(planform: Planform, n_inboard: int = 10, n_outboard: int = 20) -> Lattice:
    edges = strip_edges(n_inboard, n_outboard)
    centres = strip_centres(n_inboard, n_outboard)
    chord = planform.chord_at(centres)
    x_le = planform.x_le_at(centres)
    return Lattice(
        eta=centres,
        y=centres * planform.semi_span,
        width=np.diff(edges) * planform.semi_span,
        chord=chord,
        x_quarter=x_le + 0.25 * chord,
        y_edge=edges * planform.semi_span,
        x_quarter_edge=planform.x_le_at(edges) + 0.25 * planform.chord_at(edges),
        x_control=x_le + 0.75 * chord,
    )


def _horseshoe(
    xp: FloatArray, yp: FloatArray, xa: FloatArray, ya: FloatArray, xb: FloatArray, yb: FloatArray
) -> FloatArray:
    """Upwash at points P from unit horseshoe vortices with bound segment A to B.

    All points lie in the plane of the wing. Result has shape (len(P), len(A)).
    """
    dx1, dy1 = xp[:, None] - xa[None, :], yp[:, None] - ya[None, :]
    dx2, dy2 = xp[:, None] - xb[None, :], yp[:, None] - yb[None, :]
    r1, r2 = np.hypot(dx1, dy1), np.hypot(dx2, dy2)
    x0, y0 = (xb - xa)[None, :], (yb - ya)[None, :]
    cross = dx1 * dy2 - dy1 * dx2
    bound = ((x0 * dx1 + y0 * dy1) / r1 - (x0 * dx2 + y0 * dy2) / r2) / cross
    legs = -(1.0 + dx1 / r1) / dy1 + (1.0 + dx2 / r2) / dy2
    return np.asarray((bound + legs) / (4.0 * np.pi))


def influence(lattice: Lattice, mach: float) -> FloatArray:
    """Upwash at each control point per unit circulation of each strip, both half-wings."""
    stretch = 1.0 / np.sqrt(1.0 - mach * mach)
    xp, yp = lattice.x_control * stretch, lattice.y
    xa, ya = lattice.x_quarter_edge[:-1] * stretch, lattice.y_edge[:-1]
    xb, yb = lattice.x_quarter_edge[1:] * stretch, lattice.y_edge[1:]
    return _horseshoe(xp, yp, xa, ya, xb, yb) + _horseshoe(xp, yp, xb, -yb, xa, -ya)


def far_wake_downwash(lattice: Lattice) -> FloatArray:
    """Upwash far downstream at each strip centre per unit circulation of each strip."""
    y = lattice.y[:, None]
    ya, yb = lattice.y_edge[None, :-1], lattice.y_edge[None, 1:]
    own = 1.0 / (ya - y) - 1.0 / (yb - y)
    mirror = 1.0 / (-yb - y) - 1.0 / (-ya - y)
    return np.asarray((own + mirror) / (2.0 * np.pi))


@dataclass(frozen=True)
class LiftDistribution:
    """Solution of the lifting-line model at one lift coefficient."""

    lattice: Lattice
    alpha: float  # angle of attack of the wing [rad]
    circulation: FloatArray  # per unit flight speed [m]
    lift_coefficient: float
    induced_drag_coefficient: float

    @property
    def section_lift_coefficient(self) -> FloatArray:
        return 2.0 * self.circulation / self.lattice.chord

    @property
    def span_efficiency(self) -> float:
        lat = self.lattice
        span = 2.0 * float(lat.y_edge[-1])
        area = 2.0 * float(np.sum(lat.chord * lat.width))
        aspect_ratio = span * span / area
        return self.lift_coefficient**2 / (np.pi * aspect_ratio * self.induced_drag_coefficient)


def solve(
    lattice: Lattice,
    local_incidence: FloatArray,
    lift_coefficient: float,
    mach: float,
    area: float,
) -> LiftDistribution:
    """Lift distribution at a given wing lift coefficient.

    ``local_incidence`` is twist minus the section zero-lift angle [rad]: the angle each
    strip already has to the flow when the wing angle of attack is zero.
    """
    matrix = influence(lattice, mach)
    # Circulation is linear in the angle of attack: solve for a unit angle and for the
    # built-in incidence, then pick the angle that gives the lift asked for.
    per_alpha = np.linalg.solve(matrix, -np.ones_like(local_incidence))
    built_in = np.linalg.solve(matrix, -local_incidence)
    to_cl = 4.0 * lattice.width / area
    alpha = (lift_coefficient - to_cl @ built_in) / (to_cl @ per_alpha)
    circulation = built_in + alpha * per_alpha
    downwash = far_wake_downwash(lattice) @ circulation
    induced = -2.0 * float(np.sum(circulation * downwash * lattice.width)) / area
    return LiftDistribution(
        lattice=lattice,
        alpha=float(alpha),
        circulation=circulation,
        lift_coefficient=float(to_cl @ circulation),
        induced_drag_coefficient=induced,
    )
