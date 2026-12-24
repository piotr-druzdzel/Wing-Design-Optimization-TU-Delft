"""Airfoil shapes from CST coefficients (Kulfan's class-shape transformation).

A surface is ``y(x) = sqrt(x) * (1 - x) * sum_k a_k B_k(x)`` with Bernstein polynomials
``B_k``: the class function gives a round nose and a sharp trailing edge, the coefficients
shape everything in between. Everything here is per unit chord.
"""

from __future__ import annotations

from math import comb
from typing import Final

import numpy as np

from wingmdo.design import FloatArray

_GAUSS_X, _GAUSS_W = np.polynomial.legendre.leggauss(24)
_THETA: Final[FloatArray] = (np.arange(400) + 0.5) * np.pi / 400


def bernstein(order: int, x: FloatArray) -> FloatArray:
    """Bernstein basis of the given order at ``x``; shape (len(x), order + 1)."""
    x = np.atleast_1d(np.asarray(x, dtype=np.float64))
    k = np.arange(order + 1)
    binomial = np.array([comb(order, int(i)) for i in k], dtype=np.float64)
    return np.asarray(binomial * x[:, None] ** k * (1.0 - x[:, None]) ** (order - k))


def class_function(x: FloatArray) -> FloatArray:
    x = np.asarray(x, dtype=np.float64)
    return np.asarray(np.sqrt(x) * (1.0 - x))


def surface(coefficients: FloatArray, x: FloatArray) -> FloatArray:
    """Surface ordinate y/c at chord fractions ``x``.

    ``coefficients`` has shape (..., n); the result has shape (..., len(x)).
    """
    coefficients = np.asarray(coefficients, dtype=np.float64)
    basis = bernstein(coefficients.shape[-1] - 1, x)
    return np.asarray(class_function(np.atleast_1d(x)) * (coefficients @ basis.T))


def thickness(upper: FloatArray, lower: FloatArray, x: FloatArray) -> FloatArray:
    """Thickness-to-chord at chord fractions ``x``."""
    return surface(upper, x) - surface(lower, x)


def max_thickness(upper: FloatArray, lower: FloatArray) -> FloatArray:
    """Largest thickness-to-chord, sampled on a fine grid."""
    x = np.linspace(0.02, 0.98, 97)
    return np.asarray(np.max(thickness(upper, lower, x), axis=-1))


def elevate(coefficients: FloatArray, n: int) -> FloatArray:
    """The same polynomial written with ``n`` Bernstein coefficients (degree elevation).

    Raising the degree of a Bernstein polynomial is exact, so the airfoil does not change.
    It lets six-coefficient shapes be passed to tools that expect eight.
    """
    out = np.asarray(coefficients, dtype=np.float64)
    while out.shape[-1] < n:
        m = out.shape[-1]
        j = np.arange(m + 1) / m
        padded_low = np.concatenate([np.zeros_like(out[..., :1]), out], axis=-1)
        padded_high = np.concatenate([out, np.zeros_like(out[..., :1])], axis=-1)
        out = j * padded_low + (1.0 - j) * padded_high
    return out


def box_area(upper: FloatArray, lower: FloatArray, front: float, rear: float) -> FloatArray:
    """Area between the surfaces from ``front`` to ``rear`` chord fraction, per chord squared."""
    x = 0.5 * (rear - front) * _GAUSS_X + 0.5 * (rear + front)
    return np.asarray(0.5 * (rear - front) * (thickness(upper, lower, x) @ _GAUSS_W))


def _camber_slope(upper: FloatArray, lower: FloatArray) -> FloatArray:
    """Slope of the camber line at the thin-airfoil stations, times the weight that
    removes the leading-edge singularity: returns (dz/dx)(theta) * sin(theta/2).
    """
    mean = 0.5 * (np.asarray(upper) + np.asarray(lower))
    order = mean.shape[-1] - 1
    x = 0.5 * (1.0 - np.cos(_THETA))
    shape = mean @ bernstein(order, x).T
    d_basis = order * (
        np.pad(bernstein(order - 1, x), ((0, 0), (1, 0)))
        - np.pad(bernstein(order - 1, x), ((0, 0), (0, 1)))
    )
    d_shape = mean @ d_basis.T
    # d/dx [sqrt(x)(1-x) S] * sqrt(x) = (0.5 (1-x) - x) S + x (1-x) S'
    return np.asarray((0.5 * (1.0 - x) - x) * shape + x * (1.0 - x) * d_shape)


def zero_lift_angle(upper: FloatArray, lower: FloatArray) -> FloatArray:
    """Zero-lift angle of attack from thin-airfoil theory [rad] (negative for positive camber)."""
    weighted_slope = _camber_slope(upper, lower)
    # alpha_L0 = -(1/pi) int dz/dx (cos(theta) - 1) dtheta, with cos - 1 = -2 sin^2(theta/2)
    integrand = weighted_slope * (-2.0 * np.sin(0.5 * _THETA))
    return np.asarray(-np.sum(integrand, axis=-1) * (_THETA[1] - _THETA[0]) / np.pi)


def moment_quarter_chord(upper: FloatArray, lower: FloatArray) -> FloatArray:
    """Pitching-moment coefficient about the quarter chord from thin-airfoil theory."""
    weighted_slope = _camber_slope(upper, lower)
    # cm = (1/2) int dz/dx (cos(2 theta) - cos(theta)) dtheta,
    # with cos(2 theta) - cos(theta) = -2 sin(3 theta / 2) sin(theta / 2)
    integrand = -weighted_slope * np.sin(1.5 * _THETA)
    return np.asarray(np.sum(integrand, axis=-1) * (_THETA[1] - _THETA[0]))
