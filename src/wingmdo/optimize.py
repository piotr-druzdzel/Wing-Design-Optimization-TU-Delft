"""Two ways of running the coupled optimisation (two MDO architectures).

IDF, individual discipline feasible
    The three coupling values are extra design variables. The optimiser is free to pick
    values that do not match what the disciplines compute, as long as three equality
    constraints close the gaps at the optimum. Every evaluation is a single pass through
    the disciplines.

MDF, multidisciplinary feasible
    The optimiser only sees the geometry. For every geometry it asks about, the coupling
    values are iterated until they are consistent, so every point it visits is a consistent
    aircraft, at the price of several passes through the disciplines per evaluation.

Both use SLSQP (sequential quadratic programming) with forward-difference gradients, minimise
the fuel mass and share the same inequality constraints.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

from wingmdo import problem
from wingmdo.design import (
    I_FUEL,
    LOWER,
    N_GEOMETRY,
    REFERENCE_FUEL,
    SCALE,
    UPPER,
    Design,
    FloatArray,
)

FD_STEP_IDF = 1e-6
FD_STEP_MDF = 1e-5


@dataclass
class Step:
    """State after one iteration of the optimiser."""

    iteration: int
    passes: int  # passes through the disciplines so far
    fuel: float  # kg
    inconsistency: float  # largest relative gap between coupling values assumed and computed
    worst_margin: float  # smallest inequality margin (negative = violated)


@dataclass
class Result:
    architecture: str
    design: Design  # final design with consistent coupling values
    success: bool
    message: str
    iterations: int
    passes: int
    history: list[Step] = field(default_factory=list)


class _Counter:
    def __init__(self) -> None:
        self.passes = 0


def _forward_jacobian(
    function: Callable[[FloatArray], FloatArray],
    z: FloatArray,
    base: FloatArray,
    step: float,
    free: NDArray[np.bool_],
) -> FloatArray:
    """Jacobian by forward differences; columns of frozen variables stay zero."""
    jacobian = np.zeros((len(base), len(z)))
    for i in np.flatnonzero(free):
        moved = z.copy()
        moved[i] += step
        jacobian[:, i] = (function(moved) - base) / step
    return jacobian


def optimise_idf(
    start: Design,
    lower: FloatArray = LOWER,
    upper: FloatArray = UPPER,
    max_iterations: int = 1500,
    tolerance: float = 1e-9,
) -> Result:
    counter = _Counter()
    history: list[Step] = []
    free = upper > lower

    def constraints(z: FloatArray) -> FloatArray:
        design = Design(z * SCALE)
        counter.passes += 1
        gaps = problem.consistency(problem.analyse(design))
        return np.concatenate([gaps, problem.margins(design)])

    cache: dict[bytes, tuple[FloatArray, FloatArray]] = {}

    def evaluate(z: FloatArray) -> tuple[FloatArray, FloatArray]:
        key = z.tobytes()
        if key not in cache:
            cache.clear()
            base = constraints(z)
            cache[key] = (base, _forward_jacobian(constraints, z, base, FD_STEP_IDF, free))
        return cache[key]

    gradient = np.zeros(len(SCALE))
    gradient[I_FUEL] = SCALE[I_FUEL] / REFERENCE_FUEL

    def record(z: FloatArray) -> None:
        values = evaluate(z)[0]
        history.append(
            Step(
                iteration=len(history),
                passes=counter.passes,
                fuel=float(z[I_FUEL] * SCALE[I_FUEL]),
                inconsistency=float(np.max(np.abs(values[:3]))),
                worst_margin=float(np.min(values[3:])),
            )
        )

    z0 = np.clip(start.x, lower, upper) / SCALE
    record(z0)
    outcome = minimize(
        lambda z: float(z[I_FUEL] * SCALE[I_FUEL] / REFERENCE_FUEL),
        z0,
        jac=lambda z: gradient,
        method="SLSQP",
        bounds=list(zip(lower / SCALE, upper / SCALE, strict=True)),
        constraints=[
            {
                "type": "eq",
                "fun": lambda z: evaluate(z)[0][:3],
                "jac": lambda z: evaluate(z)[1][:3],
            },
            {
                "type": "ineq",
                "fun": lambda z: evaluate(z)[0][3:],
                "jac": lambda z: evaluate(z)[1][3:],
            },
        ],
        callback=record,
        options={"maxiter": max_iterations, "ftol": tolerance},
    )
    return Result(
        architecture="IDF",
        design=Design(outcome.x * SCALE),
        success=bool(outcome.success),
        message=str(outcome.message),
        iterations=int(outcome.nit),
        passes=counter.passes,
        history=history,
    )


def optimise_mdf(
    start: Design,
    lower: FloatArray = LOWER,
    upper: FloatArray = UPPER,
    max_iterations: int = 1500,
    tolerance: float = 1e-9,
) -> Result:
    counter = _Counter()
    history: list[Step] = []
    scale = SCALE[:N_GEOMETRY]
    free = (upper > lower)[:N_GEOMETRY]
    warm = {"design": start}

    def consistent(z: FloatArray, keep: bool = False) -> Design:
        x = warm["design"].x.copy()
        x[:N_GEOMETRY] = z * scale
        design, passes = problem.converge(Design(x), tolerance=1e-11)
        counter.passes += passes
        if keep:
            warm["design"] = design
        return design

    def outputs(z: FloatArray, keep: bool = False) -> FloatArray:
        design = consistent(z, keep)
        return np.concatenate([[design.fuel / REFERENCE_FUEL], problem.margins(design)])

    cache: dict[bytes, tuple[FloatArray, FloatArray]] = {}

    def evaluate(z: FloatArray) -> tuple[FloatArray, FloatArray]:
        key = z.tobytes()
        if key not in cache:
            cache.clear()
            base = outputs(z, keep=True)
            cache[key] = (base, _forward_jacobian(outputs, z, base, FD_STEP_MDF, free))
        return cache[key]

    def record(z: FloatArray) -> None:
        values = evaluate(z)[0]
        history.append(
            Step(
                iteration=len(history),
                passes=counter.passes,
                fuel=float(values[0] * REFERENCE_FUEL),
                inconsistency=0.0,
                worst_margin=float(np.min(values[1:])),
            )
        )

    z0 = np.clip(start.x, lower, upper)[:N_GEOMETRY] / scale
    record(z0)
    outcome = minimize(
        lambda z: float(evaluate(z)[0][0]),
        z0,
        jac=lambda z: evaluate(z)[1][0],
        method="SLSQP",
        bounds=list(zip(lower[:N_GEOMETRY] / scale, upper[:N_GEOMETRY] / scale, strict=True)),
        constraints=[
            {
                "type": "ineq",
                "fun": lambda z: evaluate(z)[0][1:],
                "jac": lambda z: evaluate(z)[1][1:],
            }
        ],
        callback=record,
        options={"maxiter": max_iterations, "ftol": tolerance},
    )
    return Result(
        architecture="MDF",
        design=consistent(outcome.x),
        success=bool(outcome.success),
        message=str(outcome.message),
        iterations=int(outcome.nit),
        passes=counter.passes,
        history=history,
    )
