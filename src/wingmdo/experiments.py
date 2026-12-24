"""The numerical experiments behind the README; each writes one JSON file to ``results/``.

``reference``
    The reference wing analysed with the three disciplines, and the calibration constants.
``validation``
    The open models next to 1,563 recorded evaluations of the original course tools
    (TU Delft's Q3D aerodynamic solver and EMWET weight estimation).
``freedoms``
    Five optimisations that differ in what the optimiser may change: twist only, twist and
    airfoil shapes, twist and planform, everything inside today's 36 m airport gate limit,
    everything with the span allowed to grow by 20 %.
``starts``
    The full problem started from the reference and from five scattered designs, to see
    whether they end at the same place.
``architectures``
    The same problem solved with the two MDO architectures, IDF and MDF.
``sensitivity``
    How much the result depends on three things: the constant of the wave-drag law (the
    full problem again with half and with twice its value), the bound that holds the sweep
    (the full problem again with that bound moved), and the wing mass of the reference
    design. Also two what-ifs behind statements of the README.
"""

from __future__ import annotations

import csv
import json
import time
from collections.abc import Callable
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Final

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

from wingmdo import aero, airfoil, optimize, problem, structure
from wingmdo.design import (
    I_CST,
    I_SEMI_SPAN,
    I_TIP_LE_X,
    I_TIP_TE_X,
    I_TWIST,
    LOWER,
    N_GEOMETRY,
    NAMES,
    REFERENCE,
    REFERENCE_AREA,
    REFERENCE_FUEL,
    REFERENCE_LIFT_TO_DRAG,
    REFERENCE_MTOW,
    UPPER,
    Design,
    FloatArray,
)

ROOT: Final = Path(__file__).resolve().parents[2]
RESULTS: Final = ROOT / "results"
RECORDED: Final = ROOT / "reference" / "original_tool_evaluations.csv"
EMWET_CASE: Final = ROOT / "reference" / "emwet_case"
GATE_SPAN: Final = 36.0  # m, ICAO aerodrome code C: wingspan below 36 m
SAME_INPUT: Final = 1e-5  # relative difference below which two recorded inputs count as equal
NEAR: Final = 0.01  # "near" a design: every geometry variable within this fraction of its range
N_STARTS: Final = 5
START_SPREAD: Final = 0.25  # scattered starts sit within this fraction of the bound range
SEED: Final = 2026
WAVE_DRAG_FACTORS: Final = (10.0, 40.0)  # half and twice the constant of Lock's law
RELAXED_TIP_BOUND: Final = (
    0.7  # lower bound of the tip position in the sweep study, of the reference value
)
ALONG_SPAN_OF_PRESSURE_CUT: Final = 0.72

# The constants the original assignment used with the recorded tools.
RECORDED_REFERENCE_WING_DRAG: Final = 0.0248  # Q3D, wing of the reference design
RECORDED_CASE_WING_MASS: Final = 11276.2  # kg, EMWET, the one complete sizing on record


def _round(value: Any) -> Any:
    if isinstance(value, float | np.floating):
        return float(f"{float(value):.7g}")
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, np.ndarray):
        return [_round(v) for v in value.tolist()]
    if isinstance(value, dict):
        # Design vectors are kept in full, so that a stored design is exactly the one analysed.
        return {
            k: (np.asarray(v, dtype=np.float64).tolist() if k == "x" else _round(v))
            for k, v in value.items()
        }
    if isinstance(value, list | tuple):
        return [_round(v) for v in value]
    return value


def write(name: str, payload: dict[str, Any]) -> Path:
    RESULTS.mkdir(exist_ok=True)
    path = RESULTS / f"{name}.json"
    path.write_text(json.dumps(_round(payload), indent=1) + "\n")
    return path


def read(name: str) -> dict[str, Any]:
    payload: dict[str, Any] = json.loads((RESULTS / f"{name}.json").read_text())
    return payload


def freedom(key: str) -> dict[str, Any]:
    """Stored result of one of the five optimisations of ``freedoms``."""
    run: dict[str, Any] = read("freedoms")["runs"][key]
    return run


def describe(
    design: Design, lower: FloatArray = LOWER, upper: FloatArray = UPPER
) -> dict[str, Any]:
    """Numbers that characterise one consistent design; ``lower`` and ``upper`` are the
    bounds it was optimised within."""
    analysis = problem.analyse(design)
    planform = design.planform
    wing = analysis.wing
    margins = problem.margins(design)
    free = upper > lower
    return {
        "x": design.x,
        "fuel": design.fuel,
        "mtow": design.mtow,
        "lift_to_drag": design.lift_to_drag,
        "wing_mass": analysis.wing_mass,
        "box_mass": analysis.box.box_mass,
        "span": planform.span,
        "area": planform.area,
        "aspect_ratio": planform.aspect_ratio,
        "root_chord": planform.chord[0],
        "kink_chord": planform.chord[1],
        "tip_chord": planform.chord[2],
        "sweep_quarter_chord_outboard_deg": np.degrees(planform.sweep(0.25)[1]),
        "sweep_leading_edge_deg": np.degrees(planform.sweep(0.0)[1]),
        "twist_deg": design.twist,
        "max_thickness": airfoil.max_thickness(design.upper, design.lower),
        "cl": wing.cl,
        "cd_induced": wing.cd_induced,
        "cd_viscous": wing.cd_viscous,
        "cd_wave": wing.cd_wave,
        "cd_rest": analysis.cd_rest,
        "span_efficiency": wing.lift.span_efficiency,
        "wing_loading": design.mtow / planform.area,
        "tank_capacity": structure.tank_capacity(design),
        "max_inconsistency": np.max(np.abs(problem.consistency(analysis))),
        "worst_margin": np.min(margins),
        "active_constraints": [
            name
            for name, margin in zip(problem.CONSTRAINT_NAMES, margins, strict=True)
            if margin < 1e-5
        ],
        "at_lower_bound": [
            NAMES[i]
            for i in range(N_GEOMETRY)
            if free[i] and design.x[i] - lower[i] < 1e-6 * (upper[i] - lower[i])
        ],
        "at_upper_bound": [
            NAMES[i]
            for i in range(N_GEOMETRY)
            if free[i] and upper[i] - design.x[i] < 1e-6 * (upper[i] - lower[i])
        ],
        "free_geometry_variables": int(np.sum(free[:N_GEOMETRY])),
        "min_confidence": np.min(wing.sections.confidence),
    }


def _history(result: optimize.Result) -> list[dict[str, float]]:
    return [
        {
            "iteration": s.iteration,
            "passes": s.passes,
            "fuel": s.fuel,
            "inconsistency": s.inconsistency,
            "worst_margin": s.worst_margin,
        }
        for s in result.history
    ]


def _run(
    result: optimize.Result, lower: FloatArray = LOWER, upper: FloatArray = UPPER
) -> dict[str, Any]:
    return {
        "architecture": result.architecture,
        "success": result.success,
        "message": result.message,
        "iterations": result.iterations,
        "passes": result.passes,
        "history": _history(result),
        **describe(result.design, lower, upper),
    }


# --- the reference aircraft -------------------------------------------------------------


def _seconds_per_pass(repeats: int = 50) -> float:
    """Wall-clock time of one pass through the three disciplines on this machine."""
    design = Design.reference()
    problem.analyse(design)
    start = time.perf_counter()
    for _ in range(repeats):
        problem.analyse(design)
    return (time.perf_counter() - start) / repeats


def fuel_without_wave_drag() -> float:
    """Fuel mass of the reference aircraft if its wing had no wave drag, all else equal [kg].

    A yardstick for how much of the saving rests on the wave-drag model.
    """
    design = Design.reference()
    cal = problem.calibration()
    mtow, fuel = design.mtow, design.fuel
    for _ in range(200):
        cl = aero.cruise_lift_coefficient(design, mtow, fuel)
        wing = aero.wing_aero(design, cl)
        ratio = cl / (wing.cd - wing.cd_wave + cal.rest_drag_area / design.planform.area)
        new_fuel = problem.breguet_fuel(ratio, mtow)
        new_mtow = problem.wing_box(design, mtow).wing_mass + cal.rest_mass + new_fuel
        change = abs(new_fuel / fuel - 1.0) + abs(new_mtow / mtow - 1.0)
        mtow, fuel = new_mtow, new_fuel
        if change < 1e-11:
            return fuel
    raise RuntimeError("the coupled analysis did not converge")


def reference() -> dict[str, Any]:
    cal = problem.calibration()
    consistent, passes = problem.converge(Design.reference())
    return {
        "calibration": {
            "cd_rest": cal.rest_drag_area / REFERENCE_AREA,
            "rest_mass": cal.rest_mass,
            "wing_drag": cal.reference_wing_drag,
            "wing_mass": cal.reference_wing_mass,
            "tank_volume": cal.reference_tank_volume,
        },
        "assumed": {
            "lift_to_drag": REFERENCE_LIFT_TO_DRAG,
            "mtow": REFERENCE_MTOW,
            "fuel": REFERENCE_FUEL,
        },
        "passes_to_converge": passes,
        "fuel_without_wave_drag": fuel_without_wave_drag(),
        "seconds_per_pass": _seconds_per_pass(),
        **describe(consistent),
    }


# --- comparison with the recorded evaluations of the original tools ----------------------


def recorded_evaluations() -> tuple[FloatArray, FloatArray, FloatArray]:
    """Design vectors, Q3D lift-to-drag ratios and EMWET wing masses (NaN where a tool failed)."""
    with RECORDED.open() as handle:
        rows = list(csv.DictReader(handle))
    designs = np.array(
        [
            [float(row[name]) for name in NAMES[:N_GEOMETRY]]
            + [REFERENCE_LIFT_TO_DRAG, float(row["mtow"]), float(row["fuel"])]
            for row in rows
        ]
    )
    ratio = np.array([float(row["lift_to_drag_q3d"] or "nan") for row in rows])
    mass = np.array([float(row["wing_mass_emwet"] or "nan") for row in rows])
    return designs, ratio, mass


def _inputs(designs: FloatArray) -> FloatArray:
    """What the tools were given: geometry, take-off mass and fuel mass (not the lift-to-drag guess)."""
    return np.delete(designs, N_GEOMETRY, axis=-1)


def distinct_designs(designs: FloatArray) -> NDArray[np.intp]:
    """Indices of the evaluations that differ in more than one input from every earlier one.

    Most recorded evaluations repeat an earlier one or differ from it in a single variable.
    Counting those as separate designs would overstate how much of the design space the
    record covers.
    """
    inputs = _inputs(designs)
    scale = np.maximum(1.0, np.abs(inputs))
    kept = [0]
    for i in range(1, len(inputs)):
        changed = np.sum(np.abs(inputs[:i] - inputs[i]) > SAME_INPUT * scale[i], axis=1)
        if changed.min() > 1:
            kept.append(i)
    return np.array(kept, dtype=np.intp)


def near(designs: FloatArray, target: FloatArray, fraction: float = NEAR) -> NDArray[np.bool_]:
    """Which designs have every geometry variable within ``fraction`` of its range of ``target``."""
    span = (UPPER - LOWER)[:N_GEOMETRY]
    free = span > 0.0
    gap = np.abs(designs[..., :N_GEOMETRY] - target[:N_GEOMETRY])
    return np.asarray(np.all(gap[..., free] <= fraction * span[free], axis=-1))


def _agreement(recorded: FloatArray, model: FloatArray) -> dict[str, float]:
    ratio = model / recorded
    return {
        "n": len(recorded),
        "correlation": float(np.corrcoef(recorded, model)[0, 1]),
        "mean_ratio": float(np.mean(ratio)),
        "lowest_ratio": float(np.min(ratio)),
        "highest_ratio": float(np.max(ratio)),
        "mean_abs_error_pct": float(100.0 * np.mean(np.abs(ratio - 1.0))),
    }


def _repeats(designs: FloatArray, values: FloatArray) -> dict[str, float]:
    """How much the recorded value differs between evaluations of identical inputs."""
    groups: dict[bytes, list[float]] = {}
    for x, value in zip(_inputs(designs), values, strict=True):
        if np.isfinite(value):
            groups.setdefault(x.tobytes(), []).append(float(value))
    spreads = np.array([max(group) - min(group) for group in groups.values() if len(group) > 1])
    return {
        "groups": len(spreads),
        "groups_within_0.004": int(np.sum(spreads <= 0.004)),
        "largest_difference": float(spreads.max()),
    }


def coefficient_steps(designs: FloatArray, values: FloatArray) -> list[tuple[int, int]]:
    """Pairs (evaluation, earlier evaluation) that differ in exactly one input, an airfoil
    coefficient, both with a recorded value.

    An evaluation that repeats an earlier one is left out, so every step counts once; of
    several earlier partners the latest is taken.
    """
    inputs = _inputs(designs)
    scale = np.maximum(1.0, np.abs(inputs))
    pairs = []
    for i in range(1, len(inputs)):
        if not np.isfinite(values[i]):
            continue
        differs = np.abs(inputs[:i] - inputs[i]) > SAME_INPUT * scale[i]
        count = differs.sum(axis=1)
        if count.min() == 0:
            continue
        in_coefficient = differs[:, I_CST].sum(axis=1) == 1
        partners = np.flatnonzero((count == 1) & in_coefficient & np.isfinite(values[:i]))
        if len(partners):
            pairs.append((i, int(partners[-1])))
    return pairs


def _step_statistics(designs: FloatArray, recorded: FloatArray) -> dict[str, float]:
    """How the recorded lift-to-drag ratio and the model answer a step in one airfoil coefficient."""
    pairs = coefficient_steps(designs, recorded)
    model: dict[int, float] = {}
    for index in sorted({index for pair in pairs for index in pair}):
        design = Design(designs[index])
        model[index] = problem.lift_to_drag(design, design.mtow, design.fuel)[0]
    inputs = _inputs(designs)
    size = np.array([np.max(np.abs(inputs[i] - inputs[j])) for i, j in pairs])
    change_recorded = np.array([recorded[i] - recorded[j] for i, j in pairs])
    change_model = np.array([model[i] - model[j] for i, j in pairs])
    return {
        "n": len(pairs),
        "median_step": float(np.median(size)),
        "median_change_recorded": float(np.median(np.abs(change_recorded))),
        "share_above_0.1": float(np.mean(np.abs(change_recorded) > 0.1)),
        "largest_change_recorded": float(np.max(np.abs(change_recorded))),
        "median_change_model": float(np.median(np.abs(change_model))),
        "correlation": float(np.corrcoef(change_recorded, change_model)[0, 1]),
    }


def _ranges(designs: FloatArray) -> dict[str, list[float]]:
    """Smallest and largest value of a few geometric quantities over the given designs."""
    rows = []
    for x in designs:
        design = Design(x)
        planform = design.planform
        thickness = airfoil.max_thickness(design.upper, design.lower)
        rows.append(
            [
                planform.span,
                planform.aspect_ratio,
                np.degrees(planform.sweep(0.25)[1]),
                100 * thickness[0],
                100 * thickness[1],
                100 * thickness[2],
            ]
        )
    table = np.array(rows)
    names = ("span", "aspect_ratio", "sweep", "thickness_root", "thickness_kink", "thickness_tip")
    return {
        name: [float(table[:, k].min()), float(table[:, k].max())] for k, name in enumerate(names)
    }


def _case_design() -> FloatArray:
    return np.array(json.loads((EMWET_CASE / "design.json").read_text())["x"])


def validation() -> dict[str, Any]:
    designs, recorded_ratio, recorded_mass = recorded_evaluations()
    distinct = distinct_designs(designs)
    model_ratio = np.full(len(designs), np.nan)
    model_mass = np.full(len(designs), np.nan)
    for i in distinct:
        design = Design(designs[i])
        model_mass[i] = problem.wing_box(design, design.mtow).wing_mass
        model_ratio[i], _, _ = problem.lift_to_drag(design, design.mtow, design.fuel)

    # A group of the distinct designs lies close to one design: the last one recorded, which
    # is also the design of the one complete EMWET sizing. It is reported apart.
    near_last = near(designs, _case_design())
    with_mass = distinct[np.isfinite(recorded_mass[distinct])]
    with_ratio = distinct[np.isfinite(recorded_ratio[distinct])]

    def split(rows: NDArray[np.intp], recorded: FloatArray, model: FloatArray) -> dict[str, Any]:
        others, close = rows[~near_last[rows]], rows[near_last[rows]]
        return {
            **_agreement(recorded[rows], model[rows]),
            "others": _agreement(recorded[others], model[others]),
            "near_last": _agreement(recorded[close], model[close]),
            "recorded": recorded[rows],
            "model": model[rows],
            "is_near_last": near_last[rows],
        }

    cal = problem.calibration()
    mass_ratio = model_mass[with_mass] / recorded_mass[with_mass]
    above = np.sort(mass_ratio[mass_ratio > 1.0])
    # Which designs are closest to the reference: largest gap in any geometry variable,
    # as a fraction of the variable's range.
    span = (UPPER - LOWER)[:N_GEOMETRY]
    free = span > 0.0
    gap = np.max(
        np.abs(designs[with_mass][:, :N_GEOMETRY] - REFERENCE[:N_GEOMETRY])[:, free] / span[free],
        axis=1,
    )
    nearest = np.argsort(gap)[: len(above)]  # the reference itself comes first, with no gap
    close = with_ratio[near_last[with_ratio]]
    return {
        "n_recorded": len(designs),
        "n_distinct_designs": len(distinct),
        "near_fraction": NEAR,
        "wing_mass": {
            **split(with_mass, recorded_mass, model_mass),
            "median_ratio": float(np.median(mass_ratio)),
            "ratio_5_to_95": np.percentile(mass_ratio, [5.0, 95.0]),
            "ratios_above_one": above,
            "above_one_are_reference_and_nearest": bool(
                set(nearest.tolist()) == set(np.flatnonzero(mass_ratio > 1.0).tolist())
            ),
            "reference_ratio": float(mass_ratio[0]),
        },
        "lift_to_drag": {
            **split(with_ratio, recorded_ratio, model_ratio),
            "near_last_recorded_range": [
                float(recorded_ratio[close].min()),
                float(recorded_ratio[close].max()),
            ],
            "near_last_model_range": [
                float(model_ratio[close].min()),
                float(model_ratio[close].max()),
            ],
            "repeats": _repeats(designs, recorded_ratio),
            "coefficient_steps": _step_statistics(designs, recorded_ratio),
        },
        "recorded_ranges": {
            "with_wing_mass": _ranges(designs[with_mass]),
            "with_lift_to_drag": _ranges(designs[with_ratio]),
        },
        "reference_design": {
            "recorded_wing_drag": RECORDED_REFERENCE_WING_DRAG,
            "model_wing_drag": cal.reference_wing_drag,
            "recorded_wing_mass": float(recorded_mass[0]),
            "model_wing_mass": cal.reference_wing_mass,
        },
        "emwet_case": emwet_case(),
    }


def reference_mass_offset() -> float:
    """How much heavier the reference wing is in this model than it would be if the model
    stood to EMWET there as it does for the typical recorded design [kg]."""
    designs, _, recorded_mass = recorded_evaluations()
    rows = distinct_designs(designs)
    rows = rows[np.isfinite(recorded_mass[rows])]
    model = np.array([problem.wing_box(Design(designs[i]), designs[i, -2]).wing_mass for i in rows])
    typical = float(np.median(model / recorded_mass[rows]))
    return float(model[0] - typical * recorded_mass[0])


def emwet_case() -> dict[str, Any]:
    """The one recorded sizing with its own loads: same loads in, panel thickness out."""
    design = Design(_case_design())
    loads_table = np.loadtxt(EMWET_CASE / "loads.txt")
    table = np.loadtxt(EMWET_CASE / "sizing.txt")
    own = aero.pull_up_loads(design, design.mtow)
    recorded_loads = aero.PullUpLoads(
        eta=own.eta,
        y=own.y,
        width=own.width,
        x_quarter=own.x_quarter,
        lift=np.interp(own.eta, loads_table[:, 0], loads_table[:, 1]),
        moment=own.moment,
    )
    box = structure.size_wing_box(design, recorded_loads)
    box_own = structure.size_wing_box(design, own)
    eta = table[:, 0]
    return {
        "eta": eta,
        "recorded_upper_mm": table[:, 2],
        "recorded_lower_mm": table[:, 3],
        "recorded_front_spar_mm": table[:, 4],
        "recorded_rear_spar_mm": table[:, 5],
        "model_upper_mm": 1e3 * np.interp(eta, box.eta, box.upper),
        "model_lower_mm": 1e3 * np.interp(eta, box.eta, box.lower),
        "recorded_wing_mass": RECORDED_CASE_WING_MASS,
        "model_wing_mass_recorded_loads": box.wing_mass,
        "model_wing_mass_own_loads": box_own.wing_mass,
    }


# --- optimisations ----------------------------------------------------------------------

FREEDOMS: Final[tuple[tuple[str, str], ...]] = (
    ("twist", "twist"),
    ("airfoils", "twist + airfoil shapes"),
    ("planform", "twist + planform"),
    ("gate", "everything, span within the 36 m gate limit"),
    ("full", "everything, span up to +20 %"),
)


def bounds(free: str) -> tuple[FloatArray, FloatArray]:
    """Bounds for one of the ``FREEDOMS``: frozen variables get equal lower and upper bounds."""
    lower, upper = REFERENCE.copy(), REFERENCE.copy()
    lower[N_GEOMETRY:], upper[N_GEOMETRY:] = LOWER[N_GEOMETRY:], UPPER[N_GEOMETRY:]
    lower[I_TWIST], upper[I_TWIST] = LOWER[I_TWIST], UPPER[I_TWIST]
    if free in ("airfoils", "gate", "full"):
        lower[I_CST], upper[I_CST] = LOWER[I_CST], UPPER[I_CST]
    if free in ("planform", "gate", "full"):
        lower[:4], upper[:4] = LOWER[:4], UPPER[:4]
    if free == "gate":
        upper[I_SEMI_SPAN] = 0.5 * GATE_SPAN
    return lower, upper


def _freedom(free: str) -> dict[str, Any]:
    lower, upper = bounds(free)
    return _run(optimize.optimise_idf(Design.reference(), lower, upper), lower, upper)


def _scattered_start(index: int) -> dict[str, Any]:
    rng = np.random.default_rng([SEED, index])
    span = UPPER - LOWER
    x = np.clip(
        REFERENCE + START_SPREAD * span * rng.uniform(-1.0, 1.0, len(REFERENCE)), LOWER, UPPER
    )
    x[N_GEOMETRY:] = REFERENCE[N_GEOMETRY:]
    start = Design(x)
    planform = start.planform
    return {
        "start": {
            "x": start.x,
            "span": planform.span,
            "area": planform.area,
            "sweep_quarter_chord_outboard_deg": np.degrees(planform.sweep(0.25)[1]),
            "worst_margin": float(np.min(problem.margins(start))),
        },
        **_run(optimize.optimise_idf(start)),
    }


def _mdf() -> dict[str, Any]:
    return _run(optimize.optimise_mdf(Design.reference()))


_VARIANT_KEYS: Final = (
    "x",
    "fuel",
    "lift_to_drag",
    "wing_mass",
    "span",
    "area",
    "cd_wave",
    "sweep_quarter_chord_outboard_deg",
    "tip_chord",
    "max_inconsistency",
    "worst_margin",
    "at_lower_bound",
    "at_upper_bound",
)


def _wave_drag_variant(factor: float) -> dict[str, Any]:
    """The full problem with another constant in Lock's law: calibrated again at the
    reference design, then optimised again."""
    aero.SETTINGS.wave_drag_factor = factor
    problem.calibration.cache_clear()
    try:
        cal = problem.calibration()
        start = Design.reference()
        wing = problem.analyse(start).wing
        result = optimize.optimise_idf(start)
        described = describe(result.design)
        return {
            "factor": factor,
            "reference_cd_wave": wing.cd_wave,
            "reference_wing_drag": cal.reference_wing_drag,
            "success": result.success,
            **{key: described[key] for key in _VARIANT_KEYS},
        }
    finally:
        aero.SETTINGS.wave_drag_factor = aero.Settings().wave_drag_factor
        problem.calibration.cache_clear()


def _relaxed_sweep() -> dict[str, Any]:
    """The full problem with the lower bounds on the tip position moved forward, to see
    whether the sweep of the optimum is a balance or a limit."""
    lower, upper = LOWER.copy(), UPPER.copy()
    lower[I_TIP_LE_X] = RELAXED_TIP_BOUND * REFERENCE[I_TIP_LE_X]
    lower[I_TIP_TE_X] = RELAXED_TIP_BOUND * REFERENCE[I_TIP_TE_X]
    result = optimize.optimise_idf(Design.reference(), lower, upper)
    described = describe(result.design, lower, upper)
    return {"success": result.success, **{key: described[key] for key in _VARIANT_KEYS}}


def aerodynamic_twist() -> dict[str, Any]:
    """The twist that an optimisation of the aerodynamics alone would choose: the highest
    lift-to-drag ratio of the reference aircraft at its reference masses. The design is
    then made consistent, to see what that twist is worth in fuel."""
    reference = Design.reference()

    def negative_ratio(twist: FloatArray) -> float:
        x = reference.x.copy()
        x[I_TWIST.start + 1 : I_TWIST.stop] = twist
        return -problem.lift_to_drag(Design(x), reference.mtow, reference.fuel)[0]

    outcome = minimize(
        negative_ratio,
        np.zeros(2),
        method="SLSQP",
        bounds=list(zip(LOWER[I_TWIST][1:], UPPER[I_TWIST][1:], strict=True)),
        options={"ftol": 1e-12, "maxiter": 200},
    )
    x = reference.x.copy()
    x[I_TWIST.start + 1 : I_TWIST.stop] = outcome.x
    consistent, _ = problem.converge(Design(x))
    return {
        "success": bool(outcome.success),
        "twist_deg": consistent.twist,
        "lift_to_drag_at_reference_masses": -float(outcome.fun),
        "lift_to_drag": consistent.lift_to_drag,
        "wing_mass": problem.analyse(consistent).wing_mass,
        "fuel": consistent.fuel,
    }


def with_reference_airfoils(design: Design) -> dict[str, float]:
    """Wing mass of the same planform and twist carrying the reference airfoils, sized for
    the same take-off mass [kg]."""
    x = design.x.copy()
    x[I_CST] = REFERENCE[I_CST]
    return {"wing_mass": problem.wing_box(Design(x), design.mtow).wing_mass}


def with_mass_offset(design: Design, offset: float) -> dict[str, float]:
    """Fuel and wing mass of a design if its fixed mass were ``offset`` higher, the design
    itself unchanged and not optimised again [kg].

    Lowering the wing mass of the reference by ``offset`` and calibrating again would do
    exactly this to every other design.
    """
    cal = problem.calibration()
    mtow, fuel = design.mtow, design.fuel
    for _ in range(200):
        ratio, _, _ = problem.lift_to_drag(design, mtow, fuel)
        wing_mass = problem.wing_box(design, mtow).wing_mass
        new_fuel = problem.breguet_fuel(ratio, mtow)
        new_mtow = wing_mass + cal.rest_mass + offset + new_fuel
        change = abs(new_fuel / fuel - 1.0) + abs(new_mtow / mtow - 1.0)
        mtow, fuel = new_mtow, new_fuel
        if change < 1e-11:
            return {"fuel": fuel, "wing_mass": wing_mass, "mtow": mtow}
    raise RuntimeError("the coupled analysis did not converge")


def what_ifs(runs: dict[str, dict[str, Any]], variants: list[dict[str, Any]]) -> dict[str, Any]:
    """Analyses of stored designs behind statements of the README; no optimisation."""

    def stored(result: dict[str, Any]) -> Design:
        return Design(np.asarray(result["x"], dtype=np.float64))

    offset = reference_mass_offset()
    cautious = min(variants, key=lambda variant: variant["factor"])
    aero.SETTINGS.wave_drag_factor = cautious["factor"]
    problem.calibration.cache_clear()
    try:
        both = with_mass_offset(stored(cautious), offset)
    finally:
        aero.SETTINGS.wave_drag_factor = aero.Settings().wave_drag_factor
        problem.calibration.cache_clear()
    return {
        "reference_mass": {
            "offset": offset,
            "designs": {free: with_mass_offset(stored(runs[free]), offset) for free, _ in FREEDOMS},
            "with_lowest_wave_drag_constant": {"factor": cautious["factor"], **both},
        },
        "aerodynamic_twist": aerodynamic_twist(),
        "optimum_with_reference_airfoils": with_reference_airfoils(stored(runs["full"])),
    }


def _call(task: tuple[Callable[..., dict[str, Any]], tuple[Any, ...]]) -> dict[str, Any]:
    function, arguments = task
    return function(*arguments)


def optimisations(workers: int = 14) -> dict[str, dict[str, Any]]:
    """Run every optimisation, in parallel, and return the contents of four result files."""
    tasks: list[tuple[Callable[..., dict[str, Any]], tuple[Any, ...]]] = [
        *((_freedom, (free,)) for free, _ in FREEDOMS),
        *((_scattered_start, (index,)) for index in range(N_STARTS)),
        (_mdf, ()),
        *((_wave_drag_variant, (factor,)) for factor in WAVE_DRAG_FACTORS),
        (_relaxed_sweep, ()),
    ]
    # One fresh process per task: the wave-drag variants change a module setting.
    with ProcessPoolExecutor(max_workers=workers, max_tasks_per_child=1) as pool:
        outcomes = list(pool.map(_call, tasks))
    runs = {
        free: {"free": free, "label": label, **outcome}
        for (free, label), outcome in zip(FREEDOMS, outcomes[: len(FREEDOMS)], strict=True)
    }
    starts = outcomes[len(FREEDOMS) : len(FREEDOMS) + N_STARTS]
    mdf = outcomes[len(FREEDOMS) + N_STARTS]
    variants = outcomes[len(FREEDOMS) + N_STARTS + 1 : -1]
    relaxed = outcomes[-1]
    full = runs["full"]
    cal = problem.calibration()
    baseline = {
        "factor": aero.SETTINGS.wave_drag_factor,
        "reference_cd_wave": problem.analyse(Design.reference()).wing.cd_wave,
        "reference_wing_drag": cal.reference_wing_drag,
        "success": full["success"],
        **{key: full[key] for key in _VARIANT_KEYS},
    }
    return {
        "freedoms": {"gate_span": GATE_SPAN, "runs": runs},
        "starts": {
            "spread": START_SPREAD,
            "runs": [
                {**full, "label": "reference"},
                *({**run, "label": f"scattered {i + 1}"} for i, run in enumerate(starts)),
            ],
        },
        "architectures": {"idf": full, "mdf": mdf},
        "sensitivity": {
            "wave_drag": sorted([baseline, *variants], key=lambda variant: variant["factor"]),
            "relaxed_sweep": {"tip_bound": RELAXED_TIP_BOUND, **relaxed},
            **what_ifs(runs, variants),
        },
    }
