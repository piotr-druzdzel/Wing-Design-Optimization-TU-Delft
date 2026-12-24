"""Tables of the README, written from the files in ``results/``.

Each table sits between two marker comments in the README. ``update_readme`` rewrites
them; ``check_readme`` fails when they are out of date, which the continuous integration
uses to keep the README and the results in step.
"""

from __future__ import annotations

from typing import Any, Final

from wingmdo import experiments
from wingmdo.design import N_CST, SECTION_NAMES

README: Final = experiments.ROOT / "README.md"
MINUS: Final = "\u2212"
N_THICKNESS_STATIONS: Final = 18


def _signed(value: float, fmt: str) -> str:
    return f"{'+' if value >= 0 else MINUS}{format(abs(value), fmt)}"


def _change(value: float, reference: float) -> str:
    return _signed(100.0 * (value / reference - 1.0), ".1f") + " %"


def _table(header: list[str], rows: list[list[str]], align: str) -> str:
    marks = {"l": ":---", "r": "---:"}
    lines = ["| " + " | ".join(header) + " |", "| " + " | ".join(marks[a] for a in align) + " |"]
    lines += ["| " + " | ".join(row) + " |" for row in rows]
    return "\n".join(lines)


def _three() -> list[dict[str, Any]]:
    return [experiments.read("reference"), experiments.freedom("gate"), experiments.freedom("full")]


def designs_table() -> str:
    columns = _three()
    reference = columns[0]

    def numbers(key: str, fmt: str, scale: float = 1.0) -> list[str]:
        return [format(c[key] * scale, fmt) for c in columns]

    def with_change(key: str, fmt: str) -> list[str]:
        out = [format(reference[key], fmt)]
        out += [f"{format(c[key], fmt)} ({_change(c[key], reference[key])})" for c in columns[1:]]
        return out

    rows = [
        ["**Fuel for the mission [kg]**", *(f"**{v}**" for v in with_change("fuel", ",.0f"))],
        ["Lift-to-drag ratio in cruise", *with_change("lift_to_drag", ".2f")],
        ["Take-off mass [kg]", *with_change("mtow", ",.0f")],
        ["Wing mass [kg]", *with_change("wing_mass", ",.0f")],
        ["Span [m]", *numbers("span", ".1f")],
        ["Wing area [m²]", *numbers("area", ".1f")],
        ["Aspect ratio", *numbers("aspect_ratio", ".1f")],
        [
            "Sweep of the outer wing, quarter chord [°]",
            *numbers("sweep_quarter_chord_outboard_deg", ".1f"),
        ],
        [
            "Chords at root / kink / tip [m]",
            *(
                f"{c['root_chord']:.2f} / {c['kink_chord']:.2f} / {c['tip_chord']:.2f}"
                for c in columns
            ),
        ],
        [
            "Airfoil thickness at root / kink / tip [% chord]",
            *(" / ".join(f"{100 * t:.1f}" for t in c["max_thickness"]) for c in columns),
        ],
        [
            "Twist at kink / tip [°]",
            *(
                f"{_signed(c['twist_deg'][1], '.1f')} / {_signed(c['twist_deg'][2], '.1f')}"
                for c in columns
            ),
        ],
        ["Lift coefficient in cruise", *numbers("cl", ".3f")],
        [
            "Drag counts: induced / viscous / wave",
            *(
                f"{c['cd_induced'] * 1e4:.0f} / {c['cd_viscous'] * 1e4:.0f} / {c['cd_wave'] * 1e4:.0f}"
                for c in columns
            ),
        ],
        ["Span efficiency", *numbers("span_efficiency", ".3f")],
    ]
    return _table(
        ["", "Reference", "Optimised, span ≤ 36 m", "Optimised, span ≤ +20 %"], rows, "lrrr"
    )


_PLANFORM_NAMES: Final = {
    "root_chord": "root chord",
    "tip_le_x": "tip leading-edge position",
    "tip_te_x": "tip trailing-edge position",
    "semi_span": "span",
    "twist_kink": "kink twist",
    "twist_tip": "tip twist",
}


def active_set(result: dict[str, Any]) -> tuple[str, str]:
    """What holds a design in place: variables at their bounds, and constraints that are met exactly."""
    bounds = []
    coefficients = 0
    for side in ("lower", "upper"):
        for name in result[f"at_{side}_bound"]:
            if name in _PLANFORM_NAMES:
                bounds.append(f"{_PLANFORM_NAMES[name]} ({side})")
            else:
                coefficients += 1
    if coefficients:
        bounds.append(f"{coefficients} of {6 * N_CST} airfoil coefficients")
    constraints = []
    for section in SECTION_NAMES:
        count = sum(
            name.startswith(f"thickness_{section}_") for name in result["active_constraints"]
        )
        if count:
            constraints.append(
                f"thickness floor of the {section} airfoil at {count} of {N_THICKNESS_STATIONS} stations"
            )
    labels = {
        "tank_volume": "tank volume",
        "wing_loading": "wing loading",
        "tip_chord_min": "minimum tip chord",
        "tip_chord_below_kink": "tip chord not above kink chord",
    }
    constraints += [label for name, label in labels.items() if name in result["active_constraints"]]
    return ", ".join(bounds) or "none", ", ".join(constraints) or "none"


def active_table() -> str:
    rows = []
    for key, label in (("gate", "Optimised, span ≤ 36 m"), ("full", "Optimised, span ≤ +20 %")):
        bounds, constraints = active_set(experiments.freedom(key))
        rows.append([label, bounds, constraints])
    return _table(["Design", "Variables at a bound", "Constraints met exactly"], rows, "lll")


def freedoms_table() -> str:
    reference = experiments.read("reference")
    rows = [
        [
            "nothing (reference)",
            "0",
            f"{reference['fuel']:,.0f}",
            "",
            f"{reference['lift_to_drag']:.2f}",
            f"{reference['wing_mass']:,.0f}",
            f"{reference['area']:.1f}",
            f"{reference['cd_wave'] * 1e4:.0f}",
        ]
    ]
    for run in experiments.read("freedoms")["runs"].values():
        rows.append(
            [
                run["label"],
                str(run["free_geometry_variables"]),
                f"{run['fuel']:,.0f}",
                _change(run["fuel"], reference["fuel"]),
                f"{run['lift_to_drag']:.2f}",
                f"{run['wing_mass']:,.0f}",
                f"{run['area']:.1f}",
                f"{run['cd_wave'] * 1e4:.0f}",
            ]
        )
    header = [
        "Free to change",
        "Geometry variables",
        "Fuel [kg]",
        "vs reference",
        "L/D",
        "Wing mass [kg]",
        "Area [m²]",
        "Wave drag [counts]",
    ]
    return _table(header, rows, "lrrrrrrr")


def starts_table() -> str:
    reference = experiments.read("reference")
    rows = []
    for run in experiments.read("starts")["runs"]:
        start = run.get(
            "start",
            {
                "span": reference["span"],
                "area": reference["area"],
                "sweep_quarter_chord_outboard_deg": reference["sweep_quarter_chord_outboard_deg"],
            },
        )
        rows.append(
            [
                run["label"],
                f"{start['span']:.1f} / {start['area']:.0f} / {start['sweep_quarter_chord_outboard_deg']:.0f}",
                str(run["iterations"]),
                f"{run['fuel']:,.1f}",
                f"{run['span']:.2f}",
                f"{run['area']:.1f}",
                f"{run['sweep_quarter_chord_outboard_deg']:.1f}",
                f"{run['wing_mass']:,.0f}",
            ]
        )
    return _table(
        [
            "Start",
            "Start span [m] / area [m²] / sweep [°]",
            "Iterations",
            "Fuel [kg]",
            "Span [m]",
            "Area [m²]",
            "Sweep [°]",
            "Wing mass [kg]",
        ],
        rows,
        "lrrrrrrr",
    )


def architectures_table() -> str:
    data = experiments.read("architectures")
    rows = []
    for key, name, variables in (
        ("idf", "IDF", "42 geometry + 3 coupling"),
        ("mdf", "MDF", "42 geometry"),
    ):
        run = data[key]
        rows.append(
            [
                name,
                variables,
                str(run["iterations"]),
                f"{run['passes']:,}",
                f"{run['fuel']:,.1f}",
                f"{run['lift_to_drag']:.3f}",
                f"{run['span']:.2f}",
                f"{run['area']:.1f}",
            ]
        )
    return _table(
        [
            "Architecture",
            "Free variables",
            "Iterations",
            "Passes through the disciplines",
            "Fuel [kg]",
            "L/D",
            "Span [m]",
            "Area [m²]",
        ],
        rows,
        "llrrrrrr",
    )


def validation_table() -> str:
    data = experiments.read("validation")

    def row(quantity: str, which: str, part: dict[str, Any], correlation: bool = True) -> list[str]:
        return [
            quantity,
            which,
            str(part["n"]),
            f"{part['correlation']:.2f}".replace("-", MINUS) if correlation else "",
            f"{part['mean_ratio']:.3f}",
            f"{part['lowest_ratio']:.2f} to {part['highest_ratio']:.2f}",
            f"{part['mean_abs_error_pct']:.1f} %",
        ]

    rows = []
    for key, name in (
        ("wing_mass", "Wing mass (EMWET)"),
        ("lift_to_drag", "Lift-to-drag ratio (Q3D)"),
    ):
        part = data[key]
        rows += [
            row(name, "all", part),
            row("", "near the last recorded design", part["near_last"], correlation=False),
            row("", "all others", part["others"]),
        ]
    header = [
        "Quantity (recorded tool)",
        "Distinct designs",
        "n",
        "Correlation",
        "Mean of model / recorded",
        "Range of model / recorded",
        "Mean absolute error",
    ]
    return _table(header, rows, "llrrrrr")


COVERAGE: Final = (
    ("Span [m]", "span"),
    ("Aspect ratio", "aspect_ratio"),
    ("Sweep of the outer wing [°]", "sweep"),
    ("Root airfoil thickness [%]", "thickness_root"),
    ("Kink airfoil thickness [%]", "thickness_kink"),
    ("Tip airfoil thickness [%]", "thickness_tip"),
)


def coverage_value(result: dict[str, Any], key: str) -> float:
    if key.startswith("thickness_"):
        return float(
            100 * result["max_thickness"][SECTION_NAMES.index(key.removeprefix("thickness_"))]
        )
    return float(result[{"sweep": "sweep_quarter_chord_outboard_deg"}.get(key, key)])


def outside_record(result: dict[str, Any], key: str) -> bool:
    """Whether a quantity of a design lies outside the recorded designs with a Q3D result."""
    low, high = experiments.read("validation")["recorded_ranges"]["with_lift_to_drag"][key]
    return not round(low, 1) <= round(coverage_value(result, key), 1) <= round(high, 1)


def coverage_table() -> str:
    ranges = experiments.read("validation")["recorded_ranges"]
    rows = []
    for label, key in COVERAGE:
        cells = [
            f"**{coverage_value(r, key):.1f}**"
            if outside_record(r, key)
            else f"{coverage_value(r, key):.1f}"
            for r in _three()
        ]
        with_mass, with_ratio = ranges["with_wing_mass"][key], ranges["with_lift_to_drag"][key]
        rows.append(
            [
                label,
                f"{with_mass[0]:.1f} to {with_mass[1]:.1f}",
                f"{with_ratio[0]:.1f} to {with_ratio[1]:.1f}",
                *cells,
            ]
        )
    header = [
        "",
        "Recorded designs",
        "Recorded designs with a Q3D result",
        "Reference",
        "Optimised, span ≤ 36 m",
        "Optimised, span ≤ +20 %",
    ]
    return _table(header, rows, "lrrrrr")


def sensitivity_table() -> str:
    reference = experiments.read("reference")
    rows = []
    for variant in experiments.read("sensitivity")["wave_drag"]:
        saving = 100.0 * (1.0 - variant["fuel"] / reference["fuel"])
        label = f"{variant['factor']:.0f}" + (" (used here)" if variant["factor"] == 20.0 else "")
        rows.append(
            [
                label,
                f"{variant['reference_cd_wave'] * 1e4:.0f}",
                f"{variant['reference_wing_drag']:.4f}",
                f"{variant['fuel']:,.0f}",
                f"{MINUS}{saving:.1f} %",
                f"{variant['area']:.1f}",
            ]
        )
    header = [
        "Constant in Lock's law",
        "Wave drag of the reference [counts]",
        "Wing drag coefficient of the reference",
        "Fuel of the optimum [kg]",
        "vs reference",
        "Wing area of the optimum [m²]",
    ]
    return _table(header, rows, "lrrrrr")


def summary_text() -> str:
    """The reference and the optimised designs side by side, as printed by ``wing-mdo summary``."""
    columns = tuple(zip(("reference", "span <= 36 m", "span <= +20 %"), _three(), strict=True))
    rows = (
        ("fuel [kg]", "fuel", "{:,.0f}"),
        ("lift-to-drag ratio", "lift_to_drag", "{:.2f}"),
        ("take-off mass [kg]", "mtow", "{:,.0f}"),
        ("wing mass [kg]", "wing_mass", "{:,.0f}"),
        ("span [m]", "span", "{:.2f}"),
        ("wing area [m2]", "area", "{:.1f}"),
        ("aspect ratio", "aspect_ratio", "{:.2f}"),
        ("sweep, quarter chord [deg]", "sweep_quarter_chord_outboard_deg", "{:.1f}"),
    )
    lines = [f"{'':28}" + "".join(f"{name:>16}" for name, _ in columns)]
    lines += [
        f"{label:28}" + "".join(f"{fmt.format(result[key]):>16}" for _, result in columns)
        for label, key, fmt in rows
    ]
    return "\n".join(lines)


def _summary_block() -> str:
    return "```text\n$ uv run wing-mdo summary\n" + summary_text() + "\n```"


TABLES: Final = {
    "designs": designs_table,
    "active": active_table,
    "freedoms": freedoms_table,
    "starts": starts_table,
    "architectures": architectures_table,
    "validation": validation_table,
    "coverage": coverage_table,
    "sensitivity": sensitivity_table,
    "summary": _summary_block,
}


def render(text: str) -> str:
    for name, build in TABLES.items():
        start, end = f"<!-- results:{name}:start -->\n", f"<!-- results:{name}:end -->"
        if start not in text or end not in text:
            raise ValueError(f"the README has no markers for the table '{name}'")
        head, rest = text.split(start, 1)
        _, tail = rest.split(end, 1)
        text = head + start + build() + "\n" + end + tail
    return text


def update_readme() -> None:
    README.write_text(render(README.read_text()))


def check_readme() -> None:
    if render(README.read_text()) != README.read_text():
        raise SystemExit("README tables are out of date: run `make report`")
    print("README tables match the results")
