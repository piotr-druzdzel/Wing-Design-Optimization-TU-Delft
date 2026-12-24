"""Figures for the README, drawn from the files in ``results/``."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Final

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import neuralfoil
import numpy as np
from matplotlib.axes import Axes
from matplotlib.colors import LightSource, to_rgb
from matplotlib.figure import Figure

from wingmdo import aero, airfoil, experiments, problem, structure
from wingmdo.design import SECTION_NAMES, Design, FloatArray

FIGURES: Final = experiments.ROOT / "figures"
_OUTPUT: Final = [FIGURES]  # where the figures go; ``draw_all`` can redirect it
BLUE, ORANGE, AQUA, VIOLET = "#257de0", "#f47230", "#00b894", "#6a4ce2"
GREY, INK, MUTED, GRID, AXIS = "#9c9c9c", "#191919", "#666666", "#e7e7e7", "#c2c2c2"
WIDTH: Final = 8.4
MINUS: Final = "\u2212"

# One colour per design, the same in every figure.
REFERENCE_COLOUR, GATE_COLOUR, FULL_COLOUR = GREY, AQUA, BLUE


def _style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.5,
            "axes.edgecolor": AXIS,
            "axes.labelcolor": MUTED,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "axes.axisbelow": True,
            "grid.color": GRID,
            "grid.linewidth": 0.8,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "xtick.major.size": 0,
            "ytick.major.size": 0,
            "legend.frameon": False,
            "figure.dpi": 160,
            "savefig.dpi": 160,
            "figure.facecolor": "white",
        }
    )


def _titles(fig: Figure, title: str, subtitle: str, top: float = 0.985) -> None:
    fig.text(0.012, top, title, fontsize=13, fontweight="bold", color=INK, va="top", ha="left")
    fig.text(
        0.012,
        top - 0.3 / fig.get_figheight(),
        subtitle,
        fontsize=9.5,
        color=MUTED,
        va="top",
        ha="left",
    )


def _save(fig: Figure, name: str) -> Path:
    _OUTPUT[0].mkdir(parents=True, exist_ok=True)
    path = _OUTPUT[0] / f"{name}.png"
    fig.savefig(path)
    plt.close(fig)
    return path


def _design(payload: dict[str, Any]) -> Design:
    return Design(np.array(payload["x"], dtype=np.float64))


def _three_designs() -> tuple[tuple[str, str, Design], ...]:
    return (
        ("reference", REFERENCE_COLOUR, _design(experiments.read("reference"))),
        ("optimised, span ≤ 36 m", GATE_COLOUR, _design(experiments.freedom("gate"))),
        ("optimised, span ≤ +20 %", FULL_COLOUR, _design(experiments.freedom("full"))),
    )


def _saving(result: dict[str, Any]) -> float:
    return float(100.0 * (1.0 - result["fuel"] / experiments.read("reference")["fuel"]))


def _outline(design: Design) -> tuple[FloatArray, FloatArray]:
    """Planform outline of both half-wings: spanwise position and streamwise position."""
    wing = design.planform
    y = np.concatenate([wing.y, wing.y[::-1]])
    x = np.concatenate([wing.x_le, (wing.x_le + wing.chord)[::-1]])
    return np.concatenate([-y[::-1], y]), np.concatenate([x[::-1], x])


# --- planform ---------------------------------------------------------------------------


def planform() -> Path:
    designs = _three_designs()
    fig, ax = plt.subplots(figsize=(WIDTH, 4.6))
    fig.subplots_adjust(left=0.07, right=0.985, top=0.8, bottom=0.12)
    for (label, colour, design), fill, style in zip(
        designs, (False, False, True), ("-", "--", "-"), strict=True
    ):
        y, x = _outline(design)
        if fill:
            ax.fill(y, x, color=colour, alpha=0.2, lw=0, zorder=1)
        ax.plot(
            np.append(y, y[0]),
            np.append(x, x[0]),
            color=colour,
            lw=1.8,
            ls=style,
            zorder=3 if fill else 4,
            label=label,
        )
    full = designs[2][2].planform
    for side in (-1.0, 1.0):
        for spar in (structure.FRONT_SPAR, structure.REAR_SPAR):
            ax.plot(
                side * full.y,
                full.x_le + spar * full.chord,
                color=FULL_COLOUR,
                lw=0.8,
                alpha=0.7,
                zorder=2,
            )
    gate = 0.5 * experiments.GATE_SPAN
    for side in (-1.0, 1.0):
        ax.axvline(side * gate, color=MUTED, lw=0.9, ls=":", zorder=0)
    ax.text(
        gate - 0.25, 12.3, "36 m gate limit", color=MUTED, fontsize=8.5, ha="right", va="bottom"
    )
    ax.annotate(
        "wing box between the spars\n(optimised wing)",
        xy=(-7.0, float(np.interp(7.0, full.y, full.x_le + 0.38 * full.chord))),
        xytext=(-11.0, 11.2),
        fontsize=8.5,
        color=MUTED,
        ha="center",
        arrowprops={"arrowstyle": "-", "color": AXIS, "lw": 0.8},
    )
    ax.set_aspect("equal")
    ax.set_xlim(-21.5, 21.5)
    ax.set_ylim(12.6, -1.2)
    ax.set_xlabel("spanwise position [m]")
    ax.set_ylabel("streamwise position [m]")
    ax.legend(loc="lower center", ncol=3, bbox_to_anchor=(0.5, 1.0), fontsize=9, handlelength=2.6)
    reference, result = experiments.read("reference"), experiments.freedom("full")
    _titles(
        fig,
        f"Longer and less swept: {result['span']:.1f} m and {result['sweep_quarter_chord_outboard_deg']:.0f}° "
        f"instead of {reference['span']:.1f} m and {reference['sweep_quarter_chord_outboard_deg']:.0f}°",
        "Wing planforms seen from above, flight direction upwards. Sweep is measured at the quarter-chord line of the outer wing.",
    )
    return _save(fig, "planform")


# --- airfoils ---------------------------------------------------------------------------


def airfoils() -> Path:
    designs = _three_designs()
    x = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, 161)))
    fig, axes = plt.subplots(3, 1, figsize=(WIDTH, 5.9), sharex=True)
    fig.subplots_adjust(left=0.08, right=0.985, top=0.82, bottom=0.08, hspace=0.3)
    for row, (ax, name) in enumerate(zip(axes, SECTION_NAMES, strict=True)):
        for (label, colour, design), style, width in zip(
            designs, ("-", "--", "-"), (1.4, 1.5, 1.8), strict=True
        ):
            upper = airfoil.surface(design.upper[row], x)
            lower = airfoil.surface(design.lower[row], x)
            ax.plot(
                np.concatenate([x[::-1], x]),
                np.concatenate([upper[::-1], lower]),
                color=colour,
                lw=width,
                ls=style,
                label=label,
            )
        thick = [
            100 * float(airfoil.max_thickness(d.upper[row], d.lower[row])) for _, _, d in designs
        ]
        ax.set_title(
            f"{name.capitalize()}: thickness {thick[0]:.1f} % → {thick[1]:.1f} % → {thick[2]:.1f} % of chord",
            fontsize=10,
            color=INK,
            loc="left",
        )
        ax.set_aspect("equal")
        ax.set_ylim(-0.11, 0.115)
        ax.set_yticks([-0.1, -0.05, 0.0, 0.05, 0.1])
        ax.set_ylabel("y / chord")
    axes[2].set_xlabel("x / chord")
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="upper center",
        ncol=3,
        bbox_to_anchor=(0.5, 0.9),
        fontsize=9,
        handlelength=2.6,
    )
    _titles(
        fig,
        "Airfoils: thicker where the bending moment is large, thinner at the tip",
        "The three defining airfoils at true proportions; thickness is given for reference → span ≤ 36 m → span ≤ +20 %.",
    )
    return _save(fig, "airfoils")


# --- three-dimensional view -------------------------------------------------------------


def _surface_grid(
    design: Design, n_span: int = 70, n_chord: int = 60
) -> tuple[FloatArray, FloatArray, FloatArray]:
    """Points on the surface of one half-wing: around each airfoil, from root to tip."""
    eta = np.linspace(0.0, 1.0, n_span)
    xi = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, n_chord)))
    wing = design.planform
    chord = wing.chord_at(eta)[:, None]
    x_le = wing.x_le_at(eta)[:, None]
    upper, lower = design.section_coefficients(eta)
    twist = np.radians(design.twist_at(eta))[:, None]
    around = (
        np.concatenate([airfoil.surface(upper, xi), airfoil.surface(lower, xi)[:, ::-1]], axis=1)
        * chord
    )
    along = np.concatenate([xi, xi[::-1]])[None, :] * chord
    # Rotate each section about its leading edge by the twist (nose up positive).
    x = x_le + along * np.cos(twist) + around * np.sin(twist)
    z = -along * np.sin(twist) + around * np.cos(twist)
    y = np.broadcast_to((eta * wing.semi_span)[:, None], x.shape)
    return x, y, z


def wing_3d() -> Path:
    reference_result = experiments.read("reference")
    full_result = experiments.freedom("full")
    fig = plt.figure(figsize=(WIDTH, 3.9))
    light = LightSource(azdeg=315, altdeg=40)
    theta = np.linspace(0.0, 2.0 * np.pi, 48)
    station = np.linspace(-14.0, 23.0, 80)
    radius = 1.975 * np.minimum(
        1.0, np.minimum(((station + 14.0) / 6.5) ** 0.55, ((23.0 - station) / 11.0) ** 0.75)
    )
    for column, (result, colour, label) in enumerate(
        ((reference_result, "#b4b8bf", "reference"), (full_result, "#4f97e6", "optimised"))
    ):
        ax: Any = fig.add_axes(
            (-0.03 + 0.5 * column, -0.06, 0.56, 1.06), projection="3d", computed_zorder=False
        )
        x, y, z = _surface_grid(_design(result))
        rgb = np.ones((*z.shape, 3)) * np.array(to_rgb(colour))
        for order, side in (
            (1, 1.0),
            (3, -1.0),
        ):  # far half-wing, then the fuselage, then the near one
            shaded = light.shade_rgb(rgb, z * 5.0 + 0.15 * side * y, blend_mode="soft")
            ax.plot_surface(
                x,
                side * y,
                z - 0.9,
                facecolors=shaded,
                rstride=1,
                cstride=1,
                linewidth=0,
                antialiased=False,
                shade=False,
                zorder=order,
            )
        ax.plot_surface(
            np.broadcast_to(station[:, None], (80, 48)),
            radius[:, None] * np.cos(theta)[None, :],
            radius[:, None] * np.sin(theta)[None, :] + 0.6,
            color="#e9ebee",
            linewidth=0,
            antialiased=False,
            zorder=2,
            lightsource=light,
        )
        ax.set_box_aspect((37.0, 42.0, 9.0), zoom=1.36)
        ax.set_xlim(-14, 23)
        ax.set_ylim(-21, 21)
        ax.set_zlim(-4, 5)
        ax.view_init(elev=36, azim=-56)
        ax.set_axis_off()
        fig.text(
            0.25 + 0.5 * column,
            0.045,
            f"{label}: span {result['span']:.1f} m, sweep {result['sweep_quarter_chord_outboard_deg']:.0f}°, fuel {result['fuel'] / 1000:.1f} t",
            ha="center",
            fontsize=9.2,
            color=INK,
        )
    _titles(
        fig,
        f"The optimised wing: longer, less swept, {_saving(full_result):.0f} % less fuel in this model",
        "The reference wing and the optimised wing, drawn from their design vectors. The fuselage is only there for scale.",
    )
    return _save(fig, "wing_3d")


# --- spanwise aerodynamics --------------------------------------------------------------


def spanwise() -> Path:
    designs = _three_designs()
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 4.3))
    fig.subplots_adjust(left=0.075, right=0.985, top=0.74, bottom=0.13, wspace=0.3)
    q = aero.CRUISE.dynamic_pressure
    for (label, colour, design), style in zip(designs, ("-", "--", "-"), strict=True):
        analysis = problem.analyse(design)
        lattice = analysis.wing.lift.lattice
        lift = q * lattice.chord * analysis.wing.lift.section_lift_coefficient / 1000.0
        axes[0].plot(lattice.y, lift, color=colour, lw=1.9, ls=style, label=label)
        semi = design.planform.semi_span
        total = float(np.sum(lift * lattice.width))
        y = np.linspace(0.0, semi, 100)
        axes[0].plot(
            y,
            4.0 * total / (np.pi * semi) * np.sqrt(1.0 - (y / semi) ** 2),
            color=colour,
            lw=0.8,
            ls=":",
            alpha=0.9,
        )
        mach_normal = aero.CRUISE.mach * np.cos(analysis.wing.sweep)
        inner = lattice.eta < 0.97  # the last strips at the tip carry almost no lift
        axes[1].plot(
            lattice.eta[inner],
            (mach_normal - analysis.wing.sections.mach_critical)[inner],
            color=colour,
            lw=1.9,
            ls=style,
        )
    axes[0].set_xlabel("spanwise position [m]")
    axes[0].set_ylabel("lift per metre of span [kN/m]")
    axes[0].set_title(
        "Lift along the span (dotted: elliptical)", fontsize=10, color=INK, loc="left"
    )
    axes[0].set_ylim(0, None)
    axes[0].set_xlim(0, None)
    divergence = aero.drag_divergence_margin()
    axes[1].axhline(0.0, color=INK, lw=0.8)
    axes[1].axhline(divergence, color=MUTED, lw=0.8, ls=":")
    axes[1].text(0.02, divergence + 0.004, "drag divergence", fontsize=8.5, color=MUTED)
    axes[1].text(0.02, 0.004, "first sonic flow", fontsize=8.5, color=MUTED)
    axes[1].set_xlabel("span fraction")
    axes[1].set_ylabel(f"normal Mach number {MINUS} critical Mach number")
    axes[1].set_title(
        "Mach number past the critical one",
        fontsize=10,
        color=INK,
        loc="left",
    )
    axes[1].set_xlim(0, 1)
    axes[1].set_ylim(-0.01, None)
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="upper center",
        ncol=3,
        bbox_to_anchor=(0.5, 0.86),
        fontsize=9,
        handlelength=2.6,
    )
    _titles(
        fig,
        "The outer wing is unloaded and its sections drop below drag divergence",
        "Cruise at Mach 0.76. Left: lift along the span. Right: Mach number normal to the sweep line against the critical one.",
    )
    return _save(fig, "spanwise")


# --- surface pressure -------------------------------------------------------------------


def _critical_suction(mach_normal: float) -> float:
    """Incompressible suction (-Cp) at which the critical Mach number equals ``mach_normal``."""
    low, high = 0.0, 6.0
    for _ in range(60):
        middle = 0.5 * (low + high)
        if aero.critical_mach(np.array([-middle]))[0] > mach_normal:
            low = middle
        else:
            high = middle
    return 0.5 * (low + high)


def pressure() -> Path:
    reference = _design(experiments.read("reference"))
    full = _design(experiments.freedom("full"))
    stations = np.asarray(neuralfoil.bl_x_points, dtype=np.float64)
    fig = plt.figure(figsize=(WIDTH, 4.0))
    ax_map = fig.add_axes((0.065, 0.25, 0.56, 0.6))
    ax_cut = fig.add_axes((0.71, 0.14, 0.275, 0.62))
    cut_eta = 0.72
    mesh = None
    for side, design, colour, label in (
        (-1.0, reference, REFERENCE_COLOUR, "reference"),
        (1.0, full, FULL_COLOUR, "optimised, span ≤ +20 %"),
    ):
        analysis = problem.analyse(design)
        lattice = analysis.wing.lift.lattice
        suction = analysis.wing.sections.edge_speed_upper**2 - 1.0
        x = (lattice.x_quarter - 0.25 * lattice.chord)[:, None] + stations[None, :] * lattice.chord[
            :, None
        ]
        y = np.broadcast_to(side * lattice.y[:, None], x.shape)
        # Repeat the innermost strip on the centreline so that the two halves meet.
        root = design.planform.x_le[0] + stations * design.planform.chord[0]
        mesh = ax_map.pcolormesh(
            np.vstack([np.zeros(len(stations)), y]),
            np.vstack([root, x]),
            np.vstack([suction[:1], suction]),
            cmap="Blues",
            vmin=0.0,
            vmax=1.6,
            shading="gouraud",
            rasterized=True,
        )
        outline_y, outline_x = _outline(design)
        half = outline_y * side >= 0
        ax_map.plot(outline_y[half], outline_x[half], color=INK, lw=0.9)
        ax_map.text(side * 10.0, -1.6, label, ha="center", fontsize=9.5, color=INK)
        strip = int(np.argmin(np.abs(lattice.eta - cut_eta)))
        ax_map.plot(
            [side * lattice.y[strip]] * 2, [x[strip, 0], x[strip, -1]], color=ORANGE, lw=1.5
        )
        ax_cut.plot(stations, suction[strip], color=colour, lw=2.0, label=label)
        sonic = _critical_suction(float(aero.CRUISE.mach * np.cos(analysis.wing.sweep[strip])))
        ax_cut.plot([0.0, 1.0], [sonic, sonic], color=colour, lw=1.1, ls=":")
    ax_map.set_aspect("equal")
    ax_map.set_xlim(-21, 21)
    ax_map.set_ylim(11.2, -2.6)
    ax_map.set_xlabel("spanwise position [m]")
    ax_map.set_ylabel("streamwise position [m]")
    ax_map.grid(False)
    ax_map.text(
        20.5,
        10.9,
        "orange: the cut shown on the right",
        fontsize=8.5,
        color=MUTED,
        ha="right",
        va="bottom",
    )
    assert mesh is not None
    bar = fig.colorbar(mesh, cax=fig.add_axes((0.195, 0.095, 0.3, 0.022)), orientation="horizontal")
    bar.set_label(f"suction on the upper surface, {MINUS}Cp", fontsize=8.5, color=MUTED)
    bar.outline.set_visible(False)
    ax_cut.set_xlabel("x / chord")
    ax_cut.set_ylabel(f"suction on the upper surface, {MINUS}Cp")
    ax_cut.set_xlim(0, 1)
    ax_cut.set_ylim(-0.15, None)
    ax_cut.set_title(
        f"At {100 * cut_eta:.0f} % of span (dotted: sonic)", fontsize=10, color=INK, loc="left"
    )
    ax_cut.legend(loc="upper right", fontsize=8.5)
    _titles(
        fig,
        "The suction peak of the outer wing is flattened into a rooftop",
        "Upper-surface pressure of the sections normal to the quarter-chord line (incompressible equivalent).",
    )
    return _save(fig, "pressure")


# --- what changed: drag and mass --------------------------------------------------------


def _bars(ax: Axes, values: list[float], colours: list[str], title: str, labels: list[str]) -> None:
    positions = np.arange(len(values), dtype=np.float64)
    ax.bar(positions, values, color=colours, width=0.68, zorder=3)
    top = max(values)
    for position, value in zip(positions, values, strict=True):
        ax.text(
            float(position),
            value + 0.025 * top,
            f"{value:.1f}",
            ha="center",
            va="bottom",
            fontsize=9,
            color=INK,
        )
    ax.set_title(title, fontsize=10, color=INK, loc="left")
    ax.set_ylim(0, 1.2 * top)
    ax.set_xticks(positions)
    ax.set_xticklabels(labels, fontsize=8.5)
    ax.set_yticks([])
    ax.grid(False)
    ax.spines["left"].set_visible(False)


def breakdown() -> Path:
    results = [
        experiments.read("reference"),
        experiments.freedom("gate"),
        experiments.freedom("full"),
    ]
    colours = [REFERENCE_COLOUR, GATE_COLOUR, FULL_COLOUR]
    names = ["reference", "≤ 36 m", "≤ +20 %"]
    q = aero.CRUISE.dynamic_pressure

    def drag(result: dict[str, Any], key: str) -> float:
        return float(result[key] * q * result["area"] / 1000.0)

    fig, axes = plt.subplots(2, 4, figsize=(WIDTH, 5.4))
    fig.subplots_adjust(left=0.02, right=0.985, top=0.8, bottom=0.07, wspace=0.16, hspace=0.42)
    drag_panels = (
        ("cd_induced", "induced drag [kN]"),
        ("cd_viscous", "wing viscous drag [kN]"),
        ("cd_wave", "wave drag [kN]"),
        ("cd_rest", "rest of aircraft [kN]"),
    )
    for ax, (key, title) in zip(axes[0], drag_panels, strict=True):
        _bars(ax, [drag(r, key) for r in results], colours, title, names)
    other_panels = (
        ("lift_to_drag", "lift-to-drag ratio", 1.0),
        ("wing_mass", "wing mass [t]", 1e-3),
        ("mtow", "take-off mass [t]", 1e-3),
        ("fuel", "fuel mass [t]", 1e-3),
    )
    for ax, (key, title, scale) in zip(axes[1], other_panels, strict=True):
        _bars(ax, [r[key] * scale for r in results], colours, title, names)
    induced = 100.0 * (1.0 - drag(results[2], "cd_induced") / drag(results[0], "cd_induced"))
    wave = 100.0 * (1.0 - drag(results[2], "cd_wave") / drag(results[0], "cd_wave"))
    _titles(
        fig,
        f"Induced drag falls by {induced:.0f} %, wave drag by {wave:.0f} %",
        "Drag forces in mid-cruise (top) and masses (bottom) of the reference and of the two optimised wings.",
    )
    return _save(fig, "breakdown")


# --- what each design freedom is worth --------------------------------------------------


def freedoms() -> Path:
    runs = experiments.read("freedoms")["runs"]
    keys = ("twist", "airfoils", "planform", "gate", "full")
    saving = [_saving(runs[key]) for key in keys]
    labels = [
        "twist",
        "twist +\nairfoil shapes",
        "twist +\nplanform",
        "everything,\nspan ≤ 36 m",
        "everything,\nspan ≤ +20 %",
    ]
    fig, ax = plt.subplots(figsize=(WIDTH, 4.2))
    fig.subplots_adjust(left=0.075, right=0.985, top=0.8, bottom=0.16)
    positions = np.arange(len(keys), dtype=np.float64)
    ax.bar(
        positions,
        saving,
        color=[VIOLET, VIOLET, VIOLET, GATE_COLOUR, FULL_COLOUR],
        width=0.62,
        zorder=3,
    )
    for position, value, key in zip(positions, saving, keys, strict=True):
        detail = f"{runs[key]['fuel'] / 1000:.2f} t, L/D {runs[key]['lift_to_drag']:.2f}"
        if value > 4.0:
            ax.text(
                float(position),
                value + 0.25,
                f"{MINUS}{value:.1f} %",
                ha="center",
                va="bottom",
                fontsize=10.5,
                color=INK,
                fontweight="bold",
            )
            ax.text(
                float(position),
                value / 2,
                detail.replace(", ", "\n"),
                ha="center",
                va="center",
                fontsize=8.8,
                color="white",
            )
        else:
            ax.text(
                float(position),
                value + 1.5,
                f"{MINUS}{value:.1f} %",
                ha="center",
                va="bottom",
                fontsize=10.5,
                color=INK,
                fontweight="bold",
            )
            ax.text(
                float(position),
                value + 0.3,
                detail,
                ha="center",
                va="bottom",
                fontsize=8.5,
                color=MUTED,
            )
    ax.set_xticks(positions)
    ax.set_xticklabels(labels)
    ax.set_ylabel("fuel saved against the reference [%]")
    ax.set_ylim(0, max(saving) * 1.16)
    ax.grid(axis="x", visible=False)
    _titles(
        fig,
        f"Airfoils alone save {saving[1]:.1f} %, the planform alone {saving[2]:.1f} %, both together {saving[4]:.1f} %",
        "Five optimisations of the same wing that differ in what the optimiser may change; fuel for the 5,000 km mission.",
    )
    return _save(fig, "freedoms")


# --- convergence of the two architectures -----------------------------------------------


def convergence() -> Path:
    data = experiments.read("architectures")
    reference = experiments.read("reference")
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 4.0))
    fig.subplots_adjust(left=0.075, right=0.985, top=0.78, bottom=0.14, wspace=0.3)
    for key, colour, marker, label in (("idf", BLUE, "o", "IDF"), ("mdf", ORANGE, "s", "MDF")):
        history = data[key]["history"]
        passes = np.array([max(step["passes"], 1) for step in history])
        fuel = np.array([step["fuel"] for step in history]) / 1000.0
        axes[0].plot(
            passes,
            fuel,
            color=colour,
            lw=1.6,
            marker=marker,
            ms=3.2,
            markevery=max(1, len(history) // 25),
            label=f"{label}: {data[key]['passes']:,} passes",
        )
    axes[0].axhline(reference["fuel"] / 1000.0, color=GREY, lw=0.9, ls=":")
    axes[0].set_xscale("log")
    axes[0].set_xlabel("passes through the three disciplines (log scale)")
    axes[0].set_ylabel("fuel mass [t]")
    axes[0].set_title(
        "Fuel mass during the optimisation (dotted: reference)", fontsize=10, color=INK, loc="left"
    )
    axes[0].legend(loc="upper right", bbox_to_anchor=(1.0, 0.97), fontsize=8.8)
    history = data["idf"]["history"][1:]
    iterations = np.array([step["iteration"] for step in history])
    gap = np.array([max(step["inconsistency"], 1e-13) for step in history])
    axes[1].plot(iterations, gap, color=BLUE, lw=1.6)
    axes[1].set_yscale("log")
    axes[1].set_xlabel("IDF iteration")
    axes[1].set_ylabel("largest relative gap between coupling\nvalues assumed and computed")
    axes[1].set_title("IDF closes the coupling as it converges", fontsize=10, color=INK, loc="left")
    ratio = data["mdf"]["passes"] / data["idf"]["passes"]
    _titles(
        fig,
        f"Same fuel mass from both architectures; MDF takes {ratio:.1f} times the passes",
        "IDF lets the optimiser close the coupling; MDF iterates the disciplines to consistency at every design it tries.",
    )
    return _save(fig, "convergence")


# --- comparison with the recorded evaluations -------------------------------------------


def validation() -> Path:
    data = experiments.read("validation")
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 4.1))
    fig.subplots_adjust(left=0.07, right=0.99, top=0.7, bottom=0.14, wspace=0.34)

    def scatter(ax: Axes, part: dict[str, Any], scale: float) -> None:
        recorded, model = np.array(part["recorded"]) * scale, np.array(part["model"]) * scale
        close = np.array(part["is_near_last"], dtype=bool)
        ax.scatter(
            recorded[~close],
            model[~close],
            s=13,
            color=BLUE,
            alpha=0.6,
            lw=0,
            zorder=3,
            label="all others",
        )
        ax.scatter(
            recorded[close],
            model[close],
            s=13,
            color=ORANGE,
            alpha=0.8,
            lw=0,
            marker="s",
            zorder=4,
            label="near the last recorded design",
        )
        ax.set_aspect("equal")

    mass = data["wing_mass"]
    low, high = 8.5, 16.5
    axes[0].plot([low, high], [low, high], color=INK, lw=0.8)
    scatter(axes[0], mass, 1e-3)
    axes[0].set_xlim(low, high)
    axes[0].set_ylim(low, high)
    axes[0].set_xlabel("EMWET, recorded [t]")
    axes[0].set_ylabel("this model [t]")
    axes[0].set_title(f"Wing mass, {mass['n']} designs", fontsize=10, color=INK, loc="left")
    axes[0].text(
        0.96,
        0.05,
        f"mean error {mass['mean_abs_error_pct']:.1f} %",
        transform=axes[0].transAxes,
        va="bottom",
        ha="right",
        fontsize=8.8,
        color=INK,
    )
    reference_point = data["reference_design"]
    axes[0].annotate(
        "reference",
        xy=(
            reference_point["recorded_wing_mass"] / 1000.0,
            reference_point["model_wing_mass"] / 1000.0,
        ),
        xytext=(-34, -3),
        textcoords="offset points",
        fontsize=8.5,
        color=MUTED,
        ha="right",
        arrowprops={"arrowstyle": "-", "color": AXIS, "lw": 0.8},
    )

    case = data["emwet_case"]
    eta = np.array(case["eta"])
    axes[1].plot(eta, case["recorded_upper_mm"], color=INK, lw=1.4, label="EMWET")
    axes[1].plot(eta, case["model_upper_mm"], color=BLUE, lw=1.8, ls="--", label="this model")
    axes[1].set_xlabel("span fraction")
    axes[1].set_ylabel("upper panel thickness [mm]")
    axes[1].set_title("The sizing the margin was set on", fontsize=10, color=INK, loc="left")
    axes[1].set_xlim(0, 1)
    axes[1].set_ylim(0, None)
    axes[1].legend(loc="center right", bbox_to_anchor=(1.02, 0.62), fontsize=8.5, handlelength=1.5)

    ratio = data["lift_to_drag"]
    low, high = 11.0, 17.0
    axes[2].plot([low, high], [low, high], color=INK, lw=0.8)
    scatter(axes[2], ratio, 1.0)
    axes[2].set_xlim(low, high)
    axes[2].set_ylim(low, high)
    axes[2].set_xlabel("Q3D, recorded")
    axes[2].set_ylabel("this model")
    axes[2].set_title(
        f"Lift-to-drag ratio, {ratio['n']} designs", fontsize=10, color=INK, loc="left"
    )
    axes[2].text(
        0.04,
        0.96,
        f"mean error\n{ratio['others']['mean_abs_error_pct']:.1f} % (blue)\n{ratio['near_last']['mean_abs_error_pct']:.1f} % (orange)",
        transform=axes[2].transAxes,
        va="top",
        fontsize=8.8,
        color=INK,
    )
    handles, labels = axes[2].get_legend_handles_labels()
    legend = fig.legend(
        handles,
        labels,
        loc="upper center",
        ncol=2,
        bbox_to_anchor=(0.5, 0.84),
        fontsize=9,
        handletextpad=0.2,
        markerscale=1.5,
    )
    for handle in legend.legend_handles:
        if handle is not None:
            handle.set_alpha(1.0)
    _titles(
        fig,
        "Recorded tool runs: mass 5 % off on average, L/D 2 % outside one group",
        "Each dot is one distinct design evaluated by TU Delft's EMWET (wing mass) or Q3D (aerodynamics) and by the models here.",
    )
    return _save(fig, "validation")


# --- structure --------------------------------------------------------------------------


def structure_figure() -> Path:
    designs = _three_designs()
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 4.0))
    fig.subplots_adjust(left=0.075, right=0.985, top=0.72, bottom=0.14, wspace=0.24)
    for (label, colour, design), style in zip(designs, ("-", "--", "-"), strict=True):
        box = problem.wing_box(design, design.mtow)
        y = box.eta * design.planform.semi_span
        axes[0].plot(y, box.bending / 1e6, color=colour, lw=1.9, ls=style, label=label)
        axes[1].plot(y, 1e3 * box.upper, color=colour, lw=1.9, ls=style)
    axes[0].set_xlabel("spanwise position [m]")
    axes[0].set_ylabel("bending moment [MN m]")
    axes[0].set_title("Bending moment in the 2.5 g pull-up", fontsize=10, color=INK, loc="left")
    axes[1].set_xlabel("spanwise position [m]")
    axes[1].set_ylabel("equivalent thickness [mm]")
    axes[1].set_title("Upper panel of the wing box", fontsize=10, color=INK, loc="left")
    for ax in axes:
        ax.set_xlim(0, None)
        ax.set_ylim(0, None)
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="upper center",
        ncol=3,
        bbox_to_anchor=(0.5, 0.85),
        fontsize=9,
        handlelength=2.6,
    )
    reference, full = experiments.read("reference"), experiments.freedom("full")
    _titles(
        fig,
        "Higher bending moment, yet thinner panels inboard: the wing box got deeper",
        f"Wing mass in this model: {reference['wing_mass'] / 1000:.1f} t for the reference, {full['wing_mass'] / 1000:.1f} t for the +20 % wing. Loads and sizing along the span.",
    )
    return _save(fig, "structure")


def draw_all(folder: Path = FIGURES) -> list[Path]:
    _OUTPUT[0] = folder
    _style()
    return [
        planform(),
        airfoils(),
        wing_3d(),
        pressure(),
        spanwise(),
        breakdown(),
        freedoms(),
        convergence(),
        validation(),
        structure_figure(),
    ]
