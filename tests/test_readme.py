"""The numbers the README quotes in its prose are read from ``results/`` or from the code.

The README is compared with whitespace collapsed, so line breaks do not matter.
"""

from typing import Any

import numpy as np
import pytest

from wingmdo import aero, experiments, problem, report, structure, vlm
from wingmdo.design import (
    KINK_ETA,
    LOWER,
    N_CST,
    N_VARIABLES,
    REFERENCE_LIFT_TO_DRAG,
    UPPER,
    Design,
)
from wingmdo.design import REFERENCE as REFERENCE_VECTOR

MINUS = "\u2212"
README = " ".join(report.README.read_text().split())
REFERENCE = experiments.read("reference")
RUNS = experiments.read("freedoms")["runs"]
STARTS = experiments.read("starts")["runs"]
ARCHITECTURES = experiments.read("architectures")
VALIDATION = experiments.read("validation")
SENSITIVITY = experiments.read("sensitivity")


def saving(fuel: float) -> float:
    return float(100.0 * (1.0 - fuel / REFERENCE["fuel"]))


def saved(key: str) -> float:
    return saving(RUNS[key]["fuel"])


def quoted(text: str) -> None:
    assert text in README, f"the README does not say: {text}"


def analysed(result: dict[str, Any]) -> problem.Analysis:
    return problem.analyse(Design(np.array(result["x"])))


def test_tables_and_summary_are_up_to_date() -> None:
    text = report.README.read_text()
    assert report.render(text) == text
    assert "TBD" not in text


def test_headline() -> None:
    full = RUNS["full"]
    quoted(
        f"**{full['fuel']:,.0f} kg of fuel instead of {REFERENCE['fuel']:,.0f} kg ({MINUS}{saved('full'):.1f} %)**"
    )
    quoted(f"36 m airport gate limit the saving is {saved('gate'):.1f} %")
    quoted(
        f"reshaping the airfoils alone saves {saved('airfoils'):.1f} %, re-planning the wing alone {saved('planform'):.1f} %"
    )
    quoted(f"{VALIDATION['n_recorded']:,} recorded evaluations")
    assert experiments.GATE_SPAN == 36.0
    mass, ratio = VALIDATION["wing_mass"], VALIDATION["lift_to_drag"]
    quoted(
        f"Wing mass differs by {mass['mean_abs_error_pct']:.0f} % on average, the lift-to-drag ratio by about "
        f"{ratio['others']['mean_abs_error_pct']:.0f} % outside one group of near-identical designs ({ratio['near_last']['mean_abs_error_pct']:.0f} % there)"
    )
    # the stated causes of a large saving: a thin kink airfoil, an outer wing beyond drag divergence
    quoted(
        "an 8 % thick airfoil at the kink and, in this model, an outer wing beyond drag divergence"
    )
    assert REFERENCE["max_thickness"][1] == pytest.approx(0.080, abs=0.001)
    offset = SENSITIVITY["reference_mass"]
    quoted("with either of the two taken more cautiously it is about 11 %, with both about 9 %")
    assert round(saving(SENSITIVITY["wave_drag"][0]["fuel"])) == 11
    assert round(saving(offset["designs"]["full"]["fuel"])) == 11
    assert round(saving(offset["with_lowest_wave_drag_constant"]["fuel"])) == 9
    assert (
        offset["with_lowest_wave_drag_constant"]["factor"]
        == SENSITIVITY["wave_drag"][0]["factor"]
        == 10.0
    )


def test_speed_claims() -> None:
    quoted("takes less than 10 ms")
    quoted("an optimisation with 45 variables about two minutes on a laptop")
    assert REFERENCE["seconds_per_pass"] < 0.010
    assert 60.0 < ARCHITECTURES["idf"]["passes"] * REFERENCE["seconds_per_pass"] < 180.0
    lower, upper = experiments.bounds("full")
    assert int(np.sum(upper > lower)) == 45


def test_problem_statement() -> None:
    quoted(f"a {REFERENCE['area']:.1f} m² wing of {REFERENCE['span']:.1f} m span")
    quoted(f"{REFERENCE['mtow'] / 1000:.0f} t at take-off")
    quoted(f"cruise at Mach {aero.CRUISE.mach} and 11 km altitude")
    assert aero.CRUISE.density == pytest.approx(0.3639, rel=0.01)  # standard atmosphere at 11 km
    quoted(f"described by {N_VARIABLES} numbers")
    quoted(f"each with {N_CST} + {N_CST} CST (Kulfan) coefficients")
    quoted(f"reference value of {problem.MAX_WING_LOADING:.0f} kg/m²")
    quoted(
        f"at least {100 * problem.MIN_THICKNESS_RATIO:.0f} % of the reference thickness at {len(problem.THICKNESS_STATIONS)} chord stations"
    )
    quoted(f"the tip chord is at least {problem.MIN_TIP_CHORD:.0f} m")
    quoted(f"{problem.RANGE / 1e6:,.0f},000 km mission")
    quoted(f"The kink sits at {100 * KINK_ETA:.0f} % of the semi-span")
    quoted(
        f"twist between {MINUS}{-LOWER[41]:.0f}° and +{UPPER[41]:.0f}° at the kink and between {MINUS}{-LOWER[42]:.0f}° and +{UPPER[42]:.0f}° at the tip"
    )
    np.testing.assert_allclose(LOWER[:4] / REFERENCE_VECTOR[:4], 0.8)
    np.testing.assert_allclose(UPPER[:4] / REFERENCE_VECTOR[:4], 1.2)


def test_model_table() -> None:
    lattice = vlm.build_lattice(Design.reference().planform)
    quoted(f"{len(lattice.eta)} horseshoe vortices per half-wing")
    quoted(
        f"spars at {100 * structure.FRONT_SPAR:.0f} % and {100 * structure.REAR_SPAR:.0f} % chord"
    )
    quoted(f"turbulent from {100 * aero.TRANSITION:.0f} % chord")
    quoted(f"a {aero.PULL_UP_LOAD_FACTOR} g pull-up at Mach {aero.PULL_UP.mach}")
    quoted(f"c<sub>d</sub> = {aero.SETTINGS.wave_drag_factor:.0f} (M {MINUS} M<sub>crit</sub>)⁴")
    quoted(f"its drag is what makes the reference lift-to-drag ratio {REFERENCE_LIFT_TO_DRAG:.0f}")
    assert aero.SWEEP_LINE == 0.25


def test_insight_two_routes() -> None:
    shapes, plan = RUNS["airfoils"], RUNS["planform"]
    quoted(f"Reshaping the airfoils with the planform frozen saves {saved('airfoils'):.1f} %")
    quoted(f"Re-planning the wing with the airfoils frozen saves {saved('planform'):.1f} %")
    overlap = round(saved("airfoils"), 1) + round(saved("planform"), 1) - round(saved("full"), 1)
    quoted(f"Both together save {saved('full'):.1f} %, {overlap:.1f} points short of the sum")
    without = saving(REFERENCE["fuel_without_wave_drag"])
    quoted(f"worth by itself ({without:.1f} %")
    assert abs(overlap - without) < 1.0  # "about what the wave drag ... is worth"
    quoted(f"({1e4 * REFERENCE['cd_wave']:.0f} drag counts, down to 2)")
    assert all(round(1e4 * RUNS[key]["cd_wave"]) == 2 for key in ("airfoils", "planform", "full"))
    quoted(
        f"from {100 * REFERENCE['max_thickness'][1]:.1f} % to {100 * shapes['max_thickness'][1]:.1f} %"
    )
    quoted(f"the lift-to-drag ratio rises only to {shapes['lift_to_drag']:.2f}")
    quoted(
        f"make the wing {(REFERENCE['wing_mass'] - shapes['wing_mass']) / 1000:.1f} t lighter "
        f"({shapes['wing_mass']:,.0f} kg instead of {REFERENCE['wing_mass']:,.0f} kg)"
    )
    # "the deeper wing box, and the lower loads that follow": both parts are real
    shapes_design = Design(np.array(shapes["x"]))
    at_reference_mass = problem.wing_box(shapes_design, REFERENCE["mtow"]).wing_mass
    assert shapes["wing_mass"] < at_reference_mass < REFERENCE["wing_mass"]
    quoted(f"the take-off mass falls by {100 * (1 - shapes['mtow'] / REFERENCE['mtow']):.1f} %")
    quoted(f"from {REFERENCE['area']:.0f} m² to {plan['area']:.0f} m²")
    quoted(f"(lift coefficient {plan['cl']:.2f} instead of {REFERENCE['cl']:.2f})")
    quoted(f"the lift-to-drag ratio rises to {plan['lift_to_drag']:.2f}")
    quoted(f"the wing mass hardly changes ({plan['wing_mass']:,.0f} kg)")
    assert abs(plan["wing_mass"] / REFERENCE["wing_mass"] - 1.0) < 0.03
    assert plan["span"] > REFERENCE["span"]  # "adds span on the way"
    quoted(f"flaps, slats and skins of a {plan['area']:.0f} m² wing")


def test_insight_rooftop() -> None:
    full = RUNS["full"]
    cut = 0.72
    optimised, reference = analysed(full), analysed(REFERENCE)
    eta = optimised.wing.lift.lattice.eta
    strip = int(np.argmin(np.abs(eta - cut)))

    def sonic_suction(analysis: problem.Analysis) -> float:
        mach_normal = aero.CRUISE.mach * np.cos(analysis.wing.sweep[strip])
        levels = np.linspace(0.0, 3.0, 30001)
        return float(levels[np.argmin(np.abs(aero.critical_mach(-levels) - mach_normal))])

    # the reference: "a suction peak at the nose, more than twice the level at which the flow turns sonic"
    peak = reference.wing.sections.edge_speed_upper[strip] ** 2 - 1.0
    assert peak[:3].max() > 2.0 * sonic_suction(reference) and peak[:3].max() > 1.5 * peak[10]
    quoted(
        f"the lift coefficient of the normal section at {100 * cut:.0f} % of the span falls from "
        f"{reference.wing.sections.lift[strip]:.2f} to {optimised.wing.sections.lift[strip]:.2f}"
    )
    # "nearly constant over the first half of the chord", and "above the sonic level"
    suction = optimised.wing.sections.edge_speed_upper[strip] ** 2 - 1.0
    front = suction[:16]  # stations up to 48 % chord
    assert np.ptp(front) < 0.06 and front.min() > sonic_suction(optimised)
    # "over most of the span they fly about 0.06 beyond their critical Mach number,
    # where this model puts drag divergence at 0.11"
    excess = aero.CRUISE.mach * np.cos(optimised.wing.sweep) - optimised.wing.sections.mach_critical
    assert np.all(np.abs(excess[eta < 0.9] - 0.06) < 0.01)
    quoted(f"drag divergence at {aero.drag_divergence_margin():.2f}")
    assert (
        np.max(excess) < aero.drag_divergence_margin()
    )  # figure title: "drop below drag divergence"


def test_insight_sweep_and_span() -> None:
    full, relaxed = RUNS["full"], SENSITIVITY["relaxed_sweep"]
    assert "semi_span" in full["at_upper_bound"]  # "the span grows to its bound"
    quoted(
        f"falls from {REFERENCE['sweep_quarter_chord_outboard_deg']:.0f}° to {full['sweep_quarter_chord_outboard_deg']:.0f}°"
    )
    induced = [r["cd_induced"] * r["area"] for r in (REFERENCE, full)]
    quoted(f"Induced drag falls by {100 * (1 - induced[1] / induced[0]):.0f} %")
    # "the tip trailing edge sits on its forward bound and the tip chord on its 1 m minimum"
    assert "tip_te_x" in full["at_lower_bound"] and "tip_chord_min" in full["active_constraints"]
    quoted(
        f"at {100 * relaxed['tip_bound']:.0f} % of its reference position instead of {100 * LOWER[2] / REFERENCE_VECTOR[2]:.0f} %"
    )
    quoted(
        f"follows it to {relaxed['sweep_quarter_chord_outboard_deg']:.0f}° and saves another "
        f"{full['fuel'] - relaxed['fuel']:.0f} kg of fuel ({100 * (1 - relaxed['fuel'] / full['fuel']):.1f} %)"
    )
    assert "tip_te_x" in relaxed["at_lower_bound"]  # "That run ends on its bound again"
    assert relaxed["tip_chord"] == pytest.approx(problem.MIN_TIP_CHORD, abs=1e-6)


def test_insight_longer_wing_and_gate() -> None:
    full, gate = RUNS["full"], RUNS["gate"]
    quoted(
        f"spans {100 * (full['span'] / REFERENCE['span'] - 1):.0f} % more than the reference and weighs "
        f"{100 * (1 - full['wing_mass'] / REFERENCE['wing_mass']):.1f} % less ({full['wing_mass']:,.0f} kg against {REFERENCE['wing_mass']:,.0f} kg)"
    )
    heavy = SENSITIVITY["optimum_with_reference_airfoils"]["wing_mass"]
    quoted(f"sized for the same take-off mass, would weigh {heavy:,.0f} kg")
    assert heavy > REFERENCE["wing_mass"] > full["wing_mass"]
    # "With the reference wing taken at the level of the recorded tool ... about the same, within 3 %"
    offset = SENSITIVITY["reference_mass"]
    lighter_reference = REFERENCE["wing_mass"] - offset["offset"]
    for wing_mass in (full["wing_mass"], offset["designs"]["full"]["wing_mass"]):
        assert abs(wing_mass / lighter_reference - 1.0) < 0.03
    quoted("the two wings weigh about the same, within 3 %")
    quoted(
        f"A {full['span']:.1f} m wing does not fit a gate for ICAO code C aircraft (span below 36 m)"
    )
    quoted(f"the saving is {saved('gate'):.1f} % instead of {saved('full'):.1f} %")
    quoted(
        f"the last {full['span'] - gate['span']:.1f} m of span add {(full['wing_mass'] - gate['wing_mass']) / 1000:.1f} t of wing mass "
        f"and save {gate['fuel'] - full['fuel']:.0f} kg of fuel"
    )


def test_insight_twist() -> None:
    coupled, alone = RUNS["twist"], SENSITIVITY["aerodynamic_twist"]
    quoted(
        f"would stop at {-alone['twist_deg'][2]:.1f}° of washout at the tip, where the lift-to-drag ratio is highest ({alone['lift_to_drag_at_reference_masses']:.2f})"
    )
    quoted(
        f"goes on to {-coupled['twist_deg'][2]:.1f}°: it gives that gain back ({coupled['lift_to_drag']:.2f})"
    )
    quoted(
        f"takes a wing {REFERENCE['wing_mass'] - coupled['wing_mass']:.0f} kg lighter instead of "
        f"{REFERENCE['wing_mass'] - alone['wing_mass']:.0f} kg"
    )
    saved_coupled, saved_alone = (
        REFERENCE["fuel"] - coupled["fuel"],
        REFERENCE["fuel"] - alone["fuel"],
    )
    quoted(
        f"another {saved_coupled - saved_alone:.0f} kg of fuel ({saved_coupled:.0f} kg saved instead of {saved_alone:.0f} kg)"
    )
    assert coupled["lift_to_drag"] < alone["lift_to_drag_at_reference_masses"]


def test_insight_starts() -> None:
    fuel = np.array([run["fuel"] for run in STARTS])
    quoted("five scattered designs")
    quoted("up to a quarter of its range")
    assert experiments.START_SPREAD == 0.25 and len(STARTS) == 6
    quoted("All six runs end within 0.2 kg of fuel of each other, at the same planform")
    assert np.ptp(fuel) < 0.2
    assert np.ptp([run["area"] for run in STARTS]) < 0.5
    assert np.ptp([run["sweep_quarter_chord_outboard_deg"] for run in STARTS]) < 0.1


def test_insight_architectures() -> None:
    idf, mdf = ARCHITECTURES["idf"], ARCHITECTURES["mdf"]
    quoted("Both end at the same fuel mass, within 0.1 kg")
    assert abs(mdf["fuel"] - idf["fuel"]) < 0.1
    # "Two architectures, one design": the same planform and airfoils, not only the same fuel
    np.testing.assert_allclose(mdf["x"][:4], idf["x"][:4], rtol=2e-3)
    assert np.max(np.abs(np.array(mdf["x"][4:40]) - np.array(idf["x"][4:40]))) < 0.01
    quoted(f"MDF needs {mdf['passes'] / idf['passes']:.1f} times as many passes")
    first_step = idf["history"][1]["fuel"] / idf["history"][0]["fuel"]
    assert 0.6 < first_step < 0.72  # '"saves" a third of the fuel'
    assert idf["history"][1]["inconsistency"] > 0.05
    quoted("down to a relative change of 10⁻¹¹")


def test_validation_claims() -> None:
    mass, ratio = VALIDATION["wing_mass"], VALIDATION["lift_to_drag"]
    quoted(
        f"{VALIDATION['n_distinct_designs']} are distinct designs, {ratio['n']} of them with a result from Q3D"
    )
    assert mass["n"] == VALIDATION["n_distinct_designs"]
    quoted(
        f"A seventh of the distinct designs ({mass['near_last']['n']} of {mass['n']}) lie within "
        f"{100 * VALIDATION['near_fraction']:.0f} % of the range of every geometry variable of one design"
    )
    assert round(mass["n"] / mass["near_last"]["n"]) == 7
    quoted(f"the margin of {structure.STRESS_MARGIN} between material strength and allowed stress")
    quoted(
        f"the {mass['near_last']['n']} designs near it are not independent of the calibration; for the other "
        f"{mass['others']['n']} the mean error is {mass['others']['mean_abs_error_pct']:.1f} %"
    )
    quoted(
        "The model is typically 5 % below EMWET (nine designs in ten lie between 6 % and 1 % below)"
    )
    assert round(100 * (1 - mass["median_ratio"])) == 5
    assert [round(100 * (1 - r)) for r in mass["ratio_5_to_95"]] == [6, 1]
    point = VALIDATION["reference_design"]
    quoted(
        f"Only four designs lie above: the reference ({100 * (mass['reference_ratio'] - 1):.0f} % above, "
        f"{point['model_wing_mass']:,.0f} kg against {point['recorded_wing_mass']:,.0f} kg) and the three designs nearest to it"
    )
    assert len(mass["ratios_above_one"]) == 4 and mass["above_one_are_reference_and_nearest"]
    assert max(mass["ratios_above_one"]) == pytest.approx(mass["reference_ratio"])
    offset = SENSITIVITY["reference_mass"]["offset"]
    quoted(
        f"about {offset / 1000:.1f} t smaller if the model stood to EMWET at the reference as it does for the typical design"
    )
    others, close = ratio["others"], ratio["near_last"]
    quoted(
        f"For the {others['n']} designs that are not near the last recorded one the mean error is "
        f"{others['mean_abs_error_pct']:.1f} % (correlation {others['correlation']:.2f})"
    )
    wing_share = 1.0 - REFERENCE["cd_rest"] / (
        REFERENCE["cd_induced"]
        + REFERENCE["cd_viscous"]
        + REFERENCE["cd_wave"]
        + REFERENCE["cd_rest"]
    )
    assert 0.55 < wing_share < 0.60  # "the wing is a little under 60 % of the drag"
    assert round(others["mean_abs_error_pct"] / wing_share) == 3  # "about 3 % of wing drag"
    quoted(
        f"For the {close['n']} designs near the last recorded one this model gives {np.mean(ratio['near_last_model_range']):.1f} where Q3D gave "
        f"{ratio['near_last_recorded_range'][0]:.1f} to {ratio['near_last_recorded_range'][1]:.1f}, about {100 * (close['mean_ratio'] - 1):.0f} % more"
    )
    assert np.ptp(ratio["near_last_model_range"]) < 0.05
    quoted(
        f"{point['model_wing_drag']:.4f} against {point['recorded_wing_drag']:.4f} from Q3D ({MINUS}{100 * (1 - point['model_wing_drag'] / point['recorded_wing_drag']):.0f} %)"
    )
    repeats, steps = ratio["repeats"], ratio["coefficient_steps"]
    quoted(f"({repeats['groups_within_0.004']} of {repeats['groups']} groups within 0.004)")
    quoted(
        f"a step of {steps['median_step']:.3f} in a single airfoil coefficient moves the recorded lift-to-drag ratio by "
        f"{steps['median_change_recorded']:.2f} in the median, and by more than 0.1 in {100 * steps['share_above_0.1']:.0f} % of the {steps['n']} such steps on record"
    )
    quoted(
        f"with changes of {steps['median_change_model']:.3f}, and the two are uncorrelated (r = {steps['correlation']:.2f})"
    )


def test_coverage_claim() -> None:
    """ "No distinct recorded design with a Q3D result has more span, a higher aspect ratio
    or less sweep than the reference; the optimised wings lie on the other side." """
    ranges = VALIDATION["recorded_ranges"]["with_lift_to_drag"]
    assert ranges["span"][1] == pytest.approx(REFERENCE["span"], abs=1e-6)
    assert ranges["aspect_ratio"][1] == pytest.approx(REFERENCE["aspect_ratio"], abs=1e-6)
    assert ranges["sweep"][0] == pytest.approx(
        REFERENCE["sweep_quarter_chord_outboard_deg"], abs=1e-6
    )
    quoted("No distinct recorded design with a Q3D result has more span")
    for run in (RUNS["gate"], RUNS["full"]):
        assert run["span"] > ranges["span"][1] and run["aspect_ratio"] > ranges["aspect_ratio"][1]
        assert run["sweep_quarter_chord_outboard_deg"] < ranges["sweep"][0]
        assert not report.outside_record(run, "thickness_root")
        assert report.outside_record(run, "thickness_kink") and report.outside_record(
            run, "thickness_tip"
        )


def test_caveats() -> None:
    full = RUNS["full"]
    quoted(f"would already need {saving(REFERENCE['fuel_without_wave_drag']):.1f} % less fuel")
    offset = SENSITIVITY["reference_mass"]
    quoted(f"the reference wing is {offset['offset']:,.0f} kg too heavy here")
    quoted(
        f"the saving would be {saving(offset['designs']['full']['fuel']):.1f} % instead of {saved('full'):.1f} % "
        f"({saving(offset['designs']['gate']['fuel']):.1f} % instead of {saved('gate'):.1f} % inside the gate limit), and "
        f"{saving(offset['with_lowest_wave_drag_constant']['fuel']):.1f} % with the lower wave-drag constant as well"
    )
    quoted(
        f"hold {REFERENCE['tank_capacity'] / 1000:.1f} t of the {REFERENCE['fuel'] / 1000:.1f} t of fuel"
    )
    quoted(
        f"{REFERENCE['min_confidence']:.2f} for the reference, {RUNS['gate']['min_confidence']:.2f} and {full['min_confidence']:.2f} for the "
        f"two optimised wings, and {RUNS['airfoils']['min_confidence']:.2f} for the wing with only the airfoils reshaped"
    )
    for run in (RUNS["gate"], full):
        active = run["active_constraints"]
        assert "tip_chord_min" in active and any(name.startswith("thickness_") for name in active)
    assert [variant["factor"] for variant in SENSITIVITY["wave_drag"]] == [
        10.0,
        20.0,
        40.0,
    ]  # half and twice
    # "most of its outer wing flies beyond drag divergence": all of it but the last tenth
    reference = analysed(REFERENCE)
    eta = reference.wing.lift.lattice.eta
    excess = aero.CRUISE.mach * np.cos(reference.wing.sweep) - reference.wing.sections.mach_critical
    assert np.all(excess[(eta > 0.4) & (eta < 0.9)] > aero.drag_divergence_margin())
    quoted("most of its outer wing flies beyond drag divergence")


def test_readme_of_the_reference_data() -> None:
    text = " ".join((experiments.ROOT / "reference" / "README.md").read_text().split())
    designs, ratio, mass = experiments.recorded_evaluations()
    assert f"{len(designs):,} rows" in text
    assert f"({int(np.sum(np.isnan(ratio)))} rows)" in text  # without a result from Q3D
    assert int(np.sum(np.isnan(mass))) == 1  # "empty in one row"
    distinct = VALIDATION["n_distinct_designs"]
    assert f"{distinct} rows are distinct designs" in text
    assert f"{VALIDATION['lift_to_drag']['n']} of them with a result from Q3D" in text


def test_reproduction_note() -> None:
    quoted("fourteen optimisations")
    assert (
        len(experiments.FREEDOMS)
        + experiments.N_STARTS
        + 1
        + len(experiments.WAVE_DRAG_FACTORS)
        + 1
        == 14
    )
