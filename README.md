# Wing design optimisation of an A321-class aircraft

[![CI](https://github.com/piotr-druzdzel/Wing-Design-Optimization-TU-Delft/actions/workflows/ci.yml/badge.svg)](https://github.com/piotr-druzdzel/Wing-Design-Optimization-TU-Delft/actions/workflows/ci.yml)

A multidisciplinary design optimisation (MDO) of a transport-aircraft wing: aerodynamics,
structures and mission performance are coupled, and an optimiser changes the planform, the
airfoils and the twist of the wing to burn the least fuel on a 5,000 km mission.

![Reference and optimised wing](figures/wing_3d.png)

**In short**

- The optimised wing needs **21,376 kg of fuel instead of 24,607 kg (−13.1 %)**. Inside
  today's 36 m airport gate limit the saving is 11.5 %.
- There are two routes to most of that saving, and they overlap: reshaping the airfoils
  alone saves 9.2 %, re-planning the wing alone 9.3 %.
- The whole analysis is open and fast: one pass through the three disciplines takes less
  than 10 ms, an optimisation with 45 variables about two minutes on a laptop. Two MDO
  architectures (IDF and MDF) end at the same design.
- The models are compared with 1,563 recorded evaluations of the tools the problem was
  first solved with. Wing mass differs by 5 % on average, the lift-to-drag ratio by about
  2 % outside one group of near-identical designs (11 % there); the optimised wings lie
  outside what was recorded.

The saving is large because the reference wing is a plain starting point (an 8 % thick
airfoil at the kink and, in this model, an outer wing beyond drag divergence), not a
production wing. It also depends on the constant of the wave-drag law and on the wing mass
of the reference, which this model puts higher than the recorded tool does: with either of
the two taken more cautiously it is about 11 %, with both about 9 %. See
[what the numbers do not say](#what-the-numbers-do-not-say).

## The problem

The aircraft is of the A321 class: 89 t at take-off, a 122.4 m² wing of 33.9 m span, cruise
at Mach 0.76 and 11 km altitude. Everything but the wing is frozen. The wing is described
by 46 numbers:

| Variables | Count | Meaning |
| :--- | ---: | :--- |
| Planform | 4 | root chord, sweep (x of the tip leading edge), tip chord (x of the tip trailing edge), semi-span |
| Airfoils | 36 | root, kink and tip airfoil, each with 6 + 6 CST (Kulfan) coefficients for the upper and lower surface |
| Twist | 3 | at root, kink and tip; the root value is fixed, as only twist relative to the root matters |
| Coupling | 3 | lift-to-drag ratio, take-off mass, fuel mass: the values the disciplines exchange |

The kink sits at 37 % of the semi-span, and the trailing edge inboard of it is unswept.

**Objective:** the fuel mass for the 5,000 km mission.

**Constraints:**

- the wing tanks keep their share of the fuel: tank volume per kilogram of fuel does not
  fall below that of the reference;
- the wing loading does not exceed the reference value of 727 kg/m² (take-off and landing);
- every airfoil keeps at least 75 % of the reference thickness at 18 chord stations;
- the tip chord is at least 1 m and not larger than the kink chord;
- bounds from the original assignment: ±20 % on the planform variables, a box for every
  airfoil coefficient, twist between −3° and +1° at the kink and between −10° and +1° at
  the tip.

Three disciplines depend on one another, which is what makes the problem multidisciplinary:

```mermaid
%%{init: {"flowchart": {"wrappingWidth": 260, "minNodeWidth": 50, "rankSpacing": 30, "nodeSpacing": 30, "diagramPadding": 10}}}%%
flowchart TB
    G["Wing geometry<br/>planform, airfoils, twist"]
    A["Aerodynamics<br/>lift distribution and drag in cruise"]
    S["Structures<br/>wing box sized for a 2.5 g pull-up"]
    P["Performance<br/>Breguet range equation"]
    M(["take-off mass =<br/>wing + fuel + rest of aircraft"])
    F(["fuel for 5,000 km<br/>minimised"])

    G --> A
    G --> S
    A -- "lift-to-drag ratio" --> P
    S -- "wing mass" --> M
    P -- "fuel mass" --> M
    M -- "sets the lift needed" --> A
    M -- "sets the pull-up loads" --> S
    M --> P
    P --> F
```

A lighter wing lowers the take-off mass, which lowers the lift needed, the drag, the fuel
and the loads, which again makes the wing lighter. The optimiser has to find the wing for
which this loop closes at the lowest fuel mass.

## The models

Every model is open and runs in milliseconds, so the complete study is reproducible on a
laptop.

| Discipline | Model | Source |
| :--- | :--- | :--- |
| Geometry | Cranked planform; airfoils by the class-shape transformation (CST); ruled surfaces between the three stations | [`design.py`](src/wingmdo/design.py), [`airfoil.py`](src/wingmdo/airfoil.py) |
| Lift distribution, induced drag | Weissinger's L-method (an extended lifting line): 30 horseshoe vortices per half-wing, Prandtl-Glauert compressibility, zero-lift angles of the sections from thin-airfoil theory, induced drag in the Trefftz plane | [`vlm.py`](src/wingmdo/vlm.py) |
| Viscous drag | Each strip as an airfoil in the flow normal to its quarter-chord line (simple sweep theory: Mach number times cos Λ, lift coefficient over cos² Λ, all ordinates over cos Λ). [NeuralFoil](https://github.com/peterdsharpe/NeuralFoil), a neural-network surrogate of XFOIL, analyses it in incompressible flow at the lift coefficient reduced by the Prandtl-Glauert factor; turbulent from 5 % chord; Reynolds number on the streamwise chord; drag taken unscaled | [`aero.py`](src/wingmdo/aero.py) |
| Wave drag | Critical Mach number of each section from its lowest pressure in incompressible flow (the fit of [AeroSandbox](https://github.com/peterdsharpe/AeroSandbox)); above it Lock's fourth-power law, c<sub>d</sub> = 20 (M − M<sub>crit</sub>)⁴, times cos³ Λ | [`aero.py`](src/wingmdo/aero.py) |
| Structure | Wing box between the spars at 18 % and 58 % chord, sized station by station for a 2.5 g pull-up at Mach 0.82: panels for bending (strength, buckling between ribs), spar webs for shear and torque, minimum gauge; relief from the engine and the wing's own mass, none from fuel; box mass to wing mass by the EMWET regression | [`structure.py`](src/wingmdo/structure.py) |
| Performance | Breguet range equation with a fixed fuel fraction for everything outside the cruise | [`problem.py`](src/wingmdo/problem.py) |
| Optimiser | SLSQP (sequential quadratic programming) from SciPy, forward-difference gradients | [`optimize.py`](src/wingmdo/optimize.py) |

Two constants describe the rest of the aircraft and are found at the reference design, as
in the original assignment: its drag is what makes the reference lift-to-drag ratio 16, its
mass is what makes the reference take-off mass 89 t.

## Results

<!-- results:designs:start -->
|  | Reference | Optimised, span ≤ 36 m | Optimised, span ≤ +20 % |
| :--- | ---: | ---: | ---: |
| **Fuel for the mission [kg]** | **24,607** | **21,779 (−11.5 %)** | **21,376 (−13.1 %)** |
| Lift-to-drag ratio in cruise | 16.00 | 16.92 (+5.8 %) | 18.12 (+13.3 %) |
| Take-off mass [kg] | 89,000 | 81,822 (−8.1 %) | 84,107 (−5.5 %) |
| Wing mass [kg] | 15,492 | 11,142 (−28.1 %) | 13,830 (−10.7 %) |
| Span [m] | 33.9 | 36.0 | 40.7 |
| Wing area [m²] | 122.4 | 122.1 | 130.8 |
| Aspect ratio | 9.4 | 10.6 | 12.6 |
| Sweep of the outer wing, quarter chord [°] | 25.1 | 18.8 | 17.0 |
| Chords at root / kink / tip [m] | 7.00 / 3.73 / 1.43 | 6.44 / 3.77 / 1.00 | 6.18 / 3.51 / 1.00 |
| Airfoil thickness at root / kink / tip [% chord] | 13.6 / 8.0 / 10.6 | 17.5 / 15.4 / 8.0 | 17.4 / 15.6 / 8.0 |
| Twist at kink / tip [°] | +0.0 / +0.0 | −1.8 / −2.1 | −1.7 / −1.8 |
| Lift coefficient in cruise | 0.662 | 0.614 | 0.594 |
| Drag counts: induced / viscous / wave | 151 / 67 / 21 | 114 / 72 / 2 | 90 / 72 / 2 |
| Span efficiency | 0.984 | 0.991 | 0.986 |
<!-- results:designs:end -->

"Drag counts" are drag coefficients times 10,000, each on the wing area of its own design.

![Planforms](figures/planform.png)

### 1. Two routes to the saving, and they overlap

The same wing was optimised five times, each time with a different set of variables free:

<!-- results:freedoms:start -->
| Free to change | Geometry variables | Fuel [kg] | vs reference | L/D | Wing mass [kg] | Area [m²] | Wave drag [counts] |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| nothing (reference) | 0 | 24,607 |  | 16.00 | 15,492 | 122.4 | 21 |
| twist | 2 | 24,413 | −0.8 % | 16.00 | 14,984 | 122.4 | 18 |
| twist + airfoil shapes | 38 | 22,339 | −9.2 % | 16.19 | 10,214 | 122.4 | 2 |
| twist + planform | 6 | 22,312 | −9.3 % | 17.72 | 15,273 | 178.0 | 2 |
| everything, span within the 36 m gate limit | 42 | 21,779 | −11.5 % | 16.92 | 11,142 | 122.1 | 2 |
| everything, span up to +20 % | 42 | 21,376 | −13.1 % | 18.12 | 13,830 | 130.8 | 2 |
<!-- results:freedoms:end -->

![Fuel saving by design freedom](figures/freedoms.png)

Reshaping the airfoils with the planform frozen saves 9.2 %. Re-planning the wing with the
airfoils frozen saves 9.3 %. Both together save 13.1 %, 5.4 points short of the sum. That
overlap is about what the wave drag of the reference wing is worth by itself (4.9 %, see
[below](#what-the-numbers-do-not-say)), and each route removes it (21 drag counts, down
to 2) in its own way.

- With the airfoils free, the optimiser reshapes them and thickens the kink airfoil from
  8.0 % to 16.6 %. This route works mostly through mass: the lift-to-drag ratio rises only
  to 16.19, but the deeper wing box, and the lower loads that follow, make the wing 5.3 t
  lighter (10,214 kg instead of 15,492 kg), and the take-off mass falls by 8.5 %.
- With only the planform free, it enlarges the wing from 122 m² to 178 m², so that every
  section carries less lift (lift coefficient 0.45 instead of 0.66), and it adds span on
  the way. This route works through drag: the lift-to-drag ratio rises to 17.72, while the
  wing mass hardly changes (15,273 kg). The mass model follows the wing box only; it has
  no term for the larger flaps, slats and skins of a 178 m² wing, so it flatters this
  route.

![Airfoils](figures/airfoils.png)

### 2. The suction peak becomes a rooftop

On the reference wing the outer sections carry a suction peak at the nose, more than twice
the level at which the flow turns sonic. On the optimised wing the sections are asked for
less (the lift coefficient of the normal section at 72 % of the span falls from 1.00 to
0.81), and the airfoils are reshaped until the suction is nearly constant over the first
half of the chord. This is what the wave-drag model asks for: it penalises only the lowest
pressure of a section, and for a given lift the lowest pressure is least extreme when the
suction is spread evenly. The plateau lies above the sonic level, so the sections are
supercritical: over most of the span they fly about 0.06 beyond their critical Mach
number, where this model puts drag divergence at 0.11. On a real airfoil such a plateau
ends in a shock, which this model does not contain.

![Pressure on the upper surface](figures/pressure.png)

![Spanwise lift and transonic margin](figures/spanwise.png)

### 3. Less sweep, more span

With everything free, the span grows to its bound (+20 %) and the sweep of the outer wing
falls from 25° to 17°. Induced drag falls by 36 %.

The 17° is a limit, not a balance: the tip trailing edge sits on its forward bound and
the tip chord on its 1 m minimum. With that bound moved forward (the tip may sit at 70 %
of its reference position instead of 80 %), the optimiser follows it to 14° and saves
another 43 kg of fuel (0.2 %). That run ends on its bound again, so these runs do not show
where the balance lies, only that the fuel mass changes little with sweep in this range.

![Drag and mass](figures/breakdown.png)

### 4. More span for about the same wing mass

In this model the optimised wing spans 20 % more than the reference and weighs 10.7 % less
(13,830 kg against 15,492 kg), because its airfoils are thicker where the bending moment
is largest, which makes the wing box deeper: the same planform with the reference
airfoils, sized for the same take-off mass, would weigh 18,481 kg. With the reference wing
taken at the level of the recorded tool (see
[the comparison of wing masses](#how-far-the-models-can-be-trusted)), the two wings weigh
about the same, within 3 %. What stands either way is that 20 % more span costs little or
no wing mass.

![Bending moment and panel thickness](figures/structure.png)

### 5. What the airport gate costs

A 40.7 m wing does not fit a gate for ICAO code C aircraft (span below 36 m), where the
A320 family parks. With the span limited to 36 m the saving is 11.5 % instead of 13.1 %:
the last 4.7 m of span add 2.7 t of wing mass and save 402 kg of fuel.

### 6. Twist alone: lift-to-drag ratio given up for a lighter wing

With only the twist free, an optimisation of the aerodynamics alone would stop at 1.1° of
washout at the tip, where the lift-to-drag ratio is highest (16.03). The coupled optimum
goes on to 2.4°: it gives that gain back (16.00) and takes a wing 508 kg lighter instead
of 240 kg. That is worth another 56 kg of fuel (194 kg saved instead of 138 kg). It is the
smallest example here of why the disciplines are optimised together.

### 7. Six different starts end at the same wing

The full problem was started from the reference and from five scattered designs (each
variable moved at random by up to a quarter of its range). All six runs end within 0.2 kg
of fuel of each other, at the same planform:

<!-- results:starts:start -->
| Start | Start span [m] / area [m²] / sweep [°] | Iterations | Fuel [kg] | Span [m] | Area [m²] | Sweep [°] | Wing mass [kg] |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| reference | 33.9 / 122 / 25 | 279 | 21,376.2 | 40.68 | 130.8 | 17.0 | 13,830 |
| scattered 1 | 33.0 / 104 / 27 | 295 | 21,376.2 | 40.68 | 130.7 | 17.0 | 13,840 |
| scattered 2 | 35.5 / 120 / 26 | 251 | 21,376.3 | 40.68 | 131.0 | 17.0 | 13,812 |
| scattered 3 | 34.8 / 107 / 23 | 281 | 21,376.2 | 40.68 | 130.8 | 17.0 | 13,837 |
| scattered 4 | 31.5 / 126 / 24 | 289 | 21,376.2 | 40.68 | 130.8 | 17.0 | 13,838 |
| scattered 5 | 35.9 / 169 / 22 | 254 | 21,376.2 | 40.68 | 130.7 | 17.0 | 13,837 |
<!-- results:starts:end -->

### 8. Two architectures, one design

The coupling between the disciplines can be closed in two ways:

```mermaid
%%{init: {"flowchart": {"wrappingWidth": 260, "minNodeWidth": 50, "rankSpacing": 30, "nodeSpacing": 30, "diagramPadding": 10}}}%%
flowchart TB
    subgraph IDF["IDF: the optimiser closes the loop"]
        direction LR
        O1["Optimiser<br/>geometry + lift-to-drag ratio,<br/>take-off mass, fuel mass"]
        D1["Aerodynamics, structures, performance<br/>one pass"]
        O1 --> D1
        D1 -- "fuel, constraints,<br/>three consistency gaps" --> O1
    end
    subgraph MDF["MDF: the analysis closes the loop"]
        direction LR
        O2["Optimiser<br/>geometry only"]
        D2["Aerodynamics, structures, performance<br/>repeated until consistent"]
        O2 --> D2
        D2 -- "fuel, constraints" --> O2
        D2 ~~~ pad["...................."]:::pad
    end
    IDF ~~~ MDF
    classDef pad fill:none,stroke:none,color:transparent
```

<!-- results:architectures:start -->
| Architecture | Free variables | Iterations | Passes through the disciplines | Fuel [kg] | L/D | Span [m] | Area [m²] |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| IDF | 42 geometry + 3 coupling | 279 | 12,972 | 21,376.2 | 18.121 | 40.68 | 130.8 |
| MDF | 42 geometry | 267 | 105,043 | 21,376.2 | 18.122 | 40.68 | 130.8 |
<!-- results:architectures:end -->

![Convergence of IDF and MDF](figures/convergence.png)

Both end at the same fuel mass, within 0.1 kg. Here MDF needs 8.1 times as many passes
through the disciplines, because every design it tries is first iterated to consistency:
by plain repeated substitution, down to a relative change of 10⁻¹¹ so that the
finite-difference gradients stay clean. A looser tolerance or a Newton solver would narrow
the gap. In return, every point MDF visits is a consistent aircraft, while IDF is only
consistent at the end: its first step in the figure "saves" a third of the fuel by
assuming a lift-to-drag ratio that the wing does not have.

## How far the models can be trusted

The problem was first solved with two tools of TU Delft, the quasi-three-dimensional
aerodynamic solver Q3D and the wing-weight estimator EMWET. 1,563 of their evaluations were
recorded at the time and are kept in [`reference/`](reference), together with one complete
EMWET sizing. Most are repeats, or steps in a single variable around an earlier
evaluation; 139 are distinct designs, 54 of them with a result from Q3D, and the
comparison counts only those. A seventh of the distinct designs (20 of 139) lie within 1 %
of the range of every geometry variable of one design, the last one recorded and the one
of the complete EMWET sizing; they are listed apart.

<!-- results:validation:start -->
| Quantity (recorded tool) | Distinct designs | n | Correlation | Mean of model / recorded | Range of model / recorded | Mean absolute error |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| Wing mass (EMWET) | all | 139 | 0.96 | 0.957 | 0.89 to 1.07 | 4.6 % |
|  | near the last recorded design | 20 |  | 0.944 | 0.94 to 0.95 | 5.6 % |
|  | all others | 119 | 0.96 | 0.959 | 0.89 to 1.07 | 4.4 % |
| Lift-to-drag ratio (Q3D) | all | 54 | 0.83 | 1.028 | 0.96 to 1.13 | 3.8 % |
|  | near the last recorded design | 12 |  | 1.108 | 1.06 to 1.13 | 10.8 % |
|  | all others | 42 | 0.95 | 1.004 | 0.96 to 1.07 | 1.8 % |
<!-- results:validation:end -->

![Comparison with the recorded evaluations](figures/validation.png)

- **Wing mass.** One constant of the structural model, the margin of 1.5 between material
  strength and allowed stress, was set on the one recorded sizing (same loads in, panel
  thickness out; middle panel). That sizing is of the last recorded design, so the 20
  designs near it are not independent of the calibration; for the other 119 the mean error
  is 4.4 %. The model is typically 5 % below EMWET (nine designs in ten lie between 6 %
  and 1 % below). Only four designs lie above: the reference (7 % above, 15,492 kg against
  14,467 kg) and the three designs nearest to it. Savings in wing mass counted from the
  reference would therefore be about 1.7 t smaller if the model stood to EMWET at the
  reference as it does for the typical design.
- **Lift-to-drag ratio.** For the 42 designs that are not near the last recorded one the
  mean error is 1.8 % (correlation 0.95). Both models are calibrated to 16 at the
  reference, and the wing is a little under 60 % of the drag, so this is about 3 % of wing
  drag. For the 12 designs near the last recorded one this model gives 13.2 where Q3D gave
  11.7 to 12.5, about 11 % more; the record cannot say which is right. At the reference
  design the wing drag coefficient is 0.0240 against 0.0248 from Q3D (−3 %).
- **Q3D's recorded output is not smooth at small scale, and the record cannot test the
  model there.** Repeated evaluations of identical inputs agree (101 of 102 groups within
  0.004), but a step of 0.001 in a single airfoil coefficient moves the recorded
  lift-to-drag ratio by 0.02 in the median, and by more than 0.1 in 22 % of the 732 such
  steps on record. The model answers the same steps with changes of 0.001, and the two are
  uncorrelated (r = 0.04). The agreement above is therefore one between whole designs. How
  the model responds to small changes of airfoil shape, on which the reshaping of the
  airfoils rests, is not confirmed by the record.
- **The optimised wings lie outside the record.** No distinct recorded design with a Q3D
  result has more span, a higher aspect ratio or less sweep than the reference; the
  optimised wings lie on the other side. In the table below, values in bold are outside
  the range of the designs with a Q3D result. The record cannot confirm the optimised
  wings; for them the models extrapolate.

<!-- results:coverage:start -->
|  | Recorded designs | Recorded designs with a Q3D result | Reference | Optimised, span ≤ 36 m | Optimised, span ≤ +20 % |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Span [m] | 27.2 to 39.5 | 27.2 to 33.9 | 33.9 | **36.0** | **40.7** |
| Aspect ratio | 5.9 to 9.4 | 5.9 to 9.4 | 9.4 | **10.6** | **12.6** |
| Sweep of the outer wing [°] | 21.2 to 31.6 | 25.1 to 31.6 | 25.1 | **18.8** | **17.0** |
| Root airfoil thickness [%] | 13.6 to 23.1 | 13.6 to 19.0 | 13.6 | 17.5 | 17.4 |
| Kink airfoil thickness [%] | 7.1 to 12.9 | 7.1 to 10.7 | 8.0 | **15.4** | **15.6** |
| Tip airfoil thickness [%] | 10.5 to 20.3 | 10.5 to 18.8 | 10.6 | **8.0** | **8.0** |
<!-- results:coverage:end -->

### What the numbers do not say

- **The saving is against a plain reference.** The reference wing has no twist and a thin
  kink airfoil, and under these models most of its outer wing flies beyond drag divergence.
  Against a production wing, which is already twisted and shaped, the gain should be
  expected to be much smaller.
- **Wave drag is the least certain part.** It comes from a critical-Mach-number rule
  applied to incompressible section pressures, with simple sweep theory; there is no shock,
  no shock-induced separation and no buffet limit in the model. The reference aircraft
  without any wave drag, nothing else changed, would already need 4.9 % less fuel. And the
  saving moves with the constant of Lock's law. With half and with twice the textbook
  value, calibrated and optimised again each time:

<!-- results:sensitivity:start -->
| Constant in Lock's law | Wave drag of the reference [counts] | Wing drag coefficient of the reference | Fuel of the optimum [kg] | vs reference | Wing area of the optimum [m²] |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 10 | 11 | 0.0229 | 21,854 | −11.2 % | 125.4 |
| 20 (used here) | 21 | 0.0240 | 21,376 | −13.1 % | 130.8 |
| 40 | 43 | 0.0261 | 20,311 | −17.5 % | 135.9 |
<!-- results:sensitivity:end -->

- **The wing mass of the reference.** This model puts the reference wing 7 % above EMWET
  and the typical recorded design 5 % below (see above). If that bias belongs to the
  reference and its neighbours and does not carry over to the optimised wings (the record
  cannot tell, as they lie outside it), the reference wing is 1,707 kg too heavy here.
  Taking that mass off the reference means every other design carries it instead: for the
  same designs, not optimised again, the saving would be 11.2 % instead of 13.1 % (9.3 %
  instead of 11.5 % inside the gate limit), and 9.3 % with the lower wave-drag constant as
  well.
- **The optimum sits on limits.** The thickness floor and the minimum tip chord are
  choices of this study; the bounds come from the assignment.

<!-- results:active:start -->
| Design | Variables at a bound | Constraints met exactly |
| :--- | :--- | :--- |
| Optimised, span ≤ 36 m | tip trailing-edge position (lower), span (upper), 4 of 36 airfoil coefficients | thickness floor of the tip airfoil at 18 of 18 stations, minimum tip chord |
| Optimised, span ≤ +20 % | tip trailing-edge position (lower), span (upper), 3 of 36 airfoil coefficients | thickness floor of the tip airfoil at 18 of 18 stations, minimum tip chord |
<!-- results:active:end -->

- **One cruise point, one load case.** Real wings are also sized by gusts, flutter, aileron
  effectiveness, low-speed stall and off-design cruise. Several of these penalise exactly
  what the optimiser likes: span, low sweep and thin tips. The wing is rigid in the
  aerodynamic analysis.
- **The section model is pushed.** NeuralFoil reports a confidence for every case it
  analyses. Its lowest value over the wing is 0.92 for the reference, 0.75 and 0.79 for the
  two optimised wings, and 0.71 for the wing with only the airfoils reshaped.
- **Wing tanks.** Under the box model the reference wing tanks hold 10.4 t of the 24.6 t
  of fuel; the rest is taken to sit in the centre section, which is why the tank constraint
  is written relative to the reference. The fuel mass itself is the assignment's figure.
- **Low-fidelity models throughout.** They are the right tool for exploring a design space
  in minutes, and the wrong tool for a final design.

## Reproduce it

Requires [uv](https://docs.astral.sh/uv/); no MATLAB, no proprietary tools.

```bash
make setup        # install the locked dependencies
make all          # fourteen optimisations, figures and README tables (about a quarter of an hour on 15 cores)
make ci           # lint, strict type check, tests, README check
make summary      # print the designs
```

<!-- results:summary:start -->
```text
$ uv run wing-mdo summary
                                   reference    span <= 36 m   span <= +20 %
fuel [kg]                             24,607          21,779          21,376
lift-to-drag ratio                     16.00           16.92           18.12
take-off mass [kg]                    89,000          81,822          84,107
wing mass [kg]                        15,492          11,142          13,830
span [m]                               33.90           36.00           40.68
wing area [m2]                         122.4           122.1           130.8
aspect ratio                            9.39           10.61           12.65
sweep, quarter chord [deg]              25.1            18.8            17.0
```
<!-- results:summary:end -->

The numbers quoted in this README are read from [`results/`](results), and the tests fail
if the text and the results drift apart. Running the experiments again on another machine can
move the last digits, because the path of the optimiser is sensitive to rounding; the
README test then names the sentences to update. The tests also re-analyse the stored
optima, which must still be a consistent aircraft that meets all constraints, and they
check the building blocks against known answers: a textbook swept wing for the lifting
line, AeroSandbox for the critical Mach number, beam theory for the internal loads.

```text
src/wingmdo/
  design.py       the 46 design variables, bounds, reference wing, planform
  airfoil.py      CST airfoils: shape, thickness, thin-airfoil integrals
  vlm.py          lifting-line model: lift distribution, induced drag
  aero.py         section drag with NeuralFoil, wave drag, pull-up loads
  structure.py    wing-box sizing and wing mass, tank volume
  problem.py      coupling of the disciplines, calibration, constraints
  optimize.py     the IDF and MDF architectures
  experiments.py  the studies behind this README -> results/*.json
  figures.py      the figures, drawn from results/
  report.py       the tables of this README, written from results/
reference/        recorded evaluations of the original tools
results/          output of the experiments
tests/            tests of every module, of the stored results and of this README
```

## Background

The project began as an assignment of the multidisciplinary design optimisation course at
TU Delft, where it was written in MATLAB around the university's Q3D and EMWET tools. This
repository is a re-implementation in Python on openly available models, so that it runs
anywhere without licences.

## References

- B. M. Kulfan, "Universal parametric geometry representation method", *Journal of Aircraft* 45(1), 2008. The CST airfoil parametrisation.
- J. Weissinger, "The lift distribution of swept-back wings", NACA TM 1120, 1947. The L-method.
- J. J. Bertin and M. L. Smith, *Aerodynamics for Engineers*. The swept-wing example used as a test of the lifting line.
- P. Sharpe and R. J. Hansman, "NeuralFoil: an airfoil aerodynamics analysis tool using physics-informed machine learning", arXiv:2503.16323, 2025. The section drag model.
- P. Sharpe, "AeroSandbox: a differentiable framework for aircraft design optimization", MIT, 2021, and the AeroSandbox library, version 4.2. The fit of the critical Mach number is taken from the library.
- W. H. Mason, "Analytic models for technology integration in aircraft design", AIAA 90-3262, 1990. Lock's fourth-power law with the constant 20, and drag divergence.
- A. Elham, G. La Rocca and M. J. L. van Tooren, "Development and implementation of an advanced, design-sensitive method for wing weight estimation", *Aerospace Science and Technology* 29(1), 2013. EMWET and its box-to-wing regression.
- J. Mariens, A. Elham and M. J. L. van Tooren, "Quasi-three-dimensional aerodynamic solver for multidisciplinary design optimization of lifting surfaces", *Journal of Aircraft* 51(2), 2014. Q3D.
- J. R. R. A. Martins and A. B. Lambe, "Multidisciplinary design optimization: a survey of architectures", *AIAA Journal* 51(9), 2013. IDF and MDF.
- D. Kraft, "A software package for sequential quadratic programming", DFVLR-FB 88-28, 1988. SLSQP.

## License

MIT, see [`LICENSE`](LICENSE).
