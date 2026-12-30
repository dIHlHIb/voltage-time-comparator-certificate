# Bounding two threshold times

[Statement, circuit and replay](README.md) · [Source and licenses](ORIGIN.md)

## 1. Events and a legal failure

Use V, mA, fC, fF and ps, so 1 mA × 1 ps = 1 fC. Name the higher applied input A before adding any shifts. Write x = 1 − V_A and y = 1 − V_B. Both start independently in [0, 0.01]. Each trip **drop** is 1 minus the detector voltage. Trip drops thus independently fill [0.48, 0.52].

For sufficiency use a virtual late A event at x = 0.52 and a virtual early B event at y = 0.48. The detectors do not change the dynamics. If x reaches 0.52 by 30 ps with y strictly below 0.48 through another 2 ps, every actual A event is at least as early and every B event at least as late as needed. If the physical contract ends sooner, apply this argument to the mathematical continuation with held inputs. Exchanging the entire branches including their parameters proves the other polarity.

For failure fix the mean to 750 mV and the difference to 227.83 mV.

| Parameter | A | B |
|---|---:|---:|
| Applied input, mV | 863.915 | 636.085 |
| Physical n gate shift, mV | −30 | +30 |
| Shifted n gate, mV | 833.915 | 666.085 |
| Physical p gate shift, mV | −30 | +30 |
| Normalized p gate, mV | +30 | −30 |
| Grounded load, fF | 10.5 | 9.5 |
| Initial drain, V | 1.00 | 0.99 |
| Trip voltage, V | 0.48 | 0.52 |

All entries are allowed simultaneously. These actual and virtual events agree. Either B fires at or before A, or it fires within 2 × 24998/25000 = 1.99984 ps of A. Neither meets the strict lead requirement. The certificate need not decide which occurs.

A sufficient setting D requires success for **all** d in [D, 300] mV. Every D ≤ 227.83 mV includes this failure. The result does not claim that each individual difference below 227.83 mV fails, that a worst corner is known, or that an infimum is attained.

### A separate engineering check on launch

Suppose the n inputs are already held during reset, and the nominal reset gates are driven to 0 V. At DC all capacitances carry zero current. For the 227.9–300 mV guarantee, the higher n gate spans [0.68395, 0.930] V after shifts. The normalized p gate spans [0.97, 1.03] V. For A in the specified launch range the normalized n and p drains span [0.99, 1] V and [0, 0.01] V. [reset_test.cpp](reset_test.cpp) encloses these domains with 6,140 forward boxes using the same device guards. The lower n current exceeds 0.66984 mA and the upper p current is below 0.02518 mA. The net draw exceeds 0.644 mA. No static equilibrium of that reset configuration has A in the required interval. This check does not exclude transient or sequenced launches and supplies no premise for the timing theorem.

## 2. Device and charge conventions

Take the formulas in [device.h](device/device.h) and [law.hpp](device/law.hpp) as the real comparison law. Geometry uses drawn width 1 µm and length 45 nm, drain and source areas 1.0 and 1.1 × 10⁻¹³ m² and perimeters 1.3 and 1.2 µm. Use the original decimals selected by [card.cpp](device/card.cpp), with ordinary real powers, square roots, exponentials, logarithms, arctangent and π. The selected-value digest is `e1a3fde4d8cf5cb7`. The full card hash is mandatory too. Other switches in a simulator's interpretation of the card do not define this law.

For the scalar interpretation, ignore outward padding and intersections that only tighten an enclosure. A jet's value and center are evaluations of the same expression at the argument and at the center. Its partial derivatives are computed separately. The scalar value of `un` is its second argument. Use the positive part for `pos`, the quadratic junction law at nonpositive drain voltage and the power law above zero. The two drive, overlap and excess-voltage formulas are algebraic alternatives. In particular excess voltage is d − ds in the device code.

For clarity, with tiny = 1.713908431 × 10⁻¹⁵ and large = 5.834617425 × 10¹⁴,

* `clipExp` is exp on [−34, 34], tiny below and large above. The soft logarithm uses its linear branch when its scaled argument exceeds 34.
* Replace the channel-length modulation log term by log(1 + large/va)/large for excess ≤ 10⁻¹⁰. Else use log(1 + clm × excess/va)/clm. The smooth core and interval correction together enclose that choice.
* A tail with positive argument H uses its specified floor for excess < H/34 and exp(−H/excess) otherwise. The field leakage term is zero at nonpositive field or junction. Its exponential factor is 3.720075976 × 10⁻⁴⁴ for positive field below bgidl/100 and exp(−bgidl/field) otherwise.
* Use the forward branch for normalized drain at or above source. For current at a scalar switch use the branch as specified. The bounds also cover both choices where the implementation takes a hull across a cutoff. No extra SRAM storage-voltage error or injected current is part of this contract.

Normalize voltages relative to the body and multiply by +1 for nMOS or −1 for pMOS. Apply each gate shift **before** normalization. Multiply the physical terminal currents and charges back by the same sign. The sources are fixed at their own body rails. At drop s, n gate g and physical p offset e, the normalized (drain, gate, source) arguments are (1−s, g, 0) and (s, −e, 0). Use terminal 0 in the code. Let I and Q below denote normalized drain current and charge, including the current remainder, overlap and junction terms.

```text
i(s) = I_n(1−s) − I_p(s)
a(s) = C + 1 + ∂D Q_n(1−s) + ∂D Q_p(s)
Q_A  = C_A(1−x) + Q_nA(1−x) − Q_pA(x) + y − x
Q_B  = C_B(1−y) + Q_nB(1−y) − Q_pB(y) + x − y
```

Gates are fixed and suppressed in these functions. Both p charge derivatives **add** after differentiation. The link contributes one fF to each diagonal and −1 to each off-diagonal in the drop equations. For u = i_A(x), v = i_B(y), a = a_A(x), b = a_B(y), the laws Q_A′ = −u and Q_B′ = −v give

```text
a x′ − y′ = u                   b y′ − x′ = v
x′ = (b u + v)/(ab − 1)         y′ = (a v + u)/(ab − 1)
dy/dx = (a v + u)/(b u + v).
```

## 3. Domain, regularity and existence

The main domain is [0, 0.80] × [0, 0.48] in drops. The n drains span [0.20, 1] and [0.52, 1] respectively. Normalized p drains are the drops. Every main box is in the forward half-space including equality. The reset table spans [0, 0.80] for either branch. Gate ranges appear below. These are **fresh device evaluations**. No stored SRAM operating region or line bound is extrapolated.

The checker requires u,v > 0 and a,b > 1 on the respective full domains for each case. Its separate `rail` check covers drops [−10⁻⁶, 0] on either node with the other anywhere in its range. The n drain then runs from 1 to 1.000001 and the normalized p drain from −0.000001 to 0. The latter uses **reverse** mode with a center in that half-space. The charge partitions match at equality. The 570 extra boxes cover all effective gate values using 1 mV intervals. Since each coefficient depends on only its own drop, the individual sign checks combine even when just one node is at the rail. This excludes an immediate escape above supply from an endpoint start.

In detail, take continuous voltages with absolutely continuous total charges satisfying the balances almost everywhere. At fixed gates the drain charges are continuous, piecewise smooth and Lipschitz here. The positive diagonal slack has a uniform lower bound δ over the finite cover. Between two states, select a coordinate of largest absolute change. Integrating its own diagonal along that coordinate and subtracting the other coordinate's possible change gives at least δ times the maximum change in magnitude in the corresponding total charge. Thus the charge map has a Lipschitz inverse on its image. The voltages are absolutely continuous too. The chain rule gives the displayed equations almost everywhere, including on any constant level set where the corresponding derivative vanishes almost everywhere.

The determinant is uniformly positive. Both velocities are bounded above and away from zero. A first departure through a negative drop would contradict integration of the positive velocity in the extra interval. Until a stopping event the reference x has a Lipschitz inverse as a time coordinate.

Existence matters for the failure. For fixed parameters, extend each bounded measurable scalar function u,a,v,b by constant endpoint values outside its own drop range. Smooth each with nonnegative approximate identities of unit integral. Their individual upper and lower bounds persist. The smooth velocity systems have solutions on a common finite horizon with common speed bounds 0 < m₀ ≤ x′, y′ ≤ M₀. Take a uniformly convergent subsequence by compactness. The limiting paths have the same two-sided increment bounds.

For any of these coordinate paths s and any integrable error f on a common compact voltage range K, monotone substitution gives ∫|f(s(t))| dt ≤ ∫_K |f| / m₀. First remove the smoothing error by local L¹ convergence. Next approximate the unsmoothed coefficient in voltage L¹ by a continuous function. Uniform path convergence handles that function and substitution bounds both errors. This proves time L¹ convergence of each composed coefficient. The velocity formulas are Lipschitz on the compact coefficient box, so the integral equations pass to the limit. Stop at the relevant event. The same construction restarts at an interior limit of a solution and permits continuation. The use of endpoint extensions in this argument carries no circuit claim outside the checked domain. Uniqueness is unnecessary.

## 4. Which parameter combinations are covered

For success d is 0.2279–0.300 V. Let g_A = m + d/2 + e_nA and g_B = m − d/2 + e_nB. Taking the extreme means, differences and offsets and subtracting the two gate equations gives

```text
0.68395 ≤ g_A ≤ 0.930         0.420 ≤ g_B ≤ 0.66605
g_B + 0.1679 ≤ g_A.
```

A band [l, r] for g_A covers g_B from 0.420 to min(0.66605, r − 0.1679). This can include impossible pairs, which only enlarges the test. Dropping the shared-mean constraint altogether admits (0.684, 0.666), with a simulated lead near −1.35 ps at the other adverse settings. That artificial pair has only 18 mV separation.

The 79 bands partition the full A gate range. Within each, the program checks that B strips abut all the way to 420000 µV. It splits A load as needed, giving 140 gate/load cases. The unsplit B diagonal includes [10.5, 11.5] fF before device terms. Both normalized p gates range over [−30, 30] mV independently. Reusing the same universal reset table imposes no equality on their values. Starts and thresholds are covered by the comparison, without any probability model. The witness instead uses singleton gates and loads. The B load including the link is then 10.5 fF.

Closed boxes share edges. To select a band in Lean, take ceilings of gate coordinates in µV and A load in millionths of a fF. A real above an integer left edge has ceiling above that edge. An upper bound by an integer survives taking ceilings. The separation also survives because 167900 is an integer. Except at the global minimum the right edge belongs to the preceding cell. The executable checks the complete B cover, while Lean checks the required upper endpoint for each band.

## 5. Local comparison and time

Each device strip covers a gate interval and contiguous closed drop cells. `Strip::get` takes the hull of enough whole cells to enclose the requested interval. At an exact grid edge either adjacent closed cell suffices. The program also handles a shorter last cell and cells straddling the virtual event. It takes separate hulls for [0, 0.52] and [0.52, 0.80].

For fixed positive coefficients the partial derivative signs are

| Rate | u | v | a | b |
|---|---|---|---|---|
| dy/dx | − | + | + | − |
| y′ | + | + | − | − |

For the ratio, differentiating in u gives v(1−ab)/(bu+v)², and in v gives u(ab−1)/(bu+v)². For y′ the two diagonal derivatives have numerators −v−bu and −a(av+u) over (ab−1)². This justifies using the separate endpoints in `slope` and then taking the extremum over B strips. It requires no monotonicity in transistor inputs. The code encloses x′ as (u + v/b)/(a − 1/b) by interval arithmetic.

**Clock and chart.** A lower x′ bound on the first interval yields 0.52 divided by that bound as a deadline for the earlier virtual event. The largest rounded deadline is 13.929857472107 ps. If A is first, x starts the time phase at exactly 0.52. The program checks 0.52 + 2 sup x′ < 0.80 on the second interval until B fires. A first exit through 0.80 during that time is therefore impossible.

**Upper rule.** Begin with F = 0.01 V. For an x step of width h and an upper barrier F, enclose the slope on that x strip and F ≤ y ≤ G, with G capped at 0.48. If the rounded upper increment gives F′ > G, enlarge the guess and recompute. Require F′ ≤ G and F′ < 0.48. Starting below F, a path that goes higher must touch F. Integrating the slope bound from contact up to any first arrival at F′ shows that reaching F′ requires at least the full step. This also treats equality G = F′. A step skipped because x started farther ahead can retain its initial y observation. A partially used step consumes at most the full increment. Thus the trace cannot reach B first.

**Time phase.** Repeat the upper rule with y′ over steps of 2/N ps. For a current x enclosure [L, H], bound the whole step by [L, H + (2/N) sup x′] with the global post-event speed. Recompute the local x′ on that strip and advance the two endpoints by interval arithmetic. For upper comparisons use the entire y range when bounding x′, since a trace may be far below its upper barrier. After N steps y is strictly below 0.48. This proves the strict aperture condition even if B never fires within the modeled window.

**Lower rule.** Start the witness exactly at (0, 0.01). Use a lower rate and round the increment downward. If the trace already exceeds the target, monotonicity suffices. Otherwise until the target is reached y stays between F and the proposed target, truncated at 0.48. The lower rate forces arrival within the step. In the time phase the x′ bound may use y from the previous lower barrier to 0.48, since the path is above that barrier until stopped. Only one B gate strip is used for this witness. An earlier B hit is counted as saturated throughout the remaining steps.

## 6. What the programs and Lean establish

[cert.cpp](cert.cpp) recomputes the enclosures. It uses the intersection of the natural interval for the smooth channel core and its centered first-order enclosure, adding the **whole** drain remainder afterward. The derivative of the drain charge comes from the interval jet. The center and box remain in the selected convex half-space. Clipping and domain guards are active. Any retry must cover both halves. No main-domain retries occurred. The success and failure runs used 1,019,969 and 288,000 main device evaluations respectively.

The implementation assumes IEEE binary64 round-to-nearest with gradual underflow, correctly rounded basic operations and square root, accurate decimal conversion and no reassociation, contraction or excess precision. The build uses `-fno-fast-math -ffp-contract=off`. Endpoints are stepped outward. [replay.py](replay.py) checks the card decimals, intervals for π and ln 2, and the exp, log and atan series remainders with rational arithmetic. These checks leave the hardware, compiler, formula transcription and enclosure implementation trusted.

Each temporary ledger has B headers giving A gate endpoints, upper B gate, A load endpoints, deadline, both counts and the middle and stopped terminal fronts. Each step records position, width, rate, increment and the enclosing x strip. Gate and x units are µV. Fronts are in pV, deadlines in 10⁻¹² ps, and rates scaled by 10¹². If R is the directed integer rate, the increment is the directed integer quotient of R times width in µV by 10⁶ in phase one, or 2R by N in phase two. The second phase stores step index and N in place of position and width. The products fit signed 64-bit arithmetic. [audit.py](audit.py) checks the products and directed quotients in Python integers, ordering, coverage, continuity of successive time strips, sums and stopping tests. It does not independently bound the derivatives or speeds.

**Saturation matters.** Use the full arithmetic front in each Lean step. On the last lower step 479997538105 + 3432998 = 480000971103 pV. The stopped observation and the header use 480000000000 pV. Clipping the arithmetic front would discard 971103 pV and break the one-pV rounding allowance. The lower relation explicitly permits a saturated observation even when the front is higher.

For an actual trace round each observation upward on success and downward on failure. The upper relation means the rounded observation is at most its front. The lower relation means it is at least its front or has saturated. Integer fronts make the corresponding real contact arguments apply. If B fires first, take the clock at that earlier event and hold its saturated observation thereafter. A true upper premise cannot produce saturation because its local upper targets are strictly below goal. In the lower case saturation preserves the relation without further physical steps.

For denominator D and numerator k each raw increment obeys the bound in `bill` with one pV allowed. Summing over n steps costs at most n pV. The audit sets the intermediate budget `cut` to the computed middle front plus n for success or minus n for failure. It substitutes the two numerator sums and counts into [Race.lean](Race.lean). Lean checks coverage, phase inequalities, the exact witness time fraction and transport of local implications by induction. Its [concrete theorems](Checked.lean) assume `Evidence` for the selected case. This requires the time bound, initial relation and two chains with those sums, local implications and rounding bounds. The derivation from real inputs, calculus, device enclosures and instantiation of those chains from the rows remain outside the kernel. The one-number rejection test exercises coverage. It cannot detect every plausible error in a supplied rate.

There are 1,520,149 success steps and 76,998 failure steps. The smallest upper barrier slack is 559236 pV, a numerical enclosure margin with no added noise interpretation. The main ledgers total 72,352,229 bytes. The hashes check reproducibility relative to the distributed copy.

## 7. Numerical searches and limits

[search.cpp](search.cpp) uses seed 122430, 4,096 uniform draws, 1,024 endpoint combinations at three means and a mean scan for the leading combination. It screens by interpolation, RK4 and bisection and refines by direct integration in x then y. [charge.cpp](charge.cpp) uses the same terminal law with implicit trapezoidal charge balance, bypassing charge derivatives. At 0.0125 ps steps it estimates 227.84160015 mV by interpolation. The direct integration gives 227.84159733 mV. Neither asserts a global numerical optimum.

[probe.cpp](probe.cpp) uses a separate [fixed-source drain implementation](scalar.hpp), floating-point elementary functions, five-point charge differences and a third-order Bogacki–Shampine time integrator with cubic event interpolation. It shares the extracted card values and intended model. [spot.cpp](spot.cpp) compares 8,192 points to the interval implementation as a regression check. The probe ranks trials by B voltage above its trip at A + 2 ps, screening on a 2.5 mV table with a 0.125 ps step. Seed 735102 gives 20,480 endpoint trials at five means and four differences, 32,768 random trials, 9,312 population and evolution trials and 16,384 local perturbations. Repeated points can occur. All 78,944 trials have d ≥ 227.900001 mV and d ≤ 300 mV. No trial flagged. The 48 best distinct candidates are recomputed without tables. At 227.900001 mV the smallest observed margin case gives about 2.00132004 ps lead. Varying d at those fixed parameters puts a numerical crossing between 227.841597 and 227.841598 mV.

The percentage is 100 × (227.9 − 227.84159733)/227.84159733 ≈ 0.025633%. It is a comparison to a simulation. The rigorous bracket alone gives at most 100 × 0.07/227.83 ≈ 0.030725% relative to the infimum.

## 8. Relation to earlier work

* [Yang et al., 2011, Figs. 1–2 and prototype](https://www.jos.ac.cn/fileBDTXB/oldPDF/10072102.pdf) report a fabricated SAR ADC with two precharged paths and edge comparison. Their circuit includes switching, current control and offset correction. [Rout et al., §III-A](https://bioelectronics.tudelft.nl/~wout/documents/APCCAS2019_Rout.pdf) discuss separate converters and phase-detector setup and hold sensitivity. These support the operating principle. They do not validate this sizing, 1 fF coupling or the 2 ps assumption.
* [Prajna, Jadbabaie and Pappas](https://web.mit.edu/~jadbabai/www/papers/TAC05-Barrier.pdf) establish the broader barrier approach. [Yan, Greenstreet and Eisinger](https://www.researchgate.net/publication/221004281_Formal_Verification_of_an_Arbiter_Circuit) bound nonlinear arbiter trajectories and treat metastability. [Song, Yu and DinakarRao](https://mason.gmu.edu/~spudukot/Files/TCAD14.pdf) use reachability for SRAM under variation. [A time-domain ADC verification study](https://www.eda-solutions.com/app/uploads/2022/05/Whitepaper-Solido-variation-aware-verification.pdf) targets comparator-latch offset statistics with corner and Monte Carlo simulations.

A scoped search found no matching two-sided continuous mismatch certificate for this coupled voltage-to-time front end. There is no priority claim. The method needs a strictly advancing coordinate, an inexpensive bound on the remaining state and enough input correlation to preserve the lead. Extra dynamic nodes, changing gate drives or reversal could require a different proof. The number of dense cells multiplies with each extra subdivided dimension.
