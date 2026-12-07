Problem 1: Composite newton cotes

(i) Validation, n = 64

| Integral | Exact | Trapezoid | Trapezoid error | Simpson | Simpson error |

| I1  | 2               | 1.999598388640 | 4.016e-04 | 2.000000064530 | 6.453e-08 |
| I2  | 0.746824132812 | 0.746809163638 | 1.497e-05 | 0.746824133300 | 4.872e-10 |
| I3  |  0.666666666667   | 0.666270811379 | 3.959e-04 | 0.666508103078 | 1.586e-04 |

(ii) Order of convergence

Errors for n = 2, 4, ..., 1024 are plotted against h on axes in convergence.png.

| Integral | p (trapezoid) | p (Simpson) |

| I1 | 2.00 | 4.02 |
| I2 | 2.00 | 3.99 |
| I3 | 1.48 | 1.50 |

error formulas are

- E_trap = −(b−a)/12 · h^2 · f″(mew)
- E_simpson = −(b−a)/180 · h^2 · f⁽4⁾(mew)

For I1 and I2, f is smooth, so f″ and f⁽⁴⁾ are bounded on [a, b] and the rules show their theoretical orders of 2 and 4.

For I3, f(x) = root(x) has f″(x) = −1/4 x^(−3/2) and f⁽⁴⁾(x) = x^(−7/2). Both blow up at x = 0. The assumption that f is sufficiently differentiable with bounded derivatives on the whole interval fails.
(iii) Exactness

With n = 2 on [0, 2],h = 1.

| Function | Simpson | Exact | Error |

| x^3 | 4.000000000000 | 4 | 0 |
| x^4 | 6.666666666667 | 6.4 | 2.667e-01 |

In simpsons rule we approximate by integrating a quadratic, so you would expect it to be exact only up to degree 2. But it is also exact for cubics because of symmetry.
the error from the x³ part of the function is positive on one side of the midpoint and negative on the other, so the two cancel out.

AI Usage Declaration problem 1
model used: gemini 4 hydrogen
for: help in CountedFunction wrapper class, generating docstrings for all functions and the if main block
test cases. 30%

Design Decisions

Detecting runs of equal spacing in simpson_data

I compute all subinterval widths,  run starts at one subinterval and keeps growing while the next subinterval has the same width as the first one. Each run is then integrated on its own. If a run has an even number of panels then simpson's rule is used on all of it. If it has an odd number then simpson's rule is used on all except the last subinterval, trapezoidal rule is used on the last remaining subinterval.

Counting function evaluations

CountedFunction wraps the integrand and on every call adds the number of input points to a counter. Both rules call f once on the whole array of nodes, so each uses n + 1 evaluations

# Application A: The Pendulum Clock

## 1. Setup

The exact period of a pendulum is

T = 4·√(L/g)·K(k), with k = sin(θ₀/2) and K(k) = ∫₀^(π/2) dφ / √(1 − k²·sin²φ).

The small-angle formula gives T₀ = 2π·√(L/g) ≈ 2.000 s (L = 0.994 m, g = 9.81 m/s²). For small k, K ≈ π/2, so

T/T₀ = 2K(k)/π,

which is always greater than 1. The real pendulum is slower than the formula predicts, so the clock loses time.

## 2. Part (a): T/T₀ for different amplitudes

using composite Simpson's rule, starting at n = 2 and doubling n until two successive results differ by less than 10⁻¹⁰.

| θ₀ (°) | Final n | T/T₀ | % by which T exceeds T₀ |
| --- | --- | --- | --- |
| 5 | 8 | 1.0004762 | 0.048 |
| 10 | 8 | 1.0019072 | 0.191 |
| 20 | 16 | 1.0076690 | 0.767 |
| 30 | 16 | 1.0174088 | 1.741 |
| 45 | 16 | 1.0399733 | 3.997 |
| 60 | 32 | 1.0731820 | 7.318 |
| 90 | 32 | 1.1803406 | 18.034 |
| 120 | 64 | 1.3728805 | 37.288 |
| 150 | 128 | 1.7622037 | 76.220 |
| 170 | 256 | 2.4393627 | 143.936 |
| 179 | 4096 | 3.9010652 | 290.107 |

![Percentage by which T exceeds T0](part_A_a.png)

The excess grows slowly at small amplitudes and very quickly near 180°. We can see that before 25°,
the percentage is mostly less than 1%, but afterwards it shoots up to be more than 100% near 180°.

The integrand is f(φ) = 1/√(1 − k²·sin²φ). At φ = π/2 its value is 1/cos(θ₀/2), which becomes large as θ₀ approaches 180°. The integrand then has a tall, narrow peak that Simpson's rule needs many panels to resolve. At small amplitudes the integrand is almost constant, so a few intervals are enough.

## 3. Part (b): Time lost per day

Time lost per day = 86400 × (1 − T₀/T).

| Amplitude | Lost per day | Lost per week |
| --- | --- | --- |
| 10° | 164.5 s | 1151 s (19.2 min) |
| 4° | 26.3 s | 184 s (3.1 min) |

At 10° the customer would certainly notice, since the clock is almost 20 minutes slow after a week. At 4° the loss is about 3 minutes a week. This is small, but anyone who compares the clock with a reference would still notice it. A tiny relative error (0.19% at 10°) becomes a large absolute error because it repeats on every swing.

## 4. Part (c): Amplitude where the small-angle formula is 1% wrong

We know that
T = T0 + error
error = T-T0
(T-T0)/T0 = 0.01
T = 1.01T0
T/T0 = 1.01
so T(θ)/T₀ − 1.01 = 0.
Using bisection on [0.01°, 179°] with tolerance 0.01°. It took 15 iterations, and the final bracket was [22.810°, 22.821°].

**Result: θ₀ ≈ 22.82°.**

This agrees with the estimate T/T₀ − 1 ≈ θ₀²/16 = 0.01, which gives θ₀ ≈ 0.4 rad ≈ 22.9°. This amplitude is a threshold, not the most accurate angle: the formula gets better as θ₀ gets smaller.
It also agrees with the plot in part a, as we can see the error becoming 1% close to 25.

**Why the integration error must be much smaller than the bisection tolerance.** Bisection only uses the sign of g(θ) = T/T₀ − 1.01 at the midpoint. Near the root g is small, so a quadrature error larger than |g| can flip the sign. Bisection then keeps the wrong half of the bracket and cannot undo this later.

The quadrature error ε shifts the computed root by about ε/|g′|, where g′ ≈ 9×10⁻⁴ per degree near the root. This shift must be much smaller than 0.01°, so that bisection's own tolerance is the main source of error. A 0.01° tolerance corresponds to a function value of about 9×10⁻⁶. The integrator converges to 10⁻¹⁰, far below this, so the quadrature error does not affect the result.

## 5. Part (d): The 179° case

### Relative errors at n = 16

The reference value K ≈ 6.1278 comes from `scipy.integrate.quad`.

| Rule | Relative error at n = 16 |
| --- | --- |
| Trapezoid | 0.503 |
| Simpson | 0.235 |

### Evaluations needed for relative error below 10⁻⁶

n was doubled from 16 until the relative error was below 10⁻⁶.

| Rule | Final n | Final relative error | Total evaluations |
| --- | --- | --- | --- |
| Trapezoid | 512 | 1.7×10⁻⁹ | 1014 |
| Simpson | 1024 | 5.5×10⁻¹⁰ | 2039 |

This shows a 2:1 ratio, or that trapezoid in this case is almost twice as fast as simpson for this case.

![Integrand for 179° and 10°](part_A_d.png)

![Integrand near φ = π/2](part_A_d_zoomed.png)

### Why 179° is harder than 10°

As observed in the graph, at 10° the graph is almost flat, so its easier to compute there than at 179°, which peaks at pi/2 but in a very small interval, so to capture it accurately we need a small h.

### Why the trapezoidal rule needs fewer evaluations than Simpson's

The derivative is

f′(φ) = k²·sin φ·cos φ·(1 − k²·sin²φ)^(−3/2),

so f′(0) = 0 and f′(π/2) = 0.

Summing the single-panel trapezoid errors (which involve f″) over all panels gives a leading error term proportional to h²·[f′(b) − f′(a)]. Both derivatives are zero, so this term cancels (in theory). The trapezoid error is not exactly zero, but it falls much faster than the usual factor of 4 per doubling.

Simpson's rule is (4T(h) − T(2h))/3, which is built to cancel the h² term of the trapezoid error. That term is already zero here, so Simpson gains nothing. Its error is dominated by the coarser trapezoid sum T(2h). It therefore behaves like a trapezoid rule with half the points and needs about twice as many evaluations.

## 6. Design Decisions

- **Convergence in Part (d):** For the exact value reference, `scipy.integrate.quad` was used and doubling n stopped when the relative error was below 10⁻⁶.
- **Counting evaluations:** The integrand is wrapped in a `CountedFunction` that increments a counter on every call. One wrapper is shared across all doublings for a rule, so the counts are cumulative.

## 7. Limitations

- The stopping rule in Part (a) uses the difference between successive estimates, which can be fooled on a coarse grid (seen at 179°).
- Old function values are not reused when n doubles, so more evaluations are made than necessary.
- A fixed uniform grid wastes points where the integrand is flat. An adaptive method would handle the sharp peak near 180° better.
- Part (d) needs a reference value from `quad`, which is not available when the true answer is unknown.
- In Part (c), the accuracy is limited by the bisection tolerance (0.01°).

AI Usage:
Asked it to explain the Q and formulas for understanding what they represent
Made the verbose output strings
Helped find the exact value (suggested using scipy.integrate.quad)
Helped with matplotlib code syntax
Helped write docstrings and report
estimated usage: 15%

# Application B: Measuring a Patient's Heart (Cardiology)

## 1. Method Selection

Because the arterial dye concentration $c(t)$ is given only as discrete sensor readings on a **piecewise-uniform** grid ($h = 1\text{ s}$ on $[0, 12]\text{ s}$ and $h = 2\text{ s}$ on $[12, 24]\text{ s}$), we must use the tabulated-data integrators `simpson_data` and `trapezoid_data`.

- **`simpson_data` (primary choice):** Both uniform-spacing stretches happen to have an even number of panels (12 panels on $[0, 12]$ and 6 panels on $[12, 24]$), so `simpson_data` applies fourth-order composite Simpson's rule across the entire domain with zero leftover trapezoidal panels, which captures the smooth washout curve more accurately.
- **`trapezoid_data` (cross-check):** Because the concentration jumps sharply from $0.00$ to $2.42\text{ mg/L}$ between $t = 2\text{ s}$ and $t = 3\text{ s}$ and sensor values are rounded to $0.01\text{ mg/L}$, the second-order trapezoidal rule provides a robust, non-oscillatory comparison.

## 2. Part (a): Integral, Cardiac Output, and Detected Runs

Using $D = 5.0\text{ mg}$ and $\text{CO} = \frac{60 D}{\int_0^{24} c(t)\,dt}$:

| Method | $\int_0^{24} c(t)\,dt$ ($\text{mg}\cdot\text{s/L}$) | Cardiac Output $\text{CO}$ ($\text{L/min}$) |
| --- | --- | --- |
| `trapezoid_data` | $49.5150$ | $6.0588$ |
| `simpson_data` | $49.4300$ | $6.0692$ |

Runs detected by `simpson_data`:

- **Run 1:** $t \in [0.0, 12.0]\text{ s}$, step size $h = 1.0\text{ s}$, $n_{\text{panels}} = 12$ (even — full composite Simpson)
- **Run 2:** $t \in [12.0, 24.0]\text{ s}$, step size $h = 2.0\text{ s}$, $n_{\text{panels}} = 6$ (even — full composite Simpson)
- **Leftover trapezoidal panels:** $0$

Both estimates ($\approx 6.06\text{–}6.07\text{ L/min}$) sit comfortably within the normal adult cardiac output range of $4\text{–}8\text{ L/min}$.

## 3. Part (b): Effect of Assuming Uniform 1 s Spacing

If a junior programmer ignores the change in sampling rate after $t = 12\text{ s}$ and treats all 19 readings as uniformly spaced $1\text{ s}$ apart ($t = 0, 1, \dots, 18\text{ s}$), the tail from $12\text{ s}$ to $24\text{ s}$ is compressed to half its true duration:

| Method | Wrong Integral ($\text{mg}\cdot\text{s/L}$) | Wrong $\text{CO}$ ($\text{L/min}$) | Percentage Error vs. Correct Rule |
| --- | --- | --- | --- |
| `trapezoid_data` | $47.8600$ | $6.2683$ | $+3.46\%$ |
| `simpson_data` | $47.8667$ | $6.2674$ | $+3.27\%$ |

**Could this change a clinical decision?**

- **For this patient:** Probably not, because both $\approx 6.06\text{ L/min}$ and $\approx 6.27\text{ L/min}$ lie well inside the normal $4\text{–}8\text{ L/min}$ range.
- **In general:** Yes, it **could**. For a borderline patient near $4\text{ L/min}$, or a patient with low cardiac output where dye clears slowly and a much larger fraction of the total area resides in the $t > 12\text{ s}$ tail, halving the tail panel widths would severely underestimate $\int c(t)\,dt$ and inflate $\text{CO}$ by far more than $3.5\%$. That could push a dangerously low reading into the normal range and mask heart failure.

## 4. Part (c): Why `composite_simpson` Cannot Be Applied Directly (and Why Spacing Cannot Be Halved)

- **Why `composite_simpson(f, a, b, n)` fails here:** `composite_simpson` expects a callable Python function $f(t)$ that it can evaluate at any uniform grid $t_j = a + jh$ over $[0, 24]$. In this problem we have no formula for $c(t)$—only 19 fixed arterial measurements whose spacing changes from $1\text{ s}$ to $2\text{ s}$ at $t = 12\text{ s}$. Applying `composite_simpson` would require passing a uniform $n$, which either misses the measured nodes or misrepresents the $2\text{ s}$ tail. `simpson_data` solves this by automatically splitting the table into runs of equal spacing.
- **Can we halve the spacing to improve accuracy?** No. Unlike Problem 1, where $f(x)$ could be evaluated at arbitrarily fine $h$, the clinical data has already been recorded. Intermediate concentrations (e.g., at $t = 13, 15, \dots\text{ s}$) do not exist in the dataset; interpolating between existing points only reproduces an algebraic approximation of the same points without adding real physiological information. Reducing $h$ would require repeating the experiment with a higher sensor sampling rate.

## 5. Part (d): Rounding Error Bound and Comparison of Rules

Each concentration reading $c_i$ is rounded to $0.01\text{ mg/L}$, so its rounding error satisfies $|\delta c_i| \le 0.005\text{ mg/L}$.

Both `trapezoid_data` and `simpson_data` (over runs with even panel counts) compute linear combinations $I = \sum_{i} w_i c_i$ whose quadrature weights $w_i$ are all strictly positive and sum to the total interval length $b - a = 24\text{ s}$. Therefore, the worst-case rounding error in the integral is bounded by:
$$|\delta I| \le \sum_i |w_i|\,|\delta c_i| \le 0.005 \sum_i w_i = 0.005 \times 24 = 0.12\ \text{mg}\cdot\text{s/L}.$$
*(Even if the four exact-zero readings at $t = 0, 1, 2, 24\text{ s}$ are treated as unrounded, the bound remains $0.1025\ \text{mg}\cdot\text{s/L}$ for trapezoid and $0.1050\ \text{mg}\cdot\text{s/L}$ for Simpson.)*

Propagating $|\delta I| \le 0.12\ \text{mg}\cdot\text{s/L}$ into cardiac output gives:
$$\Delta \text{CO} \approx \frac{60 D}{I^2}\,|\delta I| \approx \frac{300}{49.43^2}(0.12) \approx \pm 0.0147\ \text{L/min}$$
(corresponding to the interval $[6.0545, 6.0840]\ \text{L/min}$ around Simpson's estimate).

Comparing this bound with the actual difference between the two integration rules:

- $|I_{\text{trap}} - I_{\text{simp}}| = |49.5150 - 49.4300| = 0.0850\ \text{mg}\cdot\text{s/L}$
- $|\text{CO}_{\text{trap}} - \text{CO}_{\text{simp}}| = |6.0588 - 6.0692| = 0.0104\ \text{L/min}$ ($0.17\%$)

**Conclusion:** Because the rule-to-rule difference ($0.0850\ \text{mg}\cdot\text{s/L}$, or $0.0104\ \text{L/min}$) is **smaller** than the worst-case sensor rounding bound ($0.1200\ \text{mg}\cdot\text{s/L}$, or $\pm 0.0147\ \text{L/min}$), the discrepancy between `trapezoid_data` and `simpson_data` is buried inside measurement rounding noise and is **not meaningful**.

## 6. Design Decisions & Limitations (Application B)

- **Design Decisions:** `cardiac_output(t, c, dose_mg=5.0)` and `rounding_error_bound(t, rounding_step=0.01)` accept arrays and parameters rather than hard-coding the cardiology table, validate inputs with explicit `ValueError` checks, and delegate spacing-run detection directly to `simpson_data`.
- **Limitations:** Accuracy is bounded by the fixed clinical sampling rate (especially the sharp rise between $t = 2\text{ s}$ and $t = 3\text{ s}$ where $c$ jumps from $0.00$ to $2.42\text{ mg/L}$), sensor quantization ($0.01\text{ mg/L}$), and truncation at $t = 24\text{ s}$ (assuming full dye washout and no recirculation peak).

## 7. AI Usage (Application B)

Asked it to explain Questions and a Skeleton code
Made the verbose output strings
Generated the Syntax for the Plotting
Helped write docstrings and report
estimated usage: 30%

# Application C: The Solar Panel

## 2. Part (a): The hourly-table results

Rule        Sampling               E (kWh)
------------------------------------------

Trapezoid   Hourly (60 min)        41.1600
Simpson     Hourly (60 min)        41.3400

## 2. Part (a): The 6-value table

Rule        Sampling               E (kWh)
------------------------------------------

Trapezoid   Hourly (60 min)        41.1600
Trapezoid   30 min                 41.9600
Trapezoid   15 min                 42.4500
Simpson     Hourly (60 min)        41.3400
Simpson     30 min                 42.2267
Simpson     15 min                 42.6133

## 3. Part (C): The Missed Energy and rule-vs-sampling using the plot

Reference E (15-min, Trapezoid) :  42.4500 kWh/day
Hourly app E (Trapezoid)        :  41.1600 kWh/day
Missed per day                  :   1.2900 kWh
Missed per month (30 days)      :  38.7000 kWh
Missed as % of reference        :     3.04 %

Effect of changing the RULE (Simpson vs Trapezoid, same data):
  Hourly data : 0.1800 kWh
  30-min data : 0.2667 kWh
  15-min data : 0.1633 kWh

Effect of changing the SAMPLING (15-min vs hourly, same rule):
  Trapezoid   : 1.2900 kWh
  Simpson     : 1.2733 kWh

## 4. Part (D): Simpson's error formula and why it doesn't help on this data

Simpson's rule has error

E_S = −((b − a)/180) · h⁴ · f⁗(ξ), for some ξ in [a, b].

With h = 0.25 h, h⁴ is only about 0.004, the formula only holds when f is four times continuously differentiable, and its size depends entirely on f⁗. P(t) is not like that:

It has corners at sunrise and sunset, where P switches from 0 to a rising curve.

The cloud dips and recoveries are near-vertical changes within one or two sampling steps. There f⁗ is enormous, and not really defined for the underlying signal.

## 5. Design Decisions

Simpson's rule needs an even number of panels of equal width, but tabulated data can have uneven spacing. simpson_data therefore splits the table into runs, which are maximal stretches of consecutive panels with the same width.

The 30-minute and hourly data sets are therefore obtained by subsampling the same 15-minute arrays (t[::2], t[::4]), so all results come from one measurement and differ only in sampling density. The same function, daily_energy(t, P), applies both rules to any (t, P) pair, which guarantees that the rule is the only thing that changes when comparing data sets. For the "rule or sampling?" question in part (c), the comparison always changes one factor at a time (rule with fixed data, then data with fixed rule).

## 6. Limitations

Simpson's advantage assumes smoothness; this data has kinks and cloud jumps.
Readings are rounded to 2 decimals, which might not be accurate.
simpson_data falls back to trapezoid on an odd panel and needs strictly increasing x.
The monthly figure assumes 30 identical days, which is not a deal in real life.

## 7. AI Usage

Asked it to explain Questions and a Skeleton code
Made the verbose output strings
Generated the Syntax for the Plotting
Helped write docstrings and report
estimated usage: 15%

## 8. Figures

Solar_Panel_comparision_15_60.png
