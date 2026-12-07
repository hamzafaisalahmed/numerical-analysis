# Assignment 4: Numerical Integration

## Problem 1: Composite Newton–Cotes Rules

### (i) Validation ($n = 64$)

Both rules evaluate the integrand at $n + 1 = 65$ nodes (`CountedFunction`).

| Integral | Exact | Trapezoid | Trap. Error | Simpson | Simp. Error |
| --- | --- | --- | --- | --- | --- |
| $I_1 = \int_0^\pi \sin x\,dx$ | $2$ | $1.999598388640$ | $4.016\times 10^{-4}$ | $2.000000064530$ | $6.453\times 10^{-8}$ |
| $I_2 = \int_0^1 e^{-x^2}\,dx$ | $0.746824132812$ | $0.746809163638$ | $1.497\times 10^{-5}$ | $0.746824133300$ | $4.872\times 10^{-10}$ |
| $I_3 = \int_0^1 \sqrt{x}\,dx$ | $0.666666666667$ | $0.666270811379$ | $3.959\times 10^{-4}$ | $0.666508103078$ | $1.586\times 10^{-4}$ |

### (ii) Order of Convergence ($n = 2, 4, \dots, 1024$)

![Order of convergence](convergence.png)

| Integral | Observed $p$ (Trapezoid) | Observed $p$ (Simpson) |
| --- | --- | --- |
| $I_1$ | $2.00$ | $4.02$ |
| $I_2$ | $2.00$ | $3.99$ |
| $I_3$ | $1.48$ | $1.50$ |

The theoretical error bounds are:

$$E_T = -\frac{b-a}{12}\,h^2 f''(\mu), \qquad E_S = -\frac{b-a}{180}\,h^4 f^{(4)}(\mu), \qquad \mu \in (a, b).$$

- **$I_1$ and $I_2$:** The integrands are smooth, so $f''$ and $f^{(4)}$ are bounded on $[a, b]$ and both rules achieve their theoretical orders $p \approx 2$ and $p \approx 4$.
- **$I_3$:** For $f(x) = \sqrt{x}$, $f''(x) = -\frac{1}{4}x^{-3/2}$ and $f^{(4)}(x) = -\frac{15}{16}x^{-7/2}$ both blow up at $x = 0$. Because $f$ is not sufficiently differentiable with bounded derivatives on $[0, 1]$, the error-formula assumption fails and both rules drop to $p \approx 1.5$.

### (iii) Exactness ($n = 2$ on $[0, 2]$, $h = 1$)

| Function | Simpson | Exact | Absolute Error |
| --- | --- | --- | --- |
| $x^3$ | $4.000000000000$ | $4$ | $0$ |
| $x^4$ | $6.666666666667$ | $6.4$ | $2.667\times 10^{-1}$ |

Although Simpson's rule integrates a quadratic interpolant, symmetry about the midpoint causes the positive and negative errors from the cubic term to cancel out (equivalently, $(x^3)^{(4)} = 0$ in $E_S$). For $x^4$, $f^{(4)}(x) = 24 \ne 0$, so the error is nonzero.

---

## Problem 2: Real-World Applications

### Application A: Pendulum Clock (Horology)

**Method Choice:** `composite_simpson` is chosen as the primary method because the integrand $f(\varphi) = (1 - k^2\sin^2\varphi)^{-1/2}$ is an explicit smooth analytic function on $[0, \pi/2]$, allowing $O(h^4)$ accuracy with far fewer panels at moderate amplitudes. It is compared against `composite_trapezoid` in part (d).

With $L = 0.994\text{ m}$, $g = 9.81\text{ m/s}^2$, $T_0 = 2\pi\sqrt{L/g} \approx 2.000\text{ s}$, and $k = \sin(\theta_0/2)$:

$$\frac{T}{T_0} = \frac{2}{\pi} K(k), \qquad K(k) = \int_0^{\pi/2} \frac{d\varphi}{\sqrt{1 - k^2\sin^2\varphi}}.$$

#### (a) $T/T_0$ across Amplitudes

Doubling $n$ from $2$ until successive estimates agree within $10^{-10}$:

| $\theta_0$ ($^\circ$) | Final $n$ | $T/T_0$ | % by which $T$ exceeds $T_0$ |
| --- | --- | --- | --- |
| $5$ | $8$ | $1.0004762$ | $0.048$ |
| $10$ | $8$ | $1.0019072$ | $0.191$ |
| $20$ | $16$ | $1.0076690$ | $0.767$ |
| $30$ | $16$ | $1.0174088$ | $1.741$ |
| $45$ | $16$ | $1.0399733$ | $3.997$ |
| $60$ | $32$ | $1.0731820$ | $7.318$ |
| $90$ | $32$ | $1.1803406$ | $18.034$ |
| $120$ | $64$ | $1.3728805$ | $37.288$ |
| $150$ | $128$ | $1.7622037$ | $76.220$ |
| $170$ | $256$ | $2.4393627$ | $143.936$ |
| $179$ | $4096$ | $3.9010652$ | $290.107$ |

![Percentage by which T exceeds T0](part_A_a.png)

The excess stays below $1\%$ up to $\sim 23^\circ$ and then climbs rapidly past $100\%$ near $180^\circ$. At $\varphi = \pi/2$, the integrand peaks at $1/\cos(\theta_0/2)$; as $\theta_0 \to 180^\circ$, this creates a tall, narrow peak that requires large $n$ to resolve.

#### (b) Time Lost per Day and per Week

Using $\text{loss/day} = 86400 \times (1 - T_0/T)$:

| Amplitude | Lost per day | Lost per week |
| --- | --- | --- |
| $10^\circ$ | $164.5\text{ s}$ | $1151\text{ s}$ ($19.2\text{ min}$) |
| $4^\circ$ | $26.3\text{ s}$ | $184\text{ s}$ ($3.1\text{ min}$) |

At $10^\circ$, a customer would definitely notice losing nearly $20\text{ min}$ in a week. At $4^\circ$, the $3.1\text{ min}$ weekly drift is much smaller, though still noticeable if checked against an accurate reference.

#### (c) Amplitude for $1\%$ Error

Solving $g(\theta_0) = T(\theta_0)/T_0 - 1.01 = 0$ via bisection on $[0.01^\circ, 179^\circ]$ with tolerance $0.01^\circ$ took $15$ iterations, giving final bracket $[22.810^\circ, 22.821^\circ]$ and root **$\theta_0 \approx 22.82^\circ$**. This matches the small-angle approximation $T/T_0 - 1 \approx \theta_0^2/16 = 0.01 \implies \theta_0 \approx 0.4\text{ rad} \approx 22.9^\circ$.

**Why integration error must be $\ll$ bisection tolerance:** Bisection relies strictly on the sign of $g(\theta_0)$ at each midpoint. Near the root, $g$ is small ($g' \approx 9\times 10^{-4}\text{ deg}^{-1}$), so a $0.01^\circ$ change corresponds to $|g| \approx 9\times 10^{-6}$. Any integration error larger than $|g|$ can flip the sign and send bisection into the wrong half-interval. Integrating to $10^{-10} \ll 9\times 10^{-6}$ keeps bisection's tolerance as the sole limiting error.

#### (d) The $\theta_0 = 179^\circ$ Case

Using `scipy.integrate.quad` as reference ($K \approx 6.1278$):

| Rule | Relative Error at $n = 16$ | Final $n$ (rel. err. $< 10^{-6}$) | Final Rel. Error | Total Evaluations |
| --- | --- | --- | --- | --- |
| `composite_trapezoid` | $0.503$ | $512$ | $1.7\times 10^{-9}$ | $1014$ |
| `composite_simpson` | $0.235$ | $1024$ | $5.5\times 10^{-10}$ | $2039$ |

![Integrand for 179° and 10°](part_A_d.png)

![Integrand near φ = π/2](part_A_d_zoomed.png)

- **Why $179^\circ$ is harder than $10^\circ$:** At $10^\circ$ the integrand is nearly flat, whereas at $179^\circ$ it spikes sharply near $\varphi = \pi/2$ (up to $\sim 114.6$), requiring a very small step $h$ to resolve the peak.
- **Why trapezoid needs fewer evaluations than Simpson:** Differentiating gives $f'(\varphi) = k^2 \sin\varphi \cos\varphi (1 - k^2\sin^2\varphi)^{-3/2}$, so $f'(0) = 0$ and $f'(\pi/2) = 0$. In Euler–Maclaurin expansion, the leading $O(h^2)$ error of composite trapezoid is proportional to $h^2[f'(\pi/2) - f'(0)] = 0$, so that term vanishes and trapezoid converges much faster than $O(h^2)$. Because Simpson's rule is $S(h) = \frac{4T(h) - T(2h)}{3}$, designed to cancel an $O(h^2)$ term that is already absent, its error is dominated by the coarser $T(2h)$ estimate—requiring twice as many evaluations ($2039$ vs $1014$).

---

### Application B: Cardiac Output (Cardiology)

**Method Choice:** `simpson_data` is chosen as the primary method because $c(t)$ is discrete sensor data sampled on a piecewise-uniform grid ($1\text{ s}$ then $2\text{ s}$) where both runs happen to have even panel counts, giving full fourth-order composite Simpson accuracy with zero leftover panels. `trapezoid_data` is used as a robust second-order cross-check around the sharp rise between $t = 2\text{ s}$ and $3\text{ s}$.

#### (a) Integral, Cardiac Output, and Detected Runs

Using $D = 5.0\text{ mg}$ and $\text{CO} = \frac{60 D}{\int_0^{24} c(t)\,dt}$:

| Method | $\int_0^{24} c(t)\,dt$ ($\text{mg}\cdot\text{s/L}$) | Cardiac Output ($\text{L/min}$) |
| --- | --- | --- |
| `trapezoid_data` | $49.5150$ | $6.0588$ |
| `simpson_data` | $49.4300$ | $6.0692$ |

Detected runs in `simpson_data`:
- **Run 1:** $t \in [0.0, 12.0]\text{ s}$, $h = 1.0\text{ s}$, $12$ panels (even — composite Simpson).
- **Run 2:** $t \in [12.0, 24.0]\text{ s}$, $h = 2.0\text{ s}$, $6$ panels (even — composite Simpson).
- **Leftover trapezoidal panels:** $0$.

Both estimates ($\approx 6.06\text{–}6.07\text{ L/min}$) lie in the normal adult range ($4\text{–}8\text{ L/min}$).

#### (b) Effect of Assuming Uniform $1\text{ s}$ Spacing

Treating all $19$ readings as $1\text{ s}$ apart ($t = 0,\dots,18\text{ s}$) compresses the $2\text{ s}$ washout tail to half its true duration:

| Method | Wrong Integral ($\text{mg}\cdot\text{s/L}$) | Wrong $\text{CO}$ ($\text{L/min}$) | Error vs. Correct Rule |
| --- | --- | --- | --- |
| `trapezoid_data` | $47.8600$ | $6.2683$ | $+3.46\%$ |
| `simpson_data` | $47.8667$ | $6.2674$ | $+3.27\%$ |

**Clinical impact:** For this patient, both $\approx 6.06$ and $\approx 6.27\text{ L/min}$ remain comfortably normal. In general, however, it **could** alter a clinical decision: for a borderline or low-CO patient with slow dye clearance (large tail area for $t > 12\text{ s}$), halving the tail panel widths would inflate $\text{CO}$ much more and could mask abnormally low cardiac output.

#### (c) Why `composite_simpson` Cannot Be Applied Directly

`composite_simpson(f, a, b, n)` requires a callable $f(t)$ evaluable on a single uniform grid over $[0, 24]$, whereas here we only have fixed discrete readings whose step size switches from $1\text{ s}$ to $2\text{ s}$ at $t = 12\text{ s}$. `simpson_data` handles this by splitting the table into equal-spacing runs. Spacing cannot be halved retroactively because no physical measurements exist at intermediate times (e.g., $t = 13, 15,\dots\text{ s}$); obtaining smaller $h$ would require re-sampling the patient.

#### (d) Rounding Error Bound

Each reading is rounded to $0.01\text{ mg/L}$, so $|\delta c_i| \le 0.005\text{ mg/L}$. Since both rules have non-negative weights summing to $b - a = 24\text{ s}$:

$$|\delta I| \le 0.005 \times 24 = 0.1200\ \text{mg}\cdot\text{s/L}, \qquad \Delta\text{CO} \approx \frac{60D}{I^2}|\delta I| \approx \pm 0.0147\ \text{L/min}.$$

Comparing the two rules: $|I_{\text{trap}} - I_{\text{simp}}| = 0.0850\text{ mg}\cdot\text{s/L}$ ($|\Delta\text{CO}| = 0.0104\text{ L/min}$, or $0.17\%$). Because $0.0850 < 0.1200$, the difference between the rules is smaller than the rounding uncertainty and is **not meaningful**.

---

### Application C: Solar Panel Energy (Renewable Energy)

**Method Choice:** `trapezoid_data` is chosen as the primary method because the inverter data is discrete, non-smooth tabulated readings with sharp sunrise/sunset corners and abrupt cloud transients where piecewise-linear interpolation is safer than higher-order polynomials. `simpson_data` is computed alongside it for comparison.

#### (a) & (b) Daily Energy Estimates

| Rule | Sampling | $E$ (kWh) |
| --- | --- | --- |
| `trapezoid_data` | Hourly ($60\text{ min}$) | $41.1600$ |
| `trapezoid_data` | $30\text{ min}$ | $41.9600$ |
| `trapezoid_data` | $15\text{ min}$ | $42.4500$ |
| `simpson_data` | Hourly ($60\text{ min}$) | $41.3400$ |
| `simpson_data` | $30\text{ min}$ | $42.2267$ |
| `simpson_data` | $15\text{ min}$ | $42.6133$ |

![Solar power output: 15-minute log vs hourly readings](Solar_Panel_comparision_15_60.png)

#### (c) Missed Energy: Rule vs. Sampling

Using the $15\text{-min}$ trapezoid value ($42.4500\text{ kWh/day}$) as reference:

- **Hourly app ($41.1600\text{ kWh/day}$):** misses **$1.2900\text{ kWh/day}$** ($3.04\%$), or **$38.7000\text{ kWh/month}$** over $30$ similar days.
- **Rule effect** (Simpson vs. Trapezoid on same data): $0.1800\text{ kWh}$ (hourly), $0.2667\text{ kWh}$ ($30\text{-min}$), $0.1633\text{ kWh}$ ($15\text{-min}$).
- **Sampling effect** ($15\text{-min}$ vs. hourly with same rule): $1.2900\text{ kWh}$ (Trapezoid), $1.2733\text{ kWh}$ (Simpson).

The deficit is overwhelmingly due to **sampling**, not the integration rule. As the plot shows, the hourly timestamps at $11{:}00$ and $14{:}00$ happen to land near the bottom of deep cloud dips, so straight lines between hourly points cut straight across the bright sunny recoveries ($>5\text{ kW}$) in between.

#### (d) Why Simpson's Fourth-Order Formula Doesn't Help Here

Simpson's error formula $E_S = -\frac{b-a}{180}\,h^4 f^{(4)}(\xi)$ requires $P(t)$ to be four times continuously differentiable. Even though $h = 0.25\text{ h}$ gives $h^4 \approx 0.0039$, $P(t)$ violates smoothness at:
- **Sunrise and sunset corners** ($t \approx 6.25\text{ h}$ and $19.00\text{ h}$), where $P$ switches abruptly between $0$ and a sloped curve.
- **Cloud edges** (e.g., $10{:}15$–$11{:}15$ and $13{:}30$–$14{:}15$), where power drops and rebounds by $>3\text{ kW}$ in a single $15\text{-min}$ step.

At these kinks and near-vertical jumps, $P^{(4)}$ is huge or undefined, so higher-order polynomial fitting offers no automatic accuracy advantage over the trapezoidal rule.

---

## Design Decisions

- **Detecting equal-spacing runs (`simpson_data`):** Panel widths `np.diff(x)` are grouped into maximal runs where consecutive widths match the run's first width within relative tolerance `spacing_rtol = 1e-9` via `math.isclose`. On each run, composite Simpson integrates the largest even number of panels, and `trapezoid` handles any single leftover odd panel.
- **Convergence when doubling $n$:** In Application A(a), $n$ doubles from $2$ until $|T_n - T_{n/2}| \le 10^{-10}$. In Application A(d), $n$ doubles from $16$ until relative error against `scipy.integrate.quad` is $< 10^{-6}$.
- **Counting function evaluations:** `CountedFunction` wraps $f$ and adds `np.asarray(x).size` per call. Vectorized integrators evaluate all $n + 1$ nodes in one call; in Application A(d), one wrapper is shared across doublings so counts are cumulative.
- **Application structure:** `cardiac_output`, `rounding_error_bound`, and `daily_energy` accept arrays and parameters rather than hard-coded inputs; $30\text{-min}$ solar data is sliced directly from the $15\text{-min}$ array (`t[::2], P[::2]`).

---

## Method-Selection Summary

| Problem Type | Condition / Signal Behavior | Recommended Rule | Why |
| --- | --- | --- | --- |
| **Analytic callable $f(x)$** | Smooth ($C^4$) on $[a, b]$ | `composite_simpson` | $O(h^4)$ error reaches high accuracy with far fewer evaluations. |
| **Analytic callable $f(x)$** | Smooth & periodic, or $f'(a) = f'(b)$ | `composite_trapezoid` | Leading $O(h^2)$ boundary term cancels; avoids wasted $T(2h)$ cost in Simpson. |
| **Analytic callable $f(x)$** | Derivative singularity, kinks, or sharp spikes | `composite_trapezoid` (or adaptive) | $O(h^4)$ advantage breaks down; lower-order rule is simpler and equally/more reliable. |
| **Tabulated data $(x_i, y_i)$** | Piecewise-uniform spacing, smooth curve, mostly even runs | `simpson_data` | Automatically detects equal-spacing runs; uses $O(h^4)$ where valid and trapezoid on leftovers. |
| **Tabulated data $(x_i, y_i)$** | Irregular spacing, noisy/rounded data, or jumps/corners | `trapezoid_data` | Handles arbitrary spacing cleanly without polynomial overshoot; error bounded directly by spacing & noise. |

---

## Limitations

- **Stopping & reuse:** Successive-difference stopping can terminate prematurely on coarse grids, and doubling $n$ recomputes all $n+1$ nodes instead of reusing the existing $n/2 + 1$ evaluations.
- **Uniform grids:** Fixed uniform panels waste evaluations on flat regions when resolving localized peaks ($\theta_0 = 179^\circ$) or endpoint singularities ($\sqrt{x}$).
- **Tabulated data constraints:** `simpson_data` requires strictly increasing $x$ and falls back to trapezoidal panels on odd runs or non-uniform spacing; fixed sampling density, rounding noise, and non-smooth jumps limit accuracy regardless of rule order.
- **Application-specific:** Application A(d) relies on `scipy.integrate.quad` as a ground-truth reference, Application A(c) is bounded by the $0.01^\circ$ bisection tolerance, and Application C's monthly projection assumes $30$ identical days.

---

## Mandatory AI Usage Declaration

| Tool used | Which part of the assignment | Nature of the assistance (be specific) | Est. % of that part AI-assisted |
| --- | --- | --- | --- |
| Gemini 4 Hydrogen | Problem 1 (`newton_cotes.py` & report) | Helped write `CountedFunction`, function docstrings, and `__main__` test cases. | 30% |
| AI Assistant | Application A (`applications.py` & report) | Explained problem formulas, suggested `scipy.integrate.quad` reference, helped with verbose output, matplotlib syntax, docstrings, and drafting report text. | 15% |
| AI Assistant | Application B (`applications.py` & report) | Explained questions, provided skeleton code, verbose output strings, plotting syntax, docstrings, and drafting report text. | 30% |
| AI Assistant | Application C (`applications.py` & report) | Explained questions, provided skeleton code, verbose output strings, plotting syntax, docstrings, and drafting report text. | 15% |
| Gemini 4 Neon (High) | Final `report.md` consolidation | Reorganized and edited existing `report.md` sections for conciseness, fixed Markdown table/formula formatting, and added missing method-selection/design summaries. | 25% |
