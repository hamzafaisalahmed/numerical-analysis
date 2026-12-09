# Assignment 4: Numerical Integration

**Group members:**

Hamza Faisal Ahmed 32406

Burhanuddin Patanwala 32400

Muhammad Hussam Zubair 32416

Sarmad Ansari 32415

Mujtaba Zaidi 32436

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

The composite error formulas are:

$$E_T = -\frac{b-a}{12}\,h^2 f''(\mu), \qquad E_S = -\frac{b-a}{180}\,h^4 f^{(4)}(\mu), \qquad \mu \in (a, b).$$

So the trapezoidal error should shrink like $h^2$ and Simpson's like $h^4$, **provided** $f''$ (or $f^{(4)}$) exists and is bounded on $[a, b]$.

- **$I_1$ and $I_2$:** $\sin x$ and $e^{-x^2}$ have bounded derivatives of every order on the interval, so the error formulas hold and we observe $p \approx 2$ (trapezoid) and $p \approx 4$ (Simpson).
- **$I_3$:** For $f(x) = \sqrt{x}$, $f''(x) = -\frac{1}{4}x^{-3/2}$ and $f^{(4)}(x) = -\frac{15}{16}x^{-7/2}$. Both become unbounded as $x \to 0$, so $f''(\mu)$ and $f^{(4)}(\mu)$ in the error formulas are not bounded on $[0, 1]$. **The assumption that fails is that the derivative in the error term must exist and be bounded on $[a, b]$.** The error formulas no longer apply, and both rules drop to $p \approx 1.5$.

### (iii) Exactness ($n = 2$ on $[0, 2]$, $h = 1$)

| Function | Simpson | Exact | Absolute Error |
| --- | --- | --- | --- |
| $x^3$ | $4.000000000000$ | $4$ | $0$ |
| $x^4$ | $6.666666666667$ | $6.4$ | $2.667\times 10^{-1}$ |

Simpson's rule is built by integrating a quadratic (Lagrange) polynomial through three points, so one might expect it to be exact only up to degree 2. However, its error term contains $f^{(4)}(\xi)$. For $f(x) = x^3$, $f^{(4)}(x) = 0$, so the error is zero and Simpson's rule is exact. For $f(x) = x^4$, $f^{(4)}(x) = 24 \ne 0$, so the error is nonzero. Therefore Simpson's rule has **degree of accuracy 3** (exact for $x^0, x^1, x^2, x^3$ but not $x^4$), one degree higher than the quadratic it is built from. By comparison, the trapezoidal rule has degree of accuracy 1.

---

## Problem 2: Real-World Applications

### Application A: Pendulum Clock (Horology)

**Method choice.**

- *Required by the question:* part (a) asks for `composite_simpson`, so that is what is used there. The function $f(\varphi) = (1 - k^2\sin^2\varphi)^{-1/2}$ can be evaluated anywhere and is smooth, so Simpson's rule (degree of accuracy 3, error $\propto h^4$) is a sensible default.
- *Theoretically better for this integrand:* `composite_trapezoid`. The integrand has $f'(0) = f'(\pi/2) = 0$ (flat at both ends), and for such an integrand the trapezoidal rule is unusually accurate (explained in part (d)). At $10^\circ$ with $n = 2$ its relative error is about $7\times 10^{-12}$, against $9\times 10^{-7}$ for Simpson. At $179^\circ$ Simpson is more accurate up to $n = 64$, and trapezoid from $n = 128$ (see part (d)).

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

The excess stays below $1\%$ up to $\sim 23^\circ$ and then climbs rapidly, passing $100\%$ between $150^\circ$ and $170^\circ$ and reaching $290\%$ at $179^\circ$. At $\varphi = \pi/2$, the integrand peaks at $1/\cos(\theta_0/2)$; as $\theta_0 \to 180^\circ$, this creates a tall, narrow peak. Its derivatives are very large there, so the error formula shows we need a small $h$ (large $n$) to resolve it.

#### (b) Time Lost per Day and per Week

Using $\text{loss/day} = 86400 \times (1 - T_0/T)$:

| Amplitude | Lost per day | Lost per week |
| --- | --- | --- |
| $10^\circ$ | $164.5\text{ s}$ | $1151\text{ s}$ ($19.2\text{ min}$) |
| $4^\circ$ | $26.3\text{ s}$ | $184\text{ s}$ ($3.1\text{ min}$) |

At $10^\circ$, a customer would definitely notice losing nearly $20\text{ min}$ in a week. At $4^\circ$, the $3.1\text{ min}$ weekly drift is much smaller, though still noticeable if checked against an accurate reference.

#### (c) Amplitude for $1\%$ Error

Solving $g(\theta_0) = T(\theta_0)/T_0 - 1.01 = 0$ via bisection on $[0.01^\circ, 179^\circ]$ with tolerance $0.01^\circ$ took $15$ iterations, giving final bracket $[22.810^\circ, 22.821^\circ]$ and root **$\theta_0 \approx 22.82^\circ$**. This matches the small-angle approximation $T/T_0 - 1 \approx \theta_0^2/16 = 0.01 \implies \theta_0 \approx 0.4\text{ rad} \approx 22.9^\circ$.

**Why the integration error must be much smaller than the bisection tolerance:** Bisection only looks at the *sign* of $g(\theta_0)$ at each midpoint. Near the root, $g$ is small ($g' \approx 9\times 10^{-4}\text{ deg}^{-1}$), so a $0.01^\circ$ change in $\theta_0$ changes $g$ by only about $9\times 10^{-6}$. If the integration error were larger than that, the computed $g$ could have the wrong sign and bisection would keep the wrong half of the interval. Integrating to $10^{-10} \ll 9\times 10^{-6}$ makes sure the only limit on the answer is the bisection tolerance itself.

#### (d) The $\theta_0 = 179^\circ$ Case

Using `scipy.integrate.quad` as reference ($K \approx 6.1278$):

| Rule | Relative Error at $n = 16$ | Final $n$ (rel. err. $< 10^{-6}$) | Final Rel. Error | Total Evaluations |
| --- | --- | --- | --- | --- |
| `composite_trapezoid` | $0.503$ | $512$ | $1.7\times 10^{-9}$ | $1014$ |
| `composite_simpson` | $0.235$ | $1024$ | $5.5\times 10^{-10}$ | $2039$ |

![Integrand for 179° and 10°](part_A_d.png)

![Integrand near φ = π/2](part_A_d_zoomed.png)

- **Why $179^\circ$ is harder than $10^\circ$:** At $10^\circ$ the integrand is nearly flat, so its derivatives are small and the error formulas give a small error even for a few panels. At $179^\circ$ it spikes sharply near $\varphi = \pi/2$ (up to $\sim 114.6$), so $f''$ and $f^{(4)}$ are huge there and a very small step $h$ is needed to resolve the peak.
- **Why trapezoid needs fewer evaluations than Simpson:** Differentiating gives $f'(\varphi) = k^2 \sin\varphi \cos\varphi (1 - k^2\sin^2\varphi)^{-3/2}$, so $f'(0) = 0$ and $f'(\pi/2) = 0$. The main part of the trapezoidal error depends on the difference of the slopes at the two ends, $f'(b) - f'(a)$. Here that difference is zero, so the trapezoidal rule is much more accurate than its usual $O(h^2)$ behaviour suggests. Simpson's rule combines trapezoid results at spacings $h$ and $2h$ to cancel that same $h^2$ error term. Since the term is already absent, the combination gains nothing and instead mixes in the less accurate coarse ($2h$) result, so Simpson needs about twice as many evaluations ($2039$ vs $1014$).

*(Note: the slope-difference explanation goes beyond the standard error formulas above, but the question's hint about $f'(0)$ and $f'(\pi/2)$ requires it.)*

---

### Application B: Cardiac Output (Cardiology)

**Method choice.**

- *Required by the question:* both `trapezoid_data` and `simpson_data` are to be computed in part (a).
- *Theoretically better:* the readings are equally spaced in two pieces ($1\text{ s}$ then $2\text{ s}$), each with an even number of panels, so `simpson_data` can be used with no leftover trapezoidal panels. In theory it is the better rule, because Simpson's rule has the higher degree of accuracy (3 vs 1) and its error is $\propto h^4$ rather than $h^2$. However, this advantage only holds when $f^{(4)}$ is small. Here the dye concentration rises sharply near $t = 2\text{ s}$ and the readings are rounded, so we do not rely on it fully and keep `trapezoid_data` as a cross-check.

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

**Clinical impact:** For this patient, both $\approx 6.06$ and $\approx 6.27\text{ L/min}$ remain comfortably normal. In general, however, it **could** alter a clinical decision: for a borderline or low-CO patient with slow dye clearance (large tail area for $t > 12\text{ s}$), halving the tail panel widths would shrink the integral and inflate $\text{CO}$ much more, and could hide an abnormally low cardiac output.

#### (c) Why `composite_simpson` Cannot Be Applied Directly

`composite_simpson(f, a, b, n)` needs a function $f(t)$ that can be evaluated at equally spaced nodes over all of $[0, 24]$ with a single step $h = (b-a)/n$. Here we only have fixed measured readings, and the step changes from $1\text{ s}$ to $2\text{ s}$ at $t = 12\text{ s}$, so one value of $h$ does not fit the whole table. `simpson_data` handles this by splitting the table into pieces of equal spacing and applying Simpson's rule on each piece.

We also cannot halve the spacing to improve accuracy as in Problem 1: that needs new function values at intermediate times (e.g. $t = 13, 15,\dots\text{ s}$), but no measurements exist there. Getting a smaller $h$ would require re-measuring the patient.

#### (d) Rounding Error Bound

Each reading is rounded to $0.01\text{ mg/L}$, so $|\delta c_i| \le 0.005\text{ mg/L}$. In both rules every reading is multiplied by a positive weight, and the weights add up to $b - a = 24\text{ s}$. Therefore:

$$|\delta I| \le 0.005 \times 24 = 0.1200\ \text{mg}\cdot\text{s/L}, \qquad \Delta\text{CO} \approx \frac{60D}{I^2}|\delta I| \approx \pm 0.0147\ \text{L/min}.$$

Comparing the two rules: $|I_{\text{trap}} - I_{\text{simp}}| = 0.0850\text{ mg}\cdot\text{s/L}$ ($|\Delta\text{CO}| = 0.0104\text{ L/min}$, or $0.17\%$). Because $0.0850 < 0.1200$, the difference between the rules is smaller than the uncertainty caused by rounding alone and is **not meaningful**.

---

### Application C: Solar Panel Energy (Renewable Energy)

**Method choice.**

- *Required by the question:* both `trapezoid_data` and `simpson_data` are to be computed in parts (a) and (b).
- *Theoretically better:* `trapezoid_data`. The power data is not smooth: it has sharp corners at sunrise and sunset and sudden jumps from clouds. Simpson's error formula needs a bounded fourth derivative, which does not hold here (see part (d)), so its higher degree of accuracy gives no real advantage. Straight-line pieces between readings are safer. `simpson_data` is computed alongside it for comparison.

#### (a) & (b) Daily Energy Estimates

| Rule | Sampling | $E$ (kWh) |
| --- | --- | --- |
| `trapezoid_data` | Hourly ($60\text{ min}$) | $41.1600$ |
| `trapezoid_data` | $30\text{ min}$ | $41.9600$ |
| `trapezoid_data` | $15\text{ min}$ | $42.4500$ |
| `simpson_data` | Hourly ($60\text{ min}$) | $41.3400$ |
| `simpson_data` | $30\text{ min}$ | $42.2267$ |
| `simpson_data` | $15\text{ min}$ | $42.6133$ |

![Solar power output: 15-minute log vs hourly readings](solar_plot.png)

#### (c) Missed Energy: Rule vs. Sampling

Using the $15\text{-min}$ trapezoid value ($42.4500\text{ kWh/day}$) as reference:

- **Hourly app ($41.1600\text{ kWh/day}$):** misses **$1.2900\text{ kWh/day}$** ($3.04\%$), or **$38.7000\text{ kWh/month}$** over $30$ similar days.
- **Rule effect** (Simpson vs. Trapezoid on same data): $0.1800\text{ kWh}$ (hourly), $0.2667\text{ kWh}$ ($30\text{-min}$), $0.1633\text{ kWh}$ ($15\text{-min}$).
- **Sampling effect** ($15\text{-min}$ vs. hourly with same rule): $1.2900\text{ kWh}$ (Trapezoid), $1.2733\text{ kWh}$ (Simpson).

The deficit is overwhelmingly due to **sampling**, not the integration rule. As the plot shows, the hourly timestamps at $11{:}00$ and $14{:}00$ happen to land near the bottom of deep cloud dips, so straight lines between hourly points cut straight across the bright sunny recoveries ($>5\text{ kW}$) in between.

#### (d) Why Simpson's Higher Order Doesn't Help Here

Simpson's error formula is $E_S = -\frac{b-a}{180}\,h^4 f^{(4)}(\xi)$. A small $h^4$ only helps if $f^{(4)}$ stays bounded. With $h = 0.25\text{ h}$, $h^4 \approx 0.0039$ is small, but $P(t)$ is not smooth:

- **Sunrise and sunset corners** ($t \approx 6.25\text{ h}$ and $19.00\text{ h}$), where $P$ switches abruptly between $0$ and a sloped curve.
- **Cloud edges** (e.g., $10{:}15$–$11{:}15$ and $13{:}30$–$14{:}15$), where power drops and rebounds by $>3\text{ kW}$ in a single $15\text{-min}$ step.

At these corners and sudden jumps $P^{(4)}$ is huge or does not exist, so the error formula gives no guarantee. This is the same situation as $\sqrt{x}$ in Problem 1: when the derivative in the error term is not bounded, the higher-order rule is not automatically better than the trapezoidal rule.

---

## Design Decisions

- **Detecting equal-spacing runs (`simpson_data`):** Panel widths `np.diff(x)` are grouped into maximal runs where consecutive widths match the run's first width within relative tolerance `spacing_rtol = 1e-9` via `math.isclose`. On each run, composite Simpson integrates the largest even number of panels, and the trapezoidal rule handles any single leftover panel.
- **Convergence when doubling $n$:** In Application A(a), $n$ doubles from $2$ until $|T_n - T_{n/2}| \le 10^{-10}$. In Application A(d), $n$ doubles from $16$ until the relative error against `scipy.integrate.quad` is $< 10^{-6}$.
- **Counting function evaluations:** `CountedFunction` wraps $f$ and adds `np.asarray(x).size` per call. Each integrator evaluates all $n + 1$ nodes in one call; in Application A(d), one wrapper is shared across doublings so counts are cumulative.
- **Application structure:** `cardiac_output`, `rounding_error_bound`, and `daily_energy` accept arrays and parameters rather than hard-coded inputs; $30\text{-min}$ solar data is sliced directly from the $15\text{-min}$ array (`t[::2], P[::2]`).

---

## Method-Selection Summary

Use the error formulas as the guide: the trapezoidal rule has degree of accuracy 1 (error $\propto h^2 f''$), Simpson's rule has degree of accuracy 3 (error $\propto h^4 f^{(4)}$). Simpson's rule only wins when the needed derivative exists and is bounded.

| Problem Type | Condition | Recommended Rule | Why |
| --- | --- | --- | --- |
| **Function** | Smooth: $f^{(4)}$ bounded on $[a, b]$ | `composite_simpson` | Error $\propto h^4$ and degree of accuracy 3, so fewer evaluations are needed. |
| **Function** | Smooth and flat at both ends ($f'(a) = f'(b) = 0$, as in Application A) | `composite_trapezoid` | Its main error term disappears, so it converges much faster than $O(h^2)$. |
| **Function** | Derivative unbounded at an endpoint (e.g. $\sqrt{x}$) | Either | The error formulas do not apply; both rules drop to about $O(h^{1.5})$. |
| **Function** | Expensive to evaluate | Choose by smoothness as above | Fewer evaluations for the same accuracy is what matters. |
| **Data** | Equally spaced in pieces, smooth | `simpson_data` | Detects the equal-spacing pieces; uses trapezoid only on leftover panels. |
| **Data** | Irregular spacing, noise, jumps or corners | `trapezoid_data` | Works with any spacing; Simpson's error formula does not hold for non-smooth data. |
| **Data** | Accuracy not good enough | Collect more data (smaller $h$) | A different rule cannot recover what was not measured. |

---

## Limitations

- **Stopping and reuse:** Stopping when two successive results agree can end too early on coarse grids, and doubling $n$ recomputes all $n+1$ nodes instead of reusing the earlier ones.
- **Uniform grids:** Equal-width panels waste evaluations on flat regions when resolving localized peaks ($\theta_0 = 179^\circ$) or endpoint problems ($\sqrt{x}$).
- **Tabulated data:** `simpson_data` requires strictly increasing $x$ and uses trapezoidal panels on leftover panels; the sampling density, rounding and sudden jumps limit accuracy regardless of which rule is used.
- **Application-specific:** Application A(d) uses `scipy.integrate.quad` only as a reference to check answers, Application A(c) is limited by the $0.01^\circ$ bisection tolerance, and Application C's monthly projection assumes $30$ identical days.

---

## Mandatory AI Usage Declaration

| Tool used | Which part of the assignment | Nature of the assistance (be specific) | Est. % of that part AI-assisted |
| --- | --- | --- | --- |
| Gemini 4 Hydrogen | Problem 1 (`newton_cotes.py` & report) | Helped write `CountedFunction`, function docstrings, and `__main__` test cases. | 25% |
| Claude | Application A (`applications.py` & report) | Explained problem formulas, suggested `scipy.integrate.quad` reference, helped with verbose output, matplotlib syntax, docstrings, and drafting report text. | 15% |
| Gemini | Application B (`applications.py` & report) | Explained questions, provided skeleton code, verbose output strings, plotting syntax, docstrings, and drafting report text. | 30% |
| Claude | Application C (`applications.py` & report) | Explained questions, provided skeleton code, verbose output strings, plotting syntax, docstrings, and drafting report text. | 15% |
| Gemini 4 Neon and Claude | report | Compiled and reworded report, converted draft to markdown. | 15% |
