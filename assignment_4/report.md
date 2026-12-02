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