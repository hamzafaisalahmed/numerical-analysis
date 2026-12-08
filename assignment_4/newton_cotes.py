"""Composite Newton-Cotes integration rules for functions and tabulated data."""

import math
import numpy as np
import matplotlib.pyplot as plt


class CountedFunction:
    """Callable wrapper that counts total function evaluations.

    Parameters
    ----------
    f : callable
        Function to wrap.

    Raises
    ------
    TypeError
        If ``f`` is not callable.

    Examples
    --------
    >>> cf = CountedFunction(np.sin)
    >>> _ = cf(np.array([0.0, np.pi / 2, np.pi]))
    >>> cf.count
    3
    """

    def __init__(self, f):
        """Initialize the wrapper with a callable and zero count.

        Parameters
        ----------
        f : callable
            Function to wrap.

        Raises
        ------
        TypeError
            If ``f`` is not callable.

        Examples
        --------
        >>> CountedFunction(np.sin).count
        0
        """
        if not callable(f):
            raise TypeError("f must be callable.")
        self.f = f
        self.count = 0

    def __call__(self, x):
        """Evaluate f(x) and add the number of input points to count.

        Parameters
        ----------
        x : scalar or array_like
            Input value(s) passed to ``f``.

        Returns
        -------
        scalar or ndarray
            Result of ``f(x)``.
        
        Examples
        --------
        >>> cf = CountedFunction(np.sin)
        >>> c = cf(np.array([0.0, 1.0]))
        >>> cf.count
        2
        """
        self.count += int(np.asarray(x).size)
        return self.f(x)


def composite_trapezoid(f, a, b, n):
    """Composite trapezoidal rule with n equal subintervals.

    Parameters
    ----------
    f : callable
        Integrand accepting a NumPy array of nodes.
    a : float
        Lower limit of integration.
    b : float
        Upper limit of integration.
    n : int
        Number of equal subintervals (``n >= 1``).

    Returns
    -------
    float
        Approximate integral of ``f`` over ``[a, b]``.

    Raises
    ------
    ValueError
        If ``n < 1``, or ``a`` or ``b`` is not finite.

    Examples
    --------
    >>> round(composite_trapezoid(np.sin, 0.0, np.pi, 64), 6)
    1.999598
    """
    if not (np.isfinite(a) and np.isfinite(b)):
        raise ValueError("a and b must be finite.")
    if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or n < 1:
        raise ValueError(f"n must be an integer >= 1, got {n}.")

    x = np.linspace(a, b, int(n) + 1)
    y = np.asarray(f(x), dtype=float)
    h = (b - a) / n
    return float(h * (0.5 * y[0] + np.sum(y[1:-1]) + 0.5 * y[-1]))


def composite_simpson(f, a, b, n):
    """Composite Simpson's rule (Burden & Faires Algorithm 4.1).

    Parameters
    ----------
    f : callable
        Integrand accepting a NumPy array of nodes.
    a : float
        Lower limit of integration.
    b : float
        Upper limit of integration.
    n : int
        Even number of equal subintervals (``n >= 2``).

    Returns
    -------
    float
        Approximate integral of ``f`` over ``[a, b]``.

    Raises
    ------
    ValueError
        If ``n < 2``, ``n`` is odd, or ``a`` or ``b`` is not finite.

    Examples
    --------
    >>> round(composite_simpson(np.sin, 0.0, np.pi, 64), 10)
    2.0000000645
    """
    if not (np.isfinite(a) and np.isfinite(b)):
        raise ValueError(f"a and b must be finite.")
    if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or n < 2:
        raise ValueError(f"n must be an integer >= 2, got {n}.")
    if n % 2 != 0:
        raise ValueError(f"n must be even, got odd n={n}.")

    x = np.linspace(a, b, int(n) + 1)
    y = np.asarray(f(x), dtype=float)
    h = (b - a) / n
    return float((h / 3.0) * (y[0] + 4.0 * np.sum(y[1:-1:2]) + 2.0 * np.sum(y[2:-2:2]) + y[-1]))


def _check_xy(x, y):
    """Validate and convert tabulated 1D arrays x and y.

    Parameters
    ----------
    x : array_like
        Strictly increasing 1D x-values (at least 2 finite points).
    y : array_like
        1D y-values matching the length of ``x`` (finite).

    Returns
    -------
    tuple of (ndarray, ndarray)
        Validated float arrays ``(x, y)``.

    Raises
    ------
    ValueError
        If arrays are not 1D, lengths mismatch, fewer than 2 points,
        non-finite values exist, or ``x`` is not strictly increasing.

    Examples
    --------
    >>> x_arr, y_arr = _check_xy([0, 1], [2, 4])
    >>> x_arr.tolist(), y_arr.tolist()
    ([0.0, 1.0], [2.0, 4.0])
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.ndim != 1 or y.ndim != 1:
        raise ValueError("x and y must be 1D.")
    if len(x) != len(y):
        raise ValueError(f"Mismatched lengths: len(x)={len(x)} != len(y)={len(y)}.")
    if len(x) < 2:
        raise ValueError(f"Fewer than 2 points: got {len(x)}.")
    if not (np.all(np.isfinite(x)) and np.all(np.isfinite(y))):
        raise ValueError("x and y must be finite.")
    non_increasing = np.where(np.diff(x) <= 0.0)[0]
    if len(non_increasing) > 0:
        i = int(non_increasing[0])
        raise ValueError(f"x not strictly increasing at index {i}: x[{i}]={x[i]} >= x[{i+1}]={x[i+1]}.")
    return x, y


def trapezoid_data(x, y):
    """Trapezoidal rule for tabulated data with variable spacing.

    Parameters
    ----------
    x : array_like
        Strictly increasing x-values (at least 2 points).
    y : array_like
        Corresponding y-values.

    Returns
    -------
    float
        Approximate integral from ``x[0]`` to ``x[-1]``.

    Raises
    ------
    ValueError
        If lengths mismatch, fewer than 2 points, or ``x`` is not strictly increasing.

    Examples
    --------
    >>> trapezoid_data([0.0, 1.0, 3.0], [0.0, 1.0, 9.0])
    10.5
    """
    x, y = _check_xy(x, y)
    return float(np.sum(0.5 * np.diff(x) * (y[:-1] + y[1:])))


def simpson_data(x, y, spacing_rtol=1e-9):
    """Simpson's rule for tabulated data that is equally spaced in pieces.

    Splits the table into runs of equal spacing; on each run applies composite
    Simpson to an even number of panels and the trapezoidal rule to any single
    leftover panel.

    Parameters
    ----------
    x : array_like
        Strictly increasing x-values (at least 2 points).
    y : array_like
        Corresponding y-values.
    spacing_rtol : float, optional
        Relative tolerance for matching equal panel widths (default ``1e-9``).

    Returns
    -------
    dict
        ``{"value": float, "runs": list of (x_start, x_end, h, n_panels), "leftover": int}``.

    Raises
    ------
    ValueError
        If ``x`` and ``y`` fail validation or ``spacing_rtol < 0``.

    Examples
    --------
    >>> res = simpson_data([0.0, 1.0, 2.0, 4.0], [0.0, 1.0, 4.0, 16.0])
    >>> round(res["value"], 6), res["leftover"], len(res["runs"])
    (22.666667, 1, 2)
    """
    if spacing_rtol < 0:
        raise ValueError("spacing_rtol must be non-negative.")
    x, y = _check_xy(x, y)
    interval_widths = np.diff(x)

    runs = []
    total = 0.0
    leftover = 0
    run_start = 0

    while run_start < len(interval_widths):
        run_end = run_start + 1
        while run_end < len(interval_widths) and math.isclose(
            interval_widths[run_end], interval_widths[run_start], rel_tol=spacing_rtol, abs_tol=0.0
        ):
            run_end += 1

        n_intervals = run_end - run_start
        h_run = float((x[run_end] - x[run_start]) / n_intervals)
        runs.append((float(x[run_start]), float(x[run_end]), h_run, n_intervals))

        n_simpson_intervals = n_intervals - (n_intervals % 2)
        if n_simpson_intervals >= 2:
            y_simpson = y[run_start : run_start + n_simpson_intervals + 1]
            h_simpson = (x[run_start + n_simpson_intervals] - x[run_start]) / n_simpson_intervals
            total += (h_simpson / 3.0) * (
                y_simpson[0]
                + 4.0 * np.sum(y_simpson[1:-1:2])
                + 2.0 * np.sum(y_simpson[2:-2:2])
                + y_simpson[-1]
            )

        if n_intervals % 2 == 1:
            total += 0.5 * interval_widths[run_end - 1] * (y[run_end - 1] + y[run_end])
            leftover += 1

        run_start = run_end

    return {"value": float(total), "runs": runs, "leftover": leftover}


if __name__ == "__main__":
    i2_exact = 0.5 * math.sqrt(math.pi) * math.erf(1.0)
    tests = [
        ("I1: int_0^pi sin(x) dx", np.sin, 0.0, math.pi, 2.0, r"$I_1 = \int_0^\pi \sin x\,dx$"),
        ("I2: int_0^1 exp(-x^2) dx", lambda x: np.exp(-(x**2)), 0.0, 1.0, i2_exact, r"$I_2 = \int_0^1 e^{-x^2}\,dx$"),
        ("I3: int_0^1 sqrt(x) dx", np.sqrt, 0.0, 1.0, 2.0 / 3.0, r"$I_3 = \int_0^1 \sqrt{x}\,dx$"),
    ]

    # (i) Validation at n = 64
    print("=== (i) Validation (n = 64) ===")
    print(f"{'Integral':<26} {'Trap Value':>16} {'Trap Err':>12} {'Simp Value':>16} {'Simp Err':>12} {'Evals':>7}")
    for name, func, a, b, exact, _ in tests:
        cf_t = CountedFunction(func)
        cf_s = CountedFunction(func)
        vt = composite_trapezoid(cf_t, a, b, 64)
        vs = composite_simpson(cf_s, a, b, 64)
        print(f"{name:<26} {vt:16.12f} {abs(vt - exact):12.3e} {vs:16.12f} {abs(vs - exact):12.3e} {cf_t.count:7d}")

    # (ii) Order of convergence
    print("\n=== (ii) Order of Convergence (n = 2 .. 1024) ===")
    ns = np.array([2**k for k in range(1, 11)])
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5), constrained_layout=True)
    fit_slices = [slice(1, 6), slice(1, 6), slice(2, 8)]

    for (name, func, a, b, exact, title), ax, sl in zip(tests, axes, fit_slices):
        hs = (b - a) / ns
        err_t = np.array([abs(composite_trapezoid(func, a, b, int(n)) - exact) for n in ns])
        err_s = np.array([abs(composite_simpson(func, a, b, int(n)) - exact) for n in ns])

        p_t = np.polyfit(np.log(hs[sl]), np.log(err_t[sl]), 1)[0]
        p_s = np.polyfit(np.log(hs[sl]), np.log(err_s[sl]), 1)[0]
        print(f"{name:<26} p_trap = {p_t:.4f}, p_simp = {p_s:.4f}")

        ax.loglog(hs, err_t, "o-", label=f"Trapezoid (p={p_t:.2f})")
        ax.loglog(hs, err_s, "s-", label=f"Simpson (p={p_s:.2f})")
        ax.set_title(title)
        ax.set_xlabel("step size h ")
        ax.set_ylabel("absolute error")
        ax.grid(True, which="both", ls="--", alpha=0.4)
        ax.legend()

    fig.savefig("convergence.png", dpi=150)
    plt.close(fig)

    # (iii) Exactness on [0, 2] with n = 2
    print("\n=== (iii) Exactness (n = 2 on [0, 2]) ===")
    s_x3 = composite_simpson(lambda x: x**3, 0.0, 2.0, 2)
    s_x4 = composite_simpson(lambda x: x**4, 0.0, 2.0, 2)
    print(f"x^3: Simpson = {s_x3:.12f}, Exact = 4.000000000000, Err = {abs(s_x3 - 4.0):.3e}")
    print(f"x^4: Simpson = {s_x4:.12f}, Exact = 6.400000000000, Err = {abs(s_x4 - 6.4):.3e}")
