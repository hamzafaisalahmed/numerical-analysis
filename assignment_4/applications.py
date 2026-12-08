import numpy as np
import scipy as sp
from pathlib import Path
import matplotlib.pyplot as plt
from newton_cotes import composite_simpson,composite_trapezoid,CountedFunction, trapezoid_data , simpson_data
from bisection_method import bisection

#Application A
#consts given in Q
L = 0.994
G = 9.81
T0 = np.pi * 2 * np.sqrt(L/G)
maxError = 10**-10
#other consts
secondsInDay = 60*60*24
def k(theta0):
    """Compute the modulus k = sin(theta0 / 2) used in the period integral.

    Parameters:
        theta0 (float or ndarray): Amplitude in radians.

    Returns:
        float or ndarray: The value sin(theta0 / 2).

    Raises:
        None.  

    Example:
        >>> k(np.pi)
        1.0
    """
    return np.sin(theta0/2)

def K(k):
    """Build the integrand of the complete elliptic integral K(k).

    Parameters:
        k (float): |k| < 1

    Returns:
        callable: A function f(phi) that accepts a float or ndarray phi.

    Raises:
        ValueError: If |k| >= 1.    
    
    Example:
        >>> K(0)(0.5)
        1.0
    """
    if (np.abs(k) >= 1):
        raise ValueError(f"|k| must be less than 1, got {k}.")
    return lambda x : 1/np.sqrt(1-((k**2)*(np.sin(x))**2))

def TWithNS(theta0, n):
    """Compute the pendulum period using composite Simpson's rule with n intervals.

    Parameters:
        theta0 (float): Amplitude in radians.
        n (int): Number of intervals. Must be even.

    Returns:
        float: Period in seconds.

    Raises:
        ValueError: If n is odd or less than 2.

    Notes:
        Uses the global constants L and G.

    Example:
        >>> TWithNS(toRadian(10), 8)   # about 2.0039
    """
    return 4*np.sqrt(L/G)*composite_simpson(K(k(theta0)), 0, np.pi/2,n)

def toRadian(deg):
    """Convert an angle from degrees to radians.

    Parameters:
        deg (float or ndarray): Angle in degrees.

    Returns:
        float or ndarray: Angle in radians.

    Raises:
        None.

    Example:
        >>> toRadian(180)
        3.141592653589793
    """
    return np.deg2rad(deg)

def T(theta, verbose = False):
    """Compute the pendulum period, refining until Simpson's rule converges.

    Parameters:
        theta (float): Amplitude in degrees.
        verbose (bool, optional): If True, print n, T, T/T0 and the change
            for each step. Default is False.

    Returns:
        float: Period in seconds.

    Raises:
        None
                
    Notes:
        Uses the global tolerance maxError (1e-10 at the time of part (a)
        and (c)). 

    Example:
        >>> T(10)   # about 2.0039 (T0 is about 2.0000)
    """
    n=2
    error = 10000
    curr = TWithNS(toRadian(theta),n)
    if (verbose):
        print(f"{theta:>6} {n:>6} {curr:>14.10f} {curr/T0:>14.10f} {'-':>12}")
    
    while (error > maxError):
        prev = curr
        n*=2
        curr = TWithNS(toRadian(theta),n)
        error = np.abs(curr - prev)
        if (verbose):
            print(f"{theta:>6} {n:>6} {curr:>14.10f} {curr/T0:>14.10f} {error:>12.3e}")

    if (verbose):
        print(f"Final n for angle {theta}: {n}\n")
    return curr

if __name__ == "__main__":
    print("\n========================APPLICATION A========================\n")

    print("Part (a)\n")

    thetas = [5, 10, 20, 30, 45, 60, 90, 120, 150, 170, 179]
    print(f"{'theta':>6} {'n':>6} {'T':>14} {'T/T0':>14} {'error':>12}")


    dataA = []
    for theta in thetas:
        dataA.append([theta,(T(theta,True)/T0-1) * 100])

    xplot = []
    yplot = []
    for data in dataA:
        xplot.append(data[0])
        yplot.append(data[1])
    xplot = np.array(xplot)
    yplot = np.array(yplot)

    plt.yscale("log")
    plt.plot(xplot, yplot, 'o-', label="T exceeding T0 at θ")
    plt.xlabel("amplitude θ0 (degrees)")
    plt.ylabel("% by which T exceeds T0 (log scale)")
    plt.legend()
    plt.grid(True)
    plt.savefig("part_A_a.png")
    plt.close()





def timeLost(theta):
    """Compute how many seconds per day the clock loses at a given amplitude.

    Parameters:
        theta (float): Amplitude in degrees.

    Returns:
        float: Seconds lost per day. Positive means the clock runs slow.

    Raises:
        None

    Example:
        >>> timeLost(10)   # about 164.5 seconds per day
    """
    #T is real time, T0 is theoretical
    #T : real time per swing
    #T0 : theoretical time per swing
    return secondsInDay - (T0/T(theta,False))*secondsInDay 

if __name__ == "__main__":
    print("part (b)\n")
    delT10 = timeLost(10)
    delT4 = timeLost(4)
    print(f"at theta = 10 degrees, the clock loses {delT10} seconds per day")
    print(f"at theta = 4 degrees, the clock loses {delT4} seconds per day\n")

    print(f"Time lost during week if theta = 10 is {delT10*7} seconds, or {delT10*7/60} mins")
    print("The customer is likely to notice this\n")

    print(f"Time lost during week if theta = 4 is {delT4*7} seconds, or {delT4*7/60} mins")
    print("The customer is less likely to notice this\n")

    print("\npart (c)\n")
    #T = T0 + error
    #error = T-T0
    #(T-T0)/T0 = 0.01
    #T = 1.01T0
    #T/T0 = 1.01
    #can use bisection to find theta in eq T(theta)/T0 - 1.01 = 0
    a = 0.01
    b = 179
    bisectionResult = bisection(lambda t : T(t)/T0 - 1.01,a,b,tol = 0.01, verbose = True)
    print(bisectionResult["root"])
    # Integration error must be much smaller than the bisection tolerance so that bisection's error
    # is the main source of error. Otherwise, bracketing might take an interval it shouldn't, which can give a worse approximation.
def K_with_trapezoid(theta, a, b, tol, verbose = False, n = 1):
    """Find how many evaluations the composite trapezoid rule needs for K.

    Parameters:
        theta (float): Amplitude in degrees.
        a (float): Lower limit of integration.
        b (float): Upper limit of integration.
        tol (float): Target relative error.
        verbose (bool, optional): If True, print n, K and the relative
            error at each step. Default is False.
        n (int, optional): Starting number of intervals. Default is 1.

    Returns:
        tuple: (evaluations, error), where evaluations is the total number
        of integrand calls (cumulative across doublings) and error is the
        final relative error.

    Raises:
        ValueError: If n is less than 1.

    Notes:
        scipy's quad is used for reference only.

    Example:
        >>> K_with_trapezoid(179, 0, np.pi/2, 1e-6, n=16)   # about (1014, 1.7e-09)
    """
    exact = sp.integrate.quad(K(k(toRadian(theta))),a,b)[0] #used for reference only
    t = CountedFunction(K(k(toRadian(theta))))
    func = lambda N : composite_trapezoid(t, a,b,N)
    curr = func(n)
    error = np.abs(exact-curr)/np.abs(exact)
    if (verbose):
        print(f"{'theta':>6} {'n':>6} {'K(k)':>14} {'error':>12}")
        print(f"{theta:>6} {n:>6} {curr:>14.10f} {error:>12}")
    while (error > tol):
        n*=2
        curr = func(n)
        error = np.abs(exact-curr)/np.abs(exact)
        if (verbose):
            print(f"{theta:>6} {n:>6} {curr:>14.10f} {error:>12}")    
    if (verbose):
        print(f"Final n for angle {theta}: {n}\n")
    return t.count,error

def K_with_simpson(theta, a, b, tol, verbose = False, n = 2):
    """Find how many evaluations composite Simpson's rule needs for K.

    Parameters:
        theta (float): Amplitude in degrees.
        a (float): Lower limit of integration.
        b (float): Upper limit of integration.
        tol (float): Target relative error.
        verbose (bool, optional): If True, print n, K and the relative
            error at each step. Default is False.
        n (int, optional): Starting number of intervals. Must be even.
            Default is 2.

    Returns:
        tuple: (evaluations, error), where evaluations is the total number
        of integrand calls (cumulative across doublings) and error is the
        final relative error.

    Raises: 
        ValueError: If n is odd or less than 2.

    Notes:
        scipy's quad is used for reference only.

    Example:
        >>> K_with_simpson(179, 0, np.pi/2, 1e-6, n=16)   # about (2039, 5.5e-10)
    """
    exact = sp.integrate.quad(K(k(toRadian(theta))),a,b)[0] #used for reference only
    t = CountedFunction(K(k(toRadian(theta))))
    func = lambda N : composite_simpson(t, a,b,N)
    curr = func(n)
    error = np.abs(exact-curr)/np.abs(exact)
    if (verbose):
        print(f"{'theta':>6} {'n':>6} {'K(k)':>14} {'error':>12}")
        print(f"{theta:>6} {n:>6} {curr:>14.10f} {error:>12}")    
    while (error > tol):
        n*=2
        curr = func(n)
        error = np.abs(exact-curr)/np.abs(exact)
        if (verbose):
            print(f"{theta:>6} {n:>6} {curr:>14.10f} {error:>12}")
    if (verbose):
        print(f"Final n for angle {theta}: {n}\n")
    return t.count,error

if __name__ == "__main__":
    print("\npart (d)\n")
    TD = 179 #theta for part D
    TR = 10 #theta for reference
    n = 16
    maxError = 10**-6
    a = 0
    b = np.pi/2

    trapezoid = K_with_trapezoid(TD, a, b, maxError, True, n)
    simpson = K_with_simpson(TD, a, b, maxError, True, n)
    print(f"for theta = 179 degrees and initial n = 16:")
    print(f"composite trapezoid takes {trapezoid[0]} evaluations, rel error = {trapezoid[1]}")
    print(f"composite simpson needs {simpson[0]} evaluations, rel error = {simpson[1]}")


    trapezoid = K_with_trapezoid(TR, a, b, maxError, False, n)
    simpson = K_with_simpson(TR, a, b, maxError, False, n)

    xplot = np.linspace(a,b,1000)
    yplotTD = K(k(toRadian(TD)))(xplot)
    yplotTR = K(k(toRadian(TR)))(xplot)
    plt.plot(xplot, yplotTD, '-', label=r'$\theta_0 = 179^\circ$')
    plt.plot(xplot, yplotTR, '-', label=r'$\theta_0 = 10^\circ$')
    plt.xlabel("φ (rad)")
    plt.ylabel("f(φ) no units")
    plt.legend()
    plt.grid(True)
    plt.savefig("part_A_d.png")
    plt.close()

    xplot = np.linspace(b-0.05,b,1000)
    yplotTD = K(k(toRadian(TD)))(xplot)
    yplotTR = K(k(toRadian(TR)))(xplot)
    plt.plot(xplot, yplotTD, '-', label=r'$\theta_0 = 179^\circ$')
    plt.plot(xplot, yplotTR, '-', label=r'$\theta_0 = 10^\circ$')
    plt.xlabel("φ (rad)")
    plt.ylabel("f(φ) no units")
    plt.legend()
    plt.grid(True)
    plt.savefig("part_A_d_zoomed.png")
    plt.close()
    #for the error in trapezoid we need second derivative so that means we get f'b - f'a. Since both are 0, 
    #the error term for trapezoidal cancels out (in theory) so reaches the desired accuracy quickly.
    # Simpson is built to cancel the h^2 term of the trapezoid error. That term is
    # already zero here, so the error is dominated by the T(2h) term
    # It therefore behaves like a trapezoid rule with half the points, and needs
    # about twice as many evaluations for the same accuracy.

# APPLICATION B

def cardiac_output(t, c, dose_mg=5.0):
    """Compute cardiac output from dye-dilution concentration measurements.

    Uses both ``trapezoid_data`` and ``simpson_data`` to integrate the
    arterial concentration curve ``c(t)`` and evaluates
    ``CO = 60 * dose_mg / integral(c(t) dt)``.

    Parameters
    ----------
    t : array_like
        Strictly increasing measurement times in seconds.
    c : array_like
        Measured dye concentrations in mg/L at times ``t``.
    dose_mg : float, optional
        Injected dye mass in mg (default ``5.0``).

    Returns
    -------
    dict
        ``{"I_trap": float, "CO_trap": float, "I_simp": float, "CO_simp": float, "runs": list, "leftover": int}``
        containing the integral estimates (mg*s/L), cardiac output estimates
        (L/min), detected equal-spacing runs, and leftover trapezoidal panels.

    Raises
    ------
    ValueError
        If ``dose_mg`` is not finite and positive, if ``t`` and ``c`` fail
        tabulated-data validation, or if either integral estimate is <= 0.

    Examples
    --------
    >>> res = cardiac_output([0.0, 1.0, 2.0], [0.0, 5.0, 0.0], dose_mg=5.0)
    >>> round(res["I_trap"], 4), round(res["CO_trap"], 4)
    (5.0, 60.0)
    """
    if not np.isfinite(dose_mg) or dose_mg <= 0:
        raise ValueError(f"dose_mg must be finite and positive, got {dose_mg}.")

    I_trap = trapezoid_data(t, c)
    simp_res = simpson_data(t, c)
    I_simp = simp_res["value"]

    if I_trap <= 0 or I_simp <= 0:
        raise ValueError(
            f"Concentration integral must be positive to compute CO; got I_trap={I_trap}, I_simp={I_simp}."
        )

    CO_trap = 60.0 * float(dose_mg) / I_trap
    CO_simp = 60.0 * float(dose_mg) / I_simp

    return {
        "I_trap": I_trap,
        "CO_trap": CO_trap,
        "I_simp": I_simp,
        "CO_simp": CO_simp,
        "runs": simp_res["runs"],
        "leftover": simp_res["leftover"],
    }


def rounding_error_bound(t, rounding_step=0.01):
    """Bound the maximum integral error caused by uniform rounding of readings.

    For any linear quadrature rule on ``[t[0], t[-1]]`` with non-negative
    weights summing to ``t[-1] - t[0]`` (such as composite trapezoid and
    piecewise composite Simpson), rounding each reading to ``rounding_step``
    introduces at most ``0.5 * rounding_step`` error per sample, so
    ``|delta I| <= 0.5 * rounding_step * (t[-1] - t[0])``.

    Parameters
    ----------
    t : array_like
        Strictly increasing 1D array of sample times.
    rounding_step : float, optional
        Measurement rounding resolution (default ``0.01``).

    Returns
    -------
    float
        Upper bound on the absolute integral error due to rounding.

    Raises
    ------
    ValueError
        If ``t`` is not a finite strictly increasing 1D array with at least
        2 points, or if ``rounding_step`` is negative or not finite.

    Examples
    --------
    >>> rounding_error_bound([0.0, 12.0, 24.0], rounding_step=0.01)
    0.12
    """
    t = np.asarray(t, dtype=float)
    if t.ndim != 1:
        raise ValueError("t must be a 1D array.")
    if len(t) < 2:
        raise ValueError(f"t must contain at least 2 points, got {len(t)}.")
    if not np.all(np.isfinite(t)):
        raise ValueError("t must contain only finite values.")
    if not np.all(np.diff(t) > 0.0):
        raise ValueError("t must be strictly increasing.")
    if not np.isfinite(rounding_step) or rounding_step < 0.0:
        raise ValueError(f"rounding_step must be finite and non-negative, got {rounding_step}.")

    return float(0.5 * rounding_step * (t[-1] - t[0]))


def run_application_b():
    """Execute all tasks for Application B (Cardiology: Cardiac Output).
    
    Parameters
    ----------
    None

    Returns
    -------
    None

    Raises
    ------
    ValueError
        From cardiac_output if the data fail validation.

    Examples
    --------
    >>> run_application_b()

    """
    D = 5.0
    t_cardiac = np.array(
        [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 16, 18, 20, 22, 24],
        dtype=float,
    )
    c_cardiac = np.array(
        [
            0.00, 0.00, 0.00, 2.42, 5.96, 7.79, 7.85, 6.87, 5.49, 4.12,
            2.96, 2.05, 1.39, 0.59, 0.24, 0.09, 0.03, 0.01, 0.00,
        ],
        dtype=float,
    )

    print("\n========================APPLICATION B========================\n")

    # Part (a)
    print("Part (a): Cardiac output with trapezoid_data and simpson_data")
    res = cardiac_output(t_cardiac, c_cardiac, dose_mg=D)
    print(f"{'Method':<16} {'Integral (mg*s/L)':>18} {'CO (L/min)':>14}")
    print("-" * 50)
    print(f"{'trapezoid_data':<16} {res['I_trap']:18.4f} {res['CO_trap']:14.4f}")
    print(f"{'simpson_data':<16} {res['I_simp']:18.4f} {res['CO_simp']:14.4f}")
    print("\nRuns detected by simpson_data:")
    for idx, (x_start, x_end, h_run, n_panels) in enumerate(res["runs"], start=1):
        print(
            f"  Run {idx}: [{x_start:.1f}, {x_end:.1f}] s, h = {h_run:.1f} s, "
            f"n_panels = {n_panels}"
        )
    print(f"Leftover trapezoidal panels: {res['leftover']}\n")

    # Part (b)
    print("Part (b): Erroneous uniform 1 s spacing assumption")
    t_wrong = np.arange(len(c_cardiac), dtype=float)
    res_wrong = cardiac_output(t_wrong, c_cardiac, dose_mg=D)
    err_trap_pct = (res_wrong["CO_trap"] - res["CO_trap"]) / res["CO_trap"] * 100.0
    err_simp_pct = (res_wrong["CO_simp"] - res["CO_simp"]) / res["CO_simp"] * 100.0
    print(
        f"  trapezoid_data -> I = {res_wrong['I_trap']:.4f} mg*s/L, "
        f"CO = {res_wrong['CO_trap']:.4f} L/min (error = {err_trap_pct:+.2f}%)"
    )
    print(
        f"  simpson_data   -> I = {res_wrong['I_simp']:.4f} mg*s/L, "
        f"CO = {res_wrong['CO_simp']:.4f} L/min (error = {err_simp_pct:+.2f}%)"
    )
    print(
        "  Clinical note: Here ~6.06 vs ~6.27 L/min both fall inside the normal 4-8 L/min "
        "range, but for a borderline/low-CO patient with a slow washout tail, compressing "
        "the 2 s tail to 1 s would overestimate CO more strongly and could alter treatment.\n"
    )

    # Part (c)
    print("Part (c): Why composite_simpson(f, a, b, n) cannot be used directly")
    print(
        "  composite_simpson requires an analytical callable f(x) evaluable at arbitrary "
        "uniform nodes on [0, 24], whereas we only have discrete sensor readings with a "
        "spacing change from 1 s to 2 s at t = 12 s. simpson_data handles piecewise-uniform "
        "tables automatically. We cannot halve the spacing retroactively because no physical "
        "measurements exist between the recorded timestamps.\n"
    )

    # Part (d)
    print("Part (d): Rounding error bound (0.01 mg/L resolution)")
    delta_I = rounding_error_bound(t_cardiac, rounding_step=0.01)
    diff_I = abs(res["I_trap"] - res["I_simp"])
    diff_CO = abs(res["CO_trap"] - res["CO_simp"])
    delta_CO = 60.0 * D * delta_I / (res["I_simp"] ** 2)
    print(f"  Max integral rounding bound (|delta I|): {delta_I:.4f} mg*s/L")
    print(f"  Corresponding CO uncertainty (approx):  +/- {delta_CO:.4f} L/min")
    print(f"  |I_trap - I_simp| = {diff_I:.4f} mg*s/L, |CO_trap - CO_simp| = {diff_CO:.4f} L/min")
    print(
        "  Conclusion: Since |I_trap - I_simp| < |delta I| (0.0850 < 0.1200 mg*s/L), "
        "the difference between trapezoid and Simpson is smaller than the worst-case "
        "rounding uncertainty and is not meaningful.\n"
    )

if __name__ == "__main__":
    run_application_b()


# APPLICATION C

def load_data(path): 
    """Read the solar power log from a CSV file.

    The file must have a header row with the columns ``t_hours`` and ``P_kW``.

    Parameters
    ----------
    path : str or pathlib.Path
        Location of the CSV file.

    Returns
    -------
    tuple of (ndarray, ndarray)
        ``(t, P)`` where ``t`` is time in hours and ``P`` is power in kW.

    Raises
    ------
    FileNotFoundError
        If ``path`` does not exist.
    ValueError
        If the columns ``t_hours`` or ``P_kW`` are missing from the header.

    Examples
    --------
    >>> t, P = load_data("solar_power.csv")
    >>> len(t) == len(P)
    True
    """
    data = np.genfromtxt(path, delimiter=",", names=True)
    return data["t_hours"], data["P_kW"]

def daily_energy(t, P):
    """Estimate the daily energy E = integral of P(t) dt from sampled power.

    Applies both the trapezoidal rule and Simpson's rule to the same samples.

    Parameters
    ----------
    t : array_like
        Strictly increasing sample times in hours.
    P : array_like
        Power readings in kW at the times ``t``.

    Returns
    -------
    dict
        ``{"Trap": float, "Simp": float, "runs": list, "leftover": int}``
        where ``Trap`` and ``Simp`` are the energies in kWh, ``runs`` lists the
        equally spaced stretches found by ``simpson_data`` as
        ``(x_start, x_end, h, n_panels)``, and ``leftover`` counts panels
        integrated with the trapezoidal rule because a run had an odd number
        of panels.

    Raises
    ------
    ValueError
        If ``t`` and ``P`` fail the validation in ``newton_cotes._check_xy``.

    Examples
    --------
    >>> res = daily_energy([0.0, 1.0, 2.0], [0.0, 2.0, 0.0])
    >>> res["Trap"], res["Simp"]
    (2.0, 2.6666666666666665)
    """
    E_trap = trapezoid_data(t,P)
    E_simp = simpson_data(t,P)

    return {"Trap" : E_trap , "Simp" : E_simp["value"] , "runs": E_simp["runs"], "leftover": E_simp["leftover"]}             

if __name__ == "__main__":
    print("\n========================APPLICATION C========================\n")


    HERE = Path(__file__).parent
    t, P = load_data(HERE / "solar_power.csv")

    r15 = daily_energy(t,P) #15 Minute 
    r30 = daily_energy(t[::2],P[::2]) #30 Minute 

    t_hr = np.array([6,7,8,9,10,11,12,13,14,15,16,17,18,19,20], float)
    P_hr = np.array([0.00,1.00,2.44,3.73,4.78,2.55,5.94,5.97,2.06,4.93,3.84,2.67,1.25,0.00,0.00])
    r60 = daily_energy(t_hr, P_hr) # Hourly

    #Printing the table for trapzoid and Simpson 
    rows = [
        ("Trapezoid", "Hourly (60 min)", r60["Trap"]),
        ("Trapezoid", "30 min",          r30["Trap"]),
        ("Trapezoid", "15 min",          r15["Trap"]),
        ("Simpson",   "Hourly (60 min)", r60["Simp"]),
        ("Simpson",   "30 min",          r30["Simp"]),
        ("Simpson",   "15 min",          r15["Simp"]),
    ]
    print("PART (A & B): Energy of the hourly , 30 Minute and 15 Minute")

    print(f"{'Rule':<12}{'Sampling':<18}{'E (kWh)':>12}")
    print("-" * 42)
    for rule, sampling, E in rows:
        print(f"{rule:<12}{sampling:<18}{E:12.4f}")

    #Part C ERROR

    Energy_15 = r15["Trap"] # Best Estimate
    Energy_60 = r60["Trap"]

    Missed_Energy = Energy_15 - Energy_60
    Missed_Month = 30*Missed_Energy
    print("\n" + "=" * 52)
    print("PART (c): Energy missed by the hourly app")
    print("=" * 52)
    print(f"Reference E (15-min, Trapezoid) : {Energy_15:8.4f} kWh/day")
    print(f"Hourly app E (Trapezoid)        : {Energy_60:8.4f} kWh/day")
    print(f"Missed per day                  : {Missed_Energy:8.4f} kWh")
    print(f"Missed per month (30 days)      : {Missed_Month:8.4f} kWh")
    print(f"Missed as % of reference        : {100 * Missed_Energy / Energy_15:8.2f} %")

    # Rule: same data, change the rule
    Differnce_15_trap_simp = abs(r15["Simp"] - r15["Trap"])
    Differnce_30_trap_simp = abs(r30["Simp"] - r30["Trap"])
    Differnce_60_trap_simp = abs(r60["Simp"] - r60["Trap"])

    # Sampling effect: same rule, change the data
    Difference_Trap  = abs(r15["Trap"] - r60["Trap"])
    Difference_Simp  = abs(r15["Simp"] - r60["Simp"])

    print("\nEffect of changing the RULE (Simpson vs Trapezoid, same data):")
    print(f"  Hourly data : {Differnce_60_trap_simp:.4f} kWh")
    print(f"  30-min data : {Differnce_30_trap_simp:.4f} kWh")
    print(f"  15-min data : {Differnce_15_trap_simp:.4f} kWh")

    print("\nEffect of changing the SAMPLING (15-min vs hourly, same rule):")
    print(f"  Trapezoid   : {Difference_Trap:.4f} kWh")
    print(f"  Simpson     : {Difference_Simp:.4f} kWh")


    # Plotting the graphs 
    plt.figure(figsize=(9, 5))
    plt.plot(t, P, "-", color="tab:blue", label="15-min log")
    plt.plot(t_hr, P_hr, "o--", color="tab:red", label="Hourly readings")
    plt.xlabel("Time t (hours)")
    plt.ylabel("Power P (kW)")
    plt.title("Solar power output: 15-minute log vs hourly readings")
    plt.xlim(0, 24)
    plt.xticks(range(0, 25, 2))
    plt.grid(True, linestyle="--", alpha=0.5)
    plt.legend()
    plt.tight_layout()
    plt.savefig("solar_plot.png", dpi=150)
    plt.close()