import numpy as np
import scipy as sp
import matplotlib.pyplot as plt
from newton_cotes import composite_simpson,composite_trapezoid,CountedFunction
from bisection_method import bisection

#Application A
print("\n========================APPLICATION A========================\n")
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

    Example:
        >>> K(0)(0.5)
        1.0
    """
    return lambda x : 1/np.sqrt(1-((k**2)*(np.sin(x))**2))

def TWithNS(theta0, n):
    """Compute the pendulum period using composite Simpson's rule with n intervals.

    Parameters:
        theta0 (float): Amplitude in radians.
        n (int): Number of intervals. Must be even.

    Returns:
        float: Period in seconds.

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

    Example:
        >>> toRadian(180)
        3.141592653589793
    """
    return np.deg2rad(deg)


print("Part (a)\n")

thetas = [5, 10, 20, 30, 45, 60, 90, 120, 150, 170, 179]
print(f"{'theta':>6} {'n':>6} {'T':>14} {'T/T0':>14} {'error':>12}")
def T(theta, verbose = False):
    """Compute the pendulum period, refining until Simpson's rule converges.

    Parameters:
        theta (float): Amplitude in degrees.
        verbose (bool, optional): If True, print n, T, T/T0 and the change
            for each step. Default is False.

    Returns:
        float: Period in seconds.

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


print("part (b)\n")


def timeLost(theta):
    """Compute how many seconds per day the clock loses at a given amplitude.

    Parameters:
        theta (float): Amplitude in degrees.

    Returns:
        float: Seconds lost per day. Positive means the clock runs slow.

    Example:
        >>> timeLost(10)   # about 164.5 seconds per day
    """
    #T is real time, T0 is theoretical
    #T : real time per swing
    #T0 : theoretical time per swing
    return secondsInDay - (T0/T(theta,False))*secondsInDay 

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
print("\npart (d)\n")


TD = 179 #theta for part D
TR = 10 #theta for reference
n = 16
maxError = 10**-6
a = 0
b = np.pi/2
def K_with_trapezoid(theta,verbose = False, n = 1):
    """Find how many evaluations the composite trapezoid rule needs for K.

    Parameters:
        theta (float): Amplitude in degrees.
        verbose (bool, optional): If True, print n, K and the relative
            error at each step. Default is False.
        n (int, optional): Starting number of intervals. Default is 1.

    Returns:
        tuple: (evaluations, error), where evaluations is the total number
        of integrand calls (cumulative across doublings) and error is the
        final relative error.

    Notes:
        Uses the globals a, b (integration limits) and maxError (1e-6 in
        part (d)). quad is for reference only.

    Example:
        >>> K_with_trapezoid(179, n=16)   # about (1014, 1.7e-09)
    """
    exact = sp.integrate.quad(K(k(toRadian(theta))),a,b)[0] #used for reference only
    t = CountedFunction(K(k(toRadian(theta))))
    func = lambda N : composite_trapezoid(t, a,b,N)
    curr = func(n)
    error = np.abs(exact-curr)/np.abs(exact)
    if (verbose):
        print(f"{'theta':>6} {'n':>6} {'K(k)':>14} {'error':>12}")
        print(f"{theta:>6} {n:>6} {curr:>14.10f} {error:>12}")
    while (error > maxError):
        n*=2
        curr = func(n)
        error = np.abs(exact-curr)/np.abs(exact)
        if (verbose):
            print(f"{theta:>6} {n:>6} {curr:>14.10f} {error:>12}")    
    if (verbose):
        print(f"Final n for angle {theta}: {n}\n")
    return t.count,error

def K_with_simpson(theta,verbose = False, n = 2):
    """Find how many evaluations composite Simpson's rule needs for K.

    Parameters:
        theta (float): Amplitude in degrees.
        verbose (bool, optional): If True, print n, K and the relative
            error at each step. Default is False.
        n (int, optional): Starting number of intervals. Must be even.
            Default is 2.

    Returns:
        tuple: (evaluations, error), where evaluations is the total number
        of integrand calls (cumulative across doublings) and error is the
        final relative error.

    Notes:
        Uses the globals a, b (integration limits) and maxError (1e-6 in
        part (d)). quad is for reference only.

    Example:
        >>> K_with_simpson(179, n=16)   # about (2039, 5.5e-10)
    """
    exact = sp.integrate.quad(K(k(toRadian(theta))),a,b)[0] #used for reference only
    t = CountedFunction(K(k(toRadian(theta))))
    func = lambda N : composite_simpson(t, a,b,N)
    curr = func(n)
    error = np.abs(exact-curr)/np.abs(exact)
    if (verbose):
        print(f"{'theta':>6} {'n':>6} {'K(k)':>14} {'error':>12}")
        print(f"{theta:>6} {n:>6} {curr:>14.10f} {error:>12}")    
    while (error > maxError):
        n*=2
        curr = func(n)
        error = np.abs(exact-curr)/np.abs(exact)
        if (verbose):
            print(f"{theta:>6} {n:>6} {curr:>14.10f} {error:>12}")
    if (verbose):
        print(f"Final n for angle {theta}: {n}\n")
    return t.count,error

trapezoid = K_with_trapezoid(TD,True,n)
simpson = K_with_simpson(TD,True,n)
print(f"for theta = 179 degrees and initial n = 16:")
print(f"composite trapezoid takes {trapezoid[0]} evaluations, rel error = {trapezoid[1]}")
print(f"composite simpson needs {simpson[0]} evaluations, rel error = {simpson[1]}")


trapezoid = K_with_trapezoid(TR,False,n)
simpson = K_with_simpson(TR,False,n)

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