import numpy as np
from newton_cotes import composite_simpson 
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
    return np.sin(theta0/2)

def K(k,n):
    return composite_simpson(lambda x : 1/np.sqrt(1-((k**2)*(np.sin(x))**2)), 0, np.pi/2,n)

def T(theta0, n):
    return 4*np.sqrt(L/G)*K(k(theta0),n)

def toRadian(deg):
    return np.deg2rad(deg)


print("Part (a)\n")

thetas = [5, 10, 20, 30, 45, 60, 90, 120, 150, 170, 179]

print(f"{'theta':>6} {'n':>6} {'T':>14} {'T/T0':>14} {'error':>12}")
data = {}
def findN(theta, verbose = True):
    n = 2
    error = 10000
    curr = T(toRadian(theta),n)
    if (verbose):
        print(f"{theta:>6} {n:>6} {curr:>14.10f} {curr/T0:>14.10f} {'-':>12}")
    
    while (error > maxError):
        prev = curr
        n*=2
        curr = T(toRadian(theta),n)
        error = np.abs(curr - prev)
        if (verbose):
            print(f"{theta:>6} {n:>6} {curr:>14.10f} {curr/T0:>14.10f} {error:>12.3e}")
    data[theta] = n
    if (verbose):
        print(f"Final n for angle {theta}: {n}\n")
    return n,curr

for theta in thetas:
    findN(theta)

print("part (b)\n")
def timeLost(theta):
    #T is real time, T0 is theoretical
    #T : real time per swing
    #T0 : theoretical time per swing
    return secondsInDay - (T0/findN(theta,False)[1])*secondsInDay 

delT10 = timeLost(10)
delT4 = timeLost(4)
print(f"at theta = 10 degrees, the clock loses {delT10} seconds per day")
print(f"at theta = 4 degrees, the clock loses {delT4} seconds per day\n")

print(f"Time lost during week if theta = 10 is {delT10*7} seconds, or {delT10*7/60} mins")
print("The customer is likely to notice this\n")

print(f"Time lost during week if theta = 4 is {delT4*7} seconds, or {delT4*7/60} mins")
print("The customer is not likely to notice this\n")


print("\npart (c)\n")