import numpy as np
import matplotlib.pyplot as plt
from newton_cotes import composite_simpson,composite_trapezoid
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

def K(k):
    return lambda x : 1/np.sqrt(1-((k**2)*(np.sin(x))**2))

def TWithNS(theta0, n):
    return 4*np.sqrt(L/G)*composite_simpson(K(k(theta0)), 0, np.pi/2,n)

def toRadian(deg):
    return np.deg2rad(deg)


print("Part (a)\n")

thetas = [5, 10, 20, 30, 45, 60, 90, 120, 150, 170, 179]
print(f"{'theta':>6} {'n':>6} {'T':>14} {'T/T0':>14} {'error':>12}")
def T(theta, verbose = False):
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
    dataA.append([theta,(curr/T0-1) * 100]) #for graph, theta and percentage by which T exceeds T0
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
plt.plot(xplot,yplot,'o-')
plt.yscale("log")
plt.xlabel("amplitude θ0 (degrees)")
plt.ylabel("% by which T exceeds T0")
plt.title("Percentage by which T exceeds T0")
plt.grid(True)
plt.savefig("partA.png")
plt.show()

print("part (b)\n")
def timeLost(theta):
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
print("The customer is not likely to notice this\n")


print("\npart (c)\n")
#T = T0 + error
#error = T-T0
#(T-T0)/T0 = 0.01
#T = 1.01T0
#T/T0 = 1.01
#can use bisection to find theta in eq T(theta)/T0 - 1.01 = 0
a = 0.01
b = 179
bisectionResult = bisection(lambda t : T(t)/T0 - 1.01,a,b, verbose = True)
print(bisectionResult["root"])

print("\npart (d)\n")

TD = 179
n = 16
maxError = 10**-6

def TWithNK(theta0, n):
    return 4*np.sqrt(L/G)*composite_trapezoid(K(k(theta0)) ,0, np.pi/2,n)

def K_with_trapezoid(theta,verbose = False, n = 1,e = "abs"):
    error = 10000
    curr = TWithNK(toRadian(theta),n)
    if (verbose):
        print(f"{theta:>6} {n:>6} {curr:>14.10f} {curr/T0:>14.10f} {'-':>12}")
    count = 0
    while (error > maxError):
        prev = curr
        n*=2
        curr = TWithNK(toRadian(theta),n)
        if (e == "rel"):
            error = np.abs(curr-prev)/np.abs(curr)
        else:
            error = np.abs(curr - prev)
        if (verbose):
            print(f"{theta:>6} {n:>6} {curr:>14.10f} {curr/T0:>14.10f} {error:>12.3e}")
        count+=1
    if (verbose):
        print(f"Final n for angle {theta}: {n}\n")
    return count,error

def K_with_simpson(theta,verbose = False, n = 2,e = "abs"):
    error = 10000
    curr = TWithNS(toRadian(theta),n)
    if (verbose):
        print(f"{theta:>6} {n:>6} {curr:>14.10f} {curr/T0:>14.10f} {'-':>12}")
    count = 0
    while (error > maxError):
        prev = curr
        n*=2
        curr = TWithNS(toRadian(theta),n)
        if (e == "rel"):
            error = np.abs(curr-prev)/np.abs(curr)
        else:
            error = np.abs(curr - prev)
        if (verbose):
            print(f"{theta:>6} {n:>6} {curr:>14.10f} {curr/T0:>14.10f} {error:>12.3e}")
        count+=1
    if (verbose):
        print(f"Final n for angle {theta}: {n}\n")
    return count,error

trapezoid = K_with_trapezoid(TD,n=n,e='rel')
simpson = K_with_simpson(TD,n=n,e='rel')
print(f"for theta = 179 degrees and initial n = 16:")
print(f"composite trapezoid takes {trapezoid[0]} evaluations, rel error = {trapezoid[1]}")
print(f"composite simpson needs {simpson[0]} evaluations, rel error = {simpson[1]}")

xplot = np.linspace(0,np.pi/2)
yplot = K(k(toRadian(179)))(xplot)
plt.plot(xplot,yplot,'-')
plt.xlabel("phi")
plt.ylabel("f(phi)")
plt.grid(True)
plt.savefig("partAd.png")
plt.show()