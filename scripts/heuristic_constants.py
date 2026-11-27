"""Numerical checks for Remark 6.2: resonance constants and the generic
decay exponent 2-16/pi^2 in a continuous model of the prime sum."""
import numpy as np
from math import pi,sqrt
# constants
f=lambda x: np.abs(np.cos(x))
s=np.linspace(0,pi,2_000_001)[:-1]
print("E|cos X||cos Y| indep", (2/pi)**2)
for q,r in [(1,2),(1,3),(1,5),(3,5),(2,3),(1,4),(1,7),(3,7)]:
    E=np.mean(f(q*s)*f(r*s)); print(q,r,"E|cos qs cos rs|=",E," E(A-B)^2=",1-2*E)
print("1-8/pi^2 =",1-8/pi**2,"  1-3sqrt3/(2pi)=",1-3*sqrt(3)/(2*pi))
# continuous model: G = int_1^T (4-4|cos(th t/2)cos(ph t/2)|) dt/t  vs L(th)+L(ph)+beta L(delta)
T=2e5
t=np.exp(np.linspace(0,np.log(T),40_000_000))
ds=np.log(T)/(len(t)-1)
def G(th,ph):
    h=4*np.abs(np.cos(th*t/2)*np.cos(ph*t/2))
    return np.sum(4-h)*ds
L=lambda w: np.log(1+w*T)
print("diagonal slope test (theta=0.5)")
prev=None
for d in [1e-1,3e-2,1e-2,3e-3,1e-3,3e-4]:
    g=G(0.5,0.5+d); x=L(d)
    if prev: print(d,"local beta=",(g-prev[0])/(x-prev[1]))
    prev=(g,x)
print("generic beta = 2-16/pi^2 =",2-16/pi**2)
for th,ph in [(0.1,0.3),(0.1,0.31),(0.1,0.37),(0.2,0.43)]:
    g=G(th,ph); print(th,ph,"(G-L(th)-L(ph))/L(delta)=",(g-L(th)-L(ph))/L(abs(th-ph)))
