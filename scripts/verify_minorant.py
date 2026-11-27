"""Numerical sanity check of the degree-3 minorant used in Lemma 3.2.
k(a,b) = 4 - 4|cos(a/2)cos(b/2)|,  Q(a,b) as in (3.4) with t = 1/32.
Checks Q <= k on a grid and the closed-form identity for k - Q."""
import numpy as np
t=1/32
a=np.linspace(-np.pi,np.pi,1201); a,b=np.meshgrid(a,a)
C=lambda x:1-np.cos(x)
Q=((1+t)*(C(a)+C(b)) - (C(2*a)+C(2*b))/8 + t*(C(3*a)+C(3*b))
   + (C(a+b)+C(a-b))/4 - t*(C(2*a+b)+C(a+2*b)+C(2*a-b)+C(a-2*b)))
A=np.abs(np.cos(a/2)); B=np.abs(np.cos(b/2)); k=4-4*A*B
ident=2*(A-B)**2*(1-(A+B)**2*(2-A**2-B**2)/2)
print("min(k-Q) =",(k-Q).min())
print("max|k-Q-identity| =",np.abs(k-Q-ident).max())
