"""Numerical LP for Remark 6.1: best decay exponent beta obtainable from a
finite minorant sum q_jk (1-cos(ja+kb)) <= 4-4|cos(a/2)cos(b/2)| with |j|,|k|<=N,
under the bookkeeping of Proposition 3.3. Not a rigorous certificate.
Usage: python3 lp_minorant.py N [eta] [grid]"""
import numpy as np, sys
from scipy.optimize import linprog
N=int(sys.argv[1]) if len(sys.argv)>1 else 8
eta=float(sys.argv[2]) if len(sys.argv)>2 else 0.0
G=int(sys.argv[3]) if len(sys.argv)>3 else 301
classes=[]
for m in range(1,N+1): classes.append(('ax',m,0))
for m in range(1,N+1): classes.append(('dg',m,m))
for j in range(1,N+1):
    for k in range(j+1,N+1): classes.append(('of',j,k))
def terms(c):
    t,j,k=c
    if t=='ax': return [(j,0),(0,j)]
    if t=='dg': return [(j,j),(j,-j)]
    return [(j,k),(k,j),(j,-k),(k,-j)]
a=np.linspace(0,np.pi,G); A,B=np.meshgrid(a,a); m=A>=B; A=A[m];B=B[m]
kk=4-4*np.abs(np.cos(A/2)*np.cos(B/2))
nc=len(classes)
# variables: q_c for ax,dg (free); for of: qp,qm >=0 ; plus beta
idx={};cols=0
for c in classes:
    if c[0]=='of': idx[c]=(cols,cols+1); cols+=2
    else: idx[c]=(cols,); cols+=1
ib=cols; nv=cols+1
Aub=np.zeros((len(A)+3,nv)); bub=np.zeros(len(A)+3)
for c in classes:
    basis=sum(1-np.cos(j*A+k*B) for j,k in terms(c))
    if c[0]=='of':
        Aub[:len(A),idx[c][0]]=basis; Aub[:len(A),idx[c][1]]=-basis
    else: Aub[:len(A),idx[c][0]]=basis
bub[:len(A)]=(1-eta)*kk
# coefficient vectors
al=np.zeros(nv);ga=np.zeros(nv);si=np.zeros(nv)
for c in classes:
    if c[0]=='ax': al[idx[c][0]]=1
    elif c[0]=='dg': ga[idx[c][0]]=1; si[idx[c][0]]=1
    else: si[idx[c][0]]=2; si[idx[c][1]]=-4
eb=np.zeros(nv);eb[ib]=1
r=len(A)
Aub[r]=eb-(2*al+ga+si); bub[r]=-2
Aub[r+1]=eb-(al+ga+si); bub[r+1]=-1
Aub[r+2]=-(2*al+si); bub[r+2]=-2
cobj=-eb
bounds=[]
for c in classes:
    if c[0]=='of': bounds+= [(0,5),(0,5)]
    else: bounds.append((-5,5))
bounds.append((None,None))
res=linprog(cobj,A_ub=Aub,b_ub=bub,bounds=bounds,method='highs')
print(res.status,"beta=",-res.fun)
x=res.x
out=[]
for c in classes:
    v = x[idx[c][0]]-x[idx[c][1]] if c[0]=='of' else x[idx[c][0]]
    if abs(v)>1e-7: out.append((c,v))
for c,v in out: print(c,round(v,6))
print("alpha",al@x,"gamma",ga@x,"sigma",si@x)
