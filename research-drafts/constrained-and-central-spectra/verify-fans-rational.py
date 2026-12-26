# Independent rational replay of the finite sided-fans.py checker (December 26, 2026 UTC).
# Original trial amplitudes and inequalities preserved; rational cosine enclosure, Python integers.
import numpy as np
from fractions import Fraction as Q
from math import factorial, floor, ceil
from functools import lru_cache
def atan_bracket(inv,N):
    v=sum((Q((-1)**k,(2*k+1)*inv**(2*k+1)) for k in range(N)), Q(0))
    w=v+Q((-1)**N,(2*N+1)*inv**(2*N+1))
    return min(v,w),max(v,w)
l,h=atan_bracket(5,64); L,H=atan_bracket(239,24)
pilo=16*l-4*H;pihi=16*h-4*L
F=10**48; PL=Q(floor(pilo*F),F);PU=Q(ceil(pihi*F),F);assert PU-PL<=Q(2,F)
@lru_cache(None)
def cos_bounds(n,d):
    x=2*PL*n/d; err=2*(PU-PL)*n/d
    S=sum((Q((-1)**k,factorial(2*k))*x**(2*k) for k in range(40)),Q(0))
    tail=x**80/factorial(80)
    return S-err,S+tail+err
COUNT=128; DEN=2**30; ROOT=10**10
Z=[]
for j in range(COUNT):
    l,h=cos_bounds(min(j,COUNT-j),COUNT)
    lo,hi=2*l*DEN**2,2*h*DEN**2
    z=floor((lo+hi)/2+Q(1,2))
    assert lo>z-1 and hi<z+1
    Z.append(z)
c=Q(99969,100000); assert cos_bounds(1,2*COUNT)[0]>c
def rounded(A):return np.rint(DEN*A).astype(np.int64).astype(object)
def bounds(length,amplitudes):
    x=[ROOT]+amplitudes;d=len(x);assert d==1+length or d==1+2*length
    X=np.array(x,float)/ROOT;A=np.zeros((d,d),dtype=object)
    for i in range(length):
        A[i,i+1]=1
        if d==1+2*length:A[i+1,length+i+1]=1
    A=(A+A.T)*DEN**2
    bills=[0]*d;polar_sum=0
    for z in Z:
        A[0,0]=z
        H=np.array(A,dtype=float)*X[:,None]*X/DEN**2
        U,s,V=np.linalg.svd(H,full_matrices=False)
        L=rounded((U*np.sqrt(s))/X[:,None]);R=rounded((V.T*np.sqrt(s))/X[:,None])
        E=A-L@R.T
        for i in range(d):
            bills[i]+=int(i==0)+max(sum(L[i,k]**2+abs(E[i,k]) for k in range(d)),sum(R[i,k]**2+abs(E[k,i]) for k in range(d)))
        W=rounded(U@V);P=W@W.T
        for i in range(d):assert sum(abs(P[i,k]) for k in range(d))*10**6<=DEN**2*1000001
        polar_sum+=sum(x[i]*x[k]*W[i,k]*A[i,k] for i in range(d) for k in range(d))
        polar_sum-=x[0]**2*abs(W[0,0])
    lower=c*Q(polar_sum*1000000,DEN**3*COUNT*1000001*sum(a*a for a in x));upper=Q(max(bills),DEN**2*COUNT)/c
    print(d,"vertices per cell, millionths between",floor(lower*10**6),ceil(upper*10**6),flush=True)
    return lower,upper
assert bounds(1,[4587870593])[1]<Q(1345,1000)
assert bounds(3,[5551959965,3319747326,1551639464])[1]<Q(1373,1000)
assert bounds(6,[5653946247,3570349265,2095767584,1287307911,717146326,376374306])[0]>Q(1374,1000)
l,u=bounds(16,[
        6353776627, 4291746380, 2860316860, 1903888687, 1270011440,
        846989885, 564765524, 376529676, 250955886, 167143882,
        111146361, 73644483, 48395602, 31193575, 19193732, 10553151,
        2595503662, 1874891327, 1241785299, 827585214, 552100335,
        368182756, 245502095, 163681234, 109099589, 72673194,
        48340685, 32054133, 21102679, 13632549, 8289513, 5918712])
assert l>Q(13976,10000) and u<Q(13986,10000)
b,a=Q(104,100),Q(10004,10000);p,q=Q(0),Q(1)
for j in range(15):p,q=q,2*b*q-p
assert 2*(a-1)*(b*b-1)*q*q>1
print("All rational tests and integer matrix certificates passed.")
