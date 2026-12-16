"""Generate the factorization tables in Lean/SchurIdempotents/Certificates.lean.

The tables are approximate. Lean adds one column for each row to make the factorization exact, and
checks the cost in rational arithmetic, so nothing here has to be trusted. Needs mpmath.
"""
import mpmath as mp
from fractions import Fraction as F
from functools import reduce
from operator import mul
mp.mp.dps=40
def cert(a,b,n,D=10**7,eta=F(1,1000)):
    cr=lambda i:F(1,b-1) if i%2==0 else F(1,a-1)
    cc=lambda i:F(1,a-1) if i%2==0 else F(1,b-1)
    pp=lambda g,i:reduce(mul,[g(l) for l in range(i)],F(1))
    h=[[pp(cr,i) if j==i+1 else pp(cc,j) if i==j+1 else F(0) for j in range(n+1)] for i in range(n+1)]
    nu=[1-cr(i) for i in range(n+1)];nv=[1-cc(i) for i in range(n+1)]
    K=mp.matrix(n+1,n+1)
    m=lambda q:mp.mpf(q.numerator)/q.denominator
    for i in range(n+1):
        for j in range(n+1):K[i,j]=mp.sqrt(m(nu[i]))*m(h[i][j])*mp.sqrt(m(nv[j]))
    U,S,V=mp.svd_r(K)
    k=sum(1 for s in S if s>1e-9)
    P=[[int(mp.nint(D*U[i,l]*mp.sqrt(S[l])/mp.sqrt(m(nu[i]) if nu[i] else mp.mpf(1)))) for l in range(k)] for i in range(n+1)]
    Q=[[int(mp.nint(D*V[l,j]*mp.sqrt(S[l])/mp.sqrt(m(nv[j]) if nv[j] else mp.mpf(1)))) for l in range(k)] for j in range(n+1)]
    ex=pp(cr,n)+pp(cc,n)
    cp=sum(nu[i]*(sum(F(x*x,D*D) for x in P[i])+eta**2) for i in range(n+1))+ex
    E=lambda i,j:h[i][j]-sum(F(P[i][l]*Q[j][l],D*D) for l in range(k))
    cq=sum(nv[j]*(sum(F(x*x,D*D) for x in Q[j])+sum(E(i,j)**2 for i in range(n+1))/eta**2) for j in range(n+1))+ex
    return P,Q,float(cp),float(cq),k
if __name__ == "__main__":
    for a, b, n in ((3, 3, 20), (3, 4, 10), (3, 6, 8), (3, 2, 34)):
        P, Q, p, q, k = cert(a, b, n)
        print(f"-- a={a} b={b} levels={n} columns={k}: costs {p:.7f} {q:.7f}")
        for name, M in (("P", P), ("Q", Q)):
            rows = ",\n  ".join("[" + ", ".join(map(str, r)) + "]" for r in M)
            print(f"def f{name}{a}{b} : List (List \u2124) :=\n  [{rows}]\n")
