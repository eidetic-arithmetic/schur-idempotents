"""Generate candidate factors with NumPy, then certify intervals over Q."""
from fractions import Fraction as F
from math import isqrt
import numpy as np

# Degrees and trial weights in units of 10^-8. Order runs down from 1.407.
CASES = [
    (3, 52, 49505380, 10726019),
    (3, 41, 49414693, 12386490),
    (3, 33, 49322817, 14102450),
    (3, 28, 49248241, 15539080),
    (3, 24, 49175245, 17002475),
    (2, 23, 48906281, 13332872),
    (3, 18, 49035626, 20054278),
    (2, 18, 48700462, 15370399),
    (3, 14, 48918867, 23087249),
    (2, 15, 48532482, 17061213),
    (2, 14, 48466065, 17742840),
    (3, 11, 48825030, 26341491),
    (4, 9, 49209282, 34421835),
    (3, 10, 48796903, 27724203),
    (4, 8, 49245048, 36486051),
    (3, 9, 48774388, 29317876),
]
SMALL = (2, 3, 47954134, 40747827)


def trial(h, rows, cols, p, q):
    P = np.array([p, 10**8-p])[rows] / 10**8
    Q = np.array([q, 10**8-q])[cols] / 10**8
    u, s, vt = np.linalg.svd(np.array(h, float) * np.sqrt(np.outer(P, Q)),
                             full_matrices=False)
    return [np.rint(w * np.sqrt(s / mass[:, None]) * 10**12).astype(int).tolist()
            for w, mass in [(u, P), (vt.T, Q)]]


def dot(u, v):
    return F(sum(x*y for x, y in zip(u, v, strict=True)), 10**24)


def upper(a, b, p, q, n):
    d = [F(1, a-1), F(1, b-1)]
    tail = 2 * (d[0]*d[1])**(n//2)
    costs = [tail]*4
    for t in range(2):
        weight = 1-d[t]
        if not weight:
            continue
        rows = [(t+i+1) % 2 for i in range(n)]
        cols = [(t+j) % 2 for j in range(n+1)]
        h = []
        beta = F(1)
        for i in range(n):
            if i:
                beta *= d[(t+i) % 2]
            h.append([beta if j in (i, i+1) else F(0) for j in range(n+1)])
        u, v = trial(h, rows, cols, p, q)
        for i, x in enumerate(u):
            costs[rows[i]] += weight*(dot(x, x) + F(1, 10**10))
        for j, y in enumerate(v):
            error = sum((h[i][j]-dot(x, y))**2 for i, x in enumerate(u))
            costs[2+cols[j]] += weight*(dot(y, y) + 10**10*error)
    return max(costs)


def lower(a, b, s, t, m):
    x, y = a*s, b*t
    r = F(2*x*y, (x+y)**2)
    walks = [1]
    coeff = [F(0)]
    binom = F(1)
    loss = F(0)
    for k in range(1, m+1):
        for _ in range(2):
            new = [0]*(len(walks)+1)
            for j, count in enumerate(walks):
                if j:
                    new[j-1] += count
                new[j+1] += count*((a if j % 2 == 0 else b) - int(j > 0))
            walks = new
        moment = F(walks[0], (a*b)**k)
        binom *= F(2*k-3, 2*k)
        coeff.append((-r*binom + sum(coeff[i]*coeff[k-i] for i in range(1, k)))/2)
        loss += coeff[k]*moment
    loss += moment
    numerator = s+t - F(x+y, a)*loss
    if numerator <= 0:
        raise ValueError("negative bound")
    return numerator / F(isqrt((s*s+t*t)*10**24)+1, 10**12)


def certify(case, target):
    a, b, p, q = case
    small = case == SMALL
    u = upper(a, b, p, q, 48 if small else 24)
    l = lower(a, b, 24, 25, 160) if small else lower(a, b, 1, 1, 24)
    left, right = -((-u*10**6)//1), (l*10**6)//1
    print(f"{a:2} {b:2}   {left}   {right}")
    if not left < target <= right:
        raise ValueError("interval fails to reach target")
    return left


if __name__ == "__main__":
    target = 1407000
    for case in CASES:
        target = certify(case, target)
    if target > 1377860 or certify(SMALL, 1314320) > 1313990:
        raise ValueError("left endpoint too high")
