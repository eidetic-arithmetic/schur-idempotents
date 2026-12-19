"""Intervals from incidence matrices with a private column per row.

Python 3.10+, NumPy. NumPy proposes factors only. All acceptance tests use
Python integers and fractions, including the walk moments and square roots.
"""
from fractions import Fraction as F
from math import comb, isqrt

import numpy as np


# Degrees in forward order; trial masses for edge types and column types
# (vertices first, then private columns). The last list gives the whole-graph
# test in thousandths. Cases ordered by increasing interval endpoints.
CASES = (
    ((2, 6), [279967, 720033], [380027, 477999, 1, 141973], [396, 477]),
    ((3, 4), [443371, 556629], [415087, 443388, 55059, 86466], [420, 443]),
    ((7, 2, 8, 2), [334850, 126890, 404998, 133262],
     [219369, 172624, 252482, 199052, 69669, 1, 86802, 1],
     [357, 167, 303, 387, 0]),
    ((3, 5), [408905, 591095], [400349, 442565, 52679, 104407], [406, 441]),
    ((3, 6), [386026, 613974], [391211, 440867, 50926, 116996], [398, 438]),
)

SCALE = 10**12


def candidates(H, rows, cols, p, q):
    r = np.array(p)[rows] / 10**6
    c = np.array(q)[cols] / 10**6
    u, s, vt = np.linalg.svd(np.array(H, float) * np.sqrt(np.outer(r, c)),
                             full_matrices=False)
    return [np.rint(x * np.sqrt(s / weights[:, None]) * SCALE).astype(int).tolist()
            for x, weights in [(u, r), (vt.T, c)]]


def dot(x, y):
    return F(sum(i*j for i, j in zip(x, y, strict=True)), SCALE**2)


def local(degrees, p, q, n=24):
    period = len(degrees)
    if n % period or len(p) != period or len(q) != 2*period:
        raise ValueError("dimensions")
    d = [F(1, b-1) for b in degrees]
    tail = F(1)
    for i in range(n):
        tail *= d[i % period]
    # Three distinct tail coordinates. A common upper bound suffices.
    costs = [3*tail] * (3*period)
    for t in range(period):
        if d[t] == 1:
            continue
        rows = [(t+j) % period for j in range(n+1)]
        cols = rows[1:] + [period+r for r in rows[:-1]]
        H = [[F(0)]*(2*n) for _ in rows]
        beta = F(1)
        for i in range(n):
            if i:
                beta *= d[(t+i) % period]
            H[i][i] = H[i+1][i] = H[i][n+i] = beta

        u, v = candidates(H, rows, cols, p, q)
        # Assign a separate correcting coordinate to each residual entry.
        err = [[abs(H[j][i]-dot(x, y)) for i, y in enumerate(v)]
               for j, x in enumerate(u)]
        for r, x, errors in zip(rows, u, err, strict=True):
            costs[r] += (1-d[t]) * (dot(x, x) + sum(errors))
        for c, y, errors in zip(cols, v, zip(*err), strict=True):
            costs[period+c] += (1-d[t]) * (dot(y, y) + sum(errors))
    return max(costs)


def root(x):
    """A rational lower bound for sqrt(x)."""
    x = F(x)
    return F(isqrt((x.numerator*SCALE**2)//x.denominator), SCALE)


def moments(a, b, n):
    # Start on the side of degree b (the smaller side when a <= b).
    walks, moments = [1], [F(1)]
    for j in range(1, 2*n+1):
        new = [0]*(len(walks)+1)
        for i, count in enumerate(walks):
            if i:
                new[i-1] += count
            degree = a if i % 2 else b
            new[i+1] += count*(degree - int(i > 0))
        walks = new
        if j % 2 == 0:
            moments.append(F(walks[0], (a*b)**(j//2)))
    return moments


def direct(a, b, mass, n=32):
    s, t = [F(x, 1000) for x in mass]
    e, u, v = 1-s-t, a*a*s, b*b*t
    if not (2 <= a <= b and min(s, t, e) > 0):
        raise ValueError("test parameters")
    mu = moments(a, b, n)
    weights = [comb(n, j)*sum((-1)**i*comb(n-j, i)*mu[j+i]
                              for i in range(n-j+1)) for j in range(n+1)]
    if min(weights) < 0 or sum(weights) != 1:
        raise ArithmeticError("invalid Bernstein weights")
    base = (1-F(1, a)-F(1, b))*root(e)+(F(1, a)-F(1, b))*root(e+u)
    return base + sum(w*root(2*e+u+v+2*root((e+u)*(e+v)-u*v*F(j, n)))
                      for j, w in enumerate(weights))/b


def subdivided(a, b, mass):
    r, s, t, m, f = [F(x, 1000) for x in mass]
    g = 1-s-t-m-f
    if not (2 <= a <= b and 0 < r < 1 and min(s, t, m, f, g) >= 0):
        raise ValueError("test parameters")
    u, v = r*a*a*s, (1-r)*b*b*t
    d, e, h2 = r*(m+f), (1-r)*(m+g), r*(1-r)*m*m
    value = F(0)
    for i, pi in enumerate([1-F(1, a), F(1, a)]):
        for j, pj in enumerate([1-F(1, b), F(1, b)]):
            x, y = d+i*u, e+j*v
            value += pi*pj*root(x+y+2*root(x*y-h2))
    return value


def certify():
    target = F(1414, 1000)
    for degrees, p, q, mass in CASES:
        u = local(degrees, p, q)
        if len(degrees) == 2:
            lower = direct(*degrees, mass)
        elif len(degrees) == 4 and degrees[1::2] == (2, 2):
            lower = subdivided(degrees[0], degrees[2], mass)
        else:
            raise ValueError("unrecognized period")
        left, right = -((-u*10**6)//1), (lower*10**6)//1
        print(f"{str(degrees):16} {left}   {right}")
        if not F(left, 10**6) <= target < F(right, 10**6):
            raise ArithmeticError("chain broken")
        target = F(right, 10**6)
    if target < F(1471, 1000):
        raise ArithmeticError("missed upper endpoint")
    print("Certified [1.414, 1.471] with row degree <= 3, column degree <= 8")


if __name__ == "__main__":
    certify()
