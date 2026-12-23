"""Integer checks for the six forbidden graphs and one doubled end in ends.tex.

NumPy supplies candidates only. Products in the certificate tests are on Python
integers, including the residual corrections for the upper bound.
"""
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def check_pi():
    def series(x, n):
        return sum(F((-1)**j, (2*j+1)*x**(2*j+1)) for j in range(n))
    # Machin's identity and alternating partial sums.
    lo = 16*series(5, 10) - 4*series(239, 5)
    hi = 16*series(5, 11) - 4*series(239, 4)
    require(F(1273239, 10**6) < 4/hi < 4/lo < F(1273240, 10**6), "pi")


def mask(edges, X, Y):
    index = {v: i for i, v in enumerate(X)}
    column = {v: i for i, v in enumerate(Y)}
    require(not set(X).intersection(Y), "overlapping sides")
    M = [[0]*len(Y) for _ in X]
    for u, v in edges:
        if u in column:
            u, v = v, u
        M[index[u]][column[v]] = 1
    return M


def path(n, marks=()):
    return ([(i, i+1) for i in range(n)]
            + [(i, ("leaf", i)) for i in marks])


def lower_mask(n, marks=(), extra=()):
    X = [("leaf", i) for i in sorted(marks, reverse=True) if i % 2]
    Y = [("leaf", i) for i in sorted(marks, reverse=True) if not i % 2]
    first = -4 if extra else 0
    X.extend(range(first, n+1, 2))
    Y.extend(range(first+1, n+1, 2))
    return mask(path(n, marks)+list(extra), X, Y)


def lower_masks():
    yield "square", lower_mask(10, extra=[
        (0, -1), (-1, -2), (-2, -3), (-3, 0), (-1, -4)])
    yield "fork", lower_mask(80, extra=[
        (0, -1), (0, -3), (-1, -2), (-3, -4)])
    yield "eight", lower_mask(64, [8])
    for j in (3, 5, 7):
        yield "pair"+str(j), lower_mask(24, [2, j])


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def rounded(A, scale):
    return [[round(float(z)*scale) for z in row] for row in A]


def check_lower(name, M, weights, threshold=1273240):
    x, y = weights
    m, n = len(M), len(M[0])
    require(len(x) == m and len(y) == n, "dimensions")
    B = np.array(x, float)[:, None]*np.array(M)*np.array(y, float)
    u, _, vt = np.linalg.svd(B, full_matrices=False)
    Q = rounded(u@vt, 10**11)

    # Use the smaller of the two Grams and bound by absolute row sums.
    vectors = list(zip(*Q)) if n <= m else Q
    norm2 = max(sum(abs(dot(v, w)) for w in vectors) for v in vectors)
    value = sum(x[i]*y[j]*Q[i][j] for i in range(m) for j in range(n)
                if M[i][j])
    denom2 = dot(x, x)*dot(y, y)*norm2
    require(denom2 > 0 and value > 0 and
            (value*10**6)**2 > threshold**2*denom2, name)
    cents = threshold
    while (value*10**6)**2 > (cents+1)**2*denom2:
        cents += 1
    print(f"{name:7} {m:3} by {n:3}   norm > {cents} / 1000000")


def check_upper(weights):
    # Reflect the even spine vertices and their side's leaves to order
    # the opposite side. This makes the square biadjacency symmetric.
    n = 365
    sites = [7, 5, 3]
    X = [("leaf", i) for i in sites] + list(range(0, n+1, 2))
    Y = [("leaf", n-i) for i in sites] + list(range(n, 0, -2))
    M = mask(path(n, sites+[n-i for i in sites]), X, Y)
    require(M == list(map(list, zip(*M))), "reflection")

    # Work first without the singleton rows at 5, 3, 1 and their mirrors.
    # Recover these from alternating differences of existing rows.
    active = [0] + list(range(4, len(X)))
    B = np.array(M, float)[np.ix_(active, active)]
    x = np.array(weights, float)/10**12
    lam, V = np.linalg.eigh(x[:, None]*B*x)
    W = V*np.sqrt(abs(lam))/x[:, None]
    U = np.zeros((len(X), len(active)))
    U[active] = W
    U[1] = U[X.index(6)]-U[0]
    U[2] = U[X.index(4)]-U[1]
    U[3] = U[X.index(2)]-U[2]
    scale = 10**12
    rows = rounded(U, scale)
    cols = rounded(U*np.where(lam < 0, -1, 1), scale)

    # Each residual uses its own coordinate. This avoids an ill-conditioned
    # inverse or any need to certify the eigendecomposition.
    rowcost = [dot(x, x) for x in rows]
    colcost = [dot(y, y) for y in cols]
    for i, x in enumerate(rows):
        for j, y in enumerate(cols):
            residual = abs(M[i][j]*scale**2-dot(x, y))
            rowcost[i] += residual
            colcost[j] += residual
    maximum = max(rowcost+colcost)
    require(maximum*10**6 < 1273239*scale**2, "double")
    print(f"double  {len(X):3} by {len(Y):3}   norm <= {maximum} / {scale**2}")


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("ends.json").read_text())
    check_pi()
    for name, matrix in lower_masks():
        check_lower(name, matrix, data[name])
    check_upper(data["double"])
