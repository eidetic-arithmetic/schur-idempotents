"""Exact finite tests for the row-two accumulation window. See gates.tex.

Requires NumPy and python-flint. Only the synthesis of a test contraction
from candidate square roots of masses uses floating point.
"""
import json
import lzma
from pathlib import Path

import numpy as np
from flint import arb, ctx, fmpz_mat, fmpq

B = 10**10
U = 12782150000
H = 12773392095
S = 10**13
F = {-1: 12779646709, -2: 12773491536}
R = dict(enumerate([
    12782113980, 12780101022, 12778498638, 12777231000, 12776238546,
    12775472379, 12774890766, 12774457277, 12774140105, 12773912027,
    12773750503, 12773637557, 12773559378, 12773505683, 12773469019], 8))
UPPER = {**{k: c+10 for k, c in {**F, **R}.items()}, 0: H+1, -3: 12768290000}
LOWER = {k: c-10 for k, c in {**F, **R}.items()}
LOWER.update({0: H-1, **{j: U for j in range(1, 8)},
              **{j: U for j in ('cycle', 'long', 'pair', 'leaf', 'twig', 'degree')}})


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def comb():
    """Cost of the periodic factorization and value of a periodic test."""
    ctx.prec = 150
    n = 512
    beta = arb('0.02253466947949527')
    x = [2+2*(arb(2*i)/n).cos_pi() for i in range(n)]
    z = [(beta+(1-beta)*v).sqrt() for v in x]
    check(200/((arb(n)/10).exp()-1) < arb('2e-20'), "strip tail")
    a, b, c = sum(z)/n, sum(1/v for v in z)/n, sum(v/w for v, w in zip(x, z))/n
    for r in (a, b, c):
        check(r+arb('2e-20') < arb('1.27499848771672'), r)
    check(a-arb('2e-20') > arb('1.27499848771670'), a)
    print("Comb", a, b, c)


def mask(k, upper):
    """Integer coefficient rows, all divided by 100000."""
    s = 100000
    n = (76 if k == 0 else 88) if upper else 55
    v = n
    rows = []

    def arm(i, length):
        nonlocal v
        for _ in range(length//2):
            rows.append((i, v))
            i = v
            v += 1
        if length % 2:
            rows.append((i,))

    for i in range(n-1):
        rows.append((i, i+1))
    if k == 'cycle':
        arm(0, 6)
        rows.append((v-1, 0))
    elif k == 'long':
        arm(0, 2)
        arm(0, 5)
    elif k == 'pair':
        arm(0, 3)
        arm(0, 4)
    elif k == 'degree':
        arm(0, 1)
        arm(0, 2)
        arm(0, 2)
    elif k in ('leaf', 'twig'):
        arm(0, 2)
        arm(0, 4)
        arm(n+1, 1 if k == 'leaf' else 2)
    elif k < 0:
        arm(0, 2)
        arm(0, 2)
        if upper:
            rows += [(n,), (n+1,)]
            rows += [(i,) for i in range(-k, n)]
        else:
            rows += [(-k,)]
    else:
        arm(0, 2)
        arm(0, 4)
        if k:
            rows += [(i,) for i in range(k, n if upper else k+1)]
        elif upper:
            rows += [(n-1,)]
    a = np.zeros((len(rows), v), dtype=np.int64)
    for i, edge in enumerate(rows):
        a[i, list(edge)] = s
    if upper:
        if not k:
            # 151 spine edges, final 82 start at site 69.
            a[34, 35] += 2
            a[35:75, :] = (a[35:75, :]//s)*(s+2)
            a[-1, n-1] += 2
        else:
            # 174 spine edges, final 90 start at site 84.
            a[42:87, :] = (a[42:87, :]//s)*(s+20)
    return a


def upper(k, data):
    a = mask(k, True)
    n = a.shape[1]
    entries = iter(data)
    h = fmpz_mat(n, n)
    for i in range(n):
        for j in range(i+1):
            h[i, j] = h[j, i] = next(entries)
    check(len(data) == n*(n+1)//2 and all(type(q) is int for q in data), "format")
    check(all(x > 0 for x in (-h).charpoly()), ("Gram", k))
    t = fmpq(UPPER[k], B)
    check(max(h[i, i] for i in range(n)) < t*S, ("column", k))
    y = h.inv()
    for m, r in enumerate(a.tolist()):
        idx = [i for i, x in enumerate(r) if x]
        q = sum(r[i]*r[j]*y[i, j] for i in idx for j in idx)
        check(q*S < t*100000**2, ("row", k, m, float(q*S/100000**2)))
    print("Upper", k, t, flush=True)


def lower(k, data):
    a = mask(k, False)//100000
    m, n = a.shape
    check(len(data) == n+m and all(type(x) is int and x > 0 for x in data), "format")
    w = np.asarray(data, float)/max(data)
    u, _, v = np.linalg.svd(w[:m, None]*a*w[None, m:], full_matrices=False)
    c = fmpz_mat(np.rint((u@v)*10**14).astype(np.int64).tolist())
    g = c.transpose()*c if m >= n else c*c.transpose()
    size = min(m, n)
    z = max(sum(abs(g[i, j]) for j in range(size)) for i in range(size))
    gain = sum(c[i, j]*data[i]*data[m+j] for i, row in enumerate(a.tolist())
               for j, bit in enumerate(row) if bit)
    total = sum(x*x for x in data)
    check(z > 0 and gain > 0 and
          (2*gain*B)**2 > z*(LOWER[k]*total)**2, ("lower", k))
    print("Lower", k, fmpq(LOWER[k], B), flush=True)


def overlap(n, inc, v, t, x):
    a = fmpq(inc, 100000)
    b = fmpq(v, 100000)
    check(x*b < t, "second cost")
    p, q = 0, 1
    for _ in range(n):
        p, q = q, 2*b*q-p
    check(2*a*p*p*(b*b-1) >= 1, "transition")


if __name__ == '__main__':
    comb()
    overlap(82, 2, 100320, fmpq(12773392, 10**7), fmpq(127324, 10**5))
    overlap(90, 20, 100142, fmpq(1276829, 10**6), fmpq(1275, 1000))
    cuts = [UPPER[-3], H-1, H+1]
    for k in (22, -2, *range(21, 9, -1), -1, 9, 8):
        cuts += [LOWER[k], UPPER[k]]
    cuts.append(U)
    check(all(v < w for v, w in zip(cuts, cuts[1:])), "separation")
    lo, hi = json.load(lzma.open(Path(__file__).with_suffix(".json.xz")))
    for key in LOWER:
        lower(key, lo[str(key)])
    for key in UPPER:
        upper(key, hi[str(key)])
