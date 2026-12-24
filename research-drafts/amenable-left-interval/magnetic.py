"""Rational order and endpoint checks for the two-sheeted honeycomb."""

from fractions import Fraction as Q
from math import gcd, isqrt

from eisenstein import S, cosine, honey, pi_bounds


def odd(a, b, n, c):
    g = gcd(a, b)
    lo = hi = 0
    d = 60 * n * n
    for j in range(g):
        x, y = -b * j, a * j
        for _ in range(n // g):
            r = 6 * S - 2 * (c[x % n] + c[y % n] + c[(x - y) % n])
            u = isqrt(S * max(0, r - d) // 9)
            v = isqrt(S * (r + d) // 9) + 1
            for l, h in ((u, v), (-v, -u)):
                lo += isqrt(S * (S + isqrt(S * (2 * S + l) // 3)))
                hi += isqrt(S * (S + isqrt(S * (2 * S + h) // 3) + 1)) + 1
            x += a + b
            y += b
    return Q(lo, 2 * n * S), Q(hi, 2 * n * S)


def weights(R):
    # Cancel r^(-3), r^(-5), ..., r^(-21), and keep the constant.
    n = len(R)
    L = [[Q(1, r**v) for r in R] + [Q(v == 0)] for v in (0, *range(3, 22, 2))]
    assert len(L) == n
    for i in range(n):
        L[i] = [x / L[i][i] for x in L[i]]
        for j in range(n):
            if j != i:
                L[j] = [x - L[j][i] * y for x, y in zip(L[j], L[i])]
    assert all(L[i][j] == int(i == j) for i in range(n) for j in range(n))
    return [l[-1] for l in L]


def show(label, x, y, digits=20):
    unit = 10**digits
    z = int(x * unit)
    assert z == int(y * unit)
    print(label, z, "units of", 1, "/", unit)


def limits(pi):
    R = [100, 115, 130, 145, 165, 185, 210, 240, 270, 320, 400]
    L = U = Q(0)
    for r, w in zip(R, weights(R)):
        x, y = honey(r, 0, r * r, cosine(r * r, pi))
        if w < 0:
            x, y = y, x
        e = abs(w) * Q(16 * 10**24, r**23)
        L += w * x - e
        U += w * y + e
    x, y = odd(80, 0, 6400, cosine(6400, pi))
    x -= Q(1, 4**80)
    y += Q(1, 4**80)
    show("H", L, U)
    show("odd", x, y)
    show("Y", (L + x) / 2, (U + y) / 2)
    print("H error", float(U - L))
    return (L + x) / 2, (U + y) / 2


def finite(pi):
    labels = sorted(
        (a * a + a * b + b * b, b, a)
        for a in range(1, 41)
        for b in range(a + 1)
        if a * a + a * b + b * b <= 1600
    )
    data = []
    prev = 0
    gap = Q(1)
    for n, b, a in labels:
        if n != prev:
            c = cosine(n, pi) if n > 1 else [S]
            c2 = cosine(4 * n, pi)
            prev = n
        u, v = honey(2 * a, 2 * b, 4 * n, c2)
        x, y = odd(a, b, n, c)
        lo, hi = (u + x) / 2, (v + y) / 2
        if data:
            gap = min(gap, lo - data[-1][-1])
        data.append((a, b, lo, hi))
        if n <= 40:
            show((a, b, n), lo, hi, 16)
    print(
        "prefix length",
        len(data),
        "minimum gap greater than",
        int(gap * 10**18),
        "times 10^-18",
    )
    assert gap > 0
    assert 4**40 > 200 * 80**8
    return data


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    pi = pi_bounds()
    Y = limits(pi)
    data = finite(pi)
    assert data[-1][-1] < Y[0]
