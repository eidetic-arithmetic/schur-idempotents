"""Uniform chord bounds and inverse Gram penalty. All comparisons are exact."""

from fractions import Fraction
from math import ceil, isqrt

SCALE = 10**6


def bound(n):
    """Lower target for the edge price over a gap n, in thousandths."""
    table = (0, 1275, 1380, 1550, 1650, 1730, 1780, 1820, 1850, 1870,
             1890, 1915, 1930, 1940)
    return table[n] if n < len(table) else 1950


def trial(n):
    """The chord has unit weight. The trial for 41 works for all larger n."""
    size = 41 + n
    height = 2 if n <= 4 else 3 if n <= 8 else 4

    def mass(i):
        k = min(abs(i - 20), abs(i - 20 - n))
        return height * SCALE * 3**k // 4**k + (SCALE // 2 if k == 0 else 0)

    p = [mass(i) for i in range(size)]
    w = [isqrt(p[i] * p[i + 1]) for i in range(size - 1)]
    if n == 41:
        w[size // 2 - 1] = 0
    return p, w


def trace_half(p, w, odd):
    """Lower bound for the root trace on one reflection space, scaled by 10^9."""
    width = len(p)
    r = width // 2 + (0 if odd else width % 2)
    a = [p[i] * ((w[i - 1] if i else 0) + w[i]) for i in range(r)]
    b = [0] + [p[i - 1] * p[i] * w[i - 1]**2 for i in range(1, r)]
    if odd:
        a[20] += 2 * SCALE * p[20]
    if width % 2:
        if not odd:
            b[-1] *= 2
    else:
        a[-1] += (1 if odd else -1) * w[r - 1] * p[r - 1]

    def sturm(v):
        x, y = 0, 1
        sign, count = 1, 0
        for d, e in zip(a, b):
            x, y = y, (d * 10**6 - v * v) * y - e * 10**12 * x
            if y * sign < 0:
                count += 1
                sign = -sign
        return count

    total = 0
    for k in range(r):
        low, high = 0, 10**11
        while low + 1 < high:
            mid = (low + high) // 2
            if sturm(mid) <= k:
                low = mid
            else:
                high = mid
        total += low
    return total


def check(n):
    p, w = trial(n)
    tr = trace_half(p, w, False) + trace_half(p, w, True)
    v = 2 * 10**6 * tr - 1275159067 * (sum(p) + sum(w))
    if v - bound(n) * 10**12 <= 4 * 10**11:
        raise ArithmeticError(f"insufficient margin for {n}")


def reference():
    q = Fraction(10**6, 1141**2)
    t = Fraction(127516, 10**5)
    scale, n = 10**14, 160
    tail = t/2 * q**(n+1) * ((2*n + 3)/(1-q) + 2*q/(1-q)**2)
    if tail >= Fraction(1, 10**14):
        raise ArithmeticError("tail")
    v, y = 0, {}
    for i in reversed(range(n+1)):
        v += ceil(scale * t/2 * q**i * (1-q)/(1-q**(2*i+1)))
        y[i] = y[-i] = v
    s = Fraction(sum(y.values()), scale)**2

    def conv(k):
        return Fraction(sum(y[i] * y[i+k] for i in range(-n, n+1-k)), scale**2)

    val = Fraction(301, 1000)*s + Fraction(975, 1000)*conv(0)
    val += sum(Fraction(1950-bound(k), 1000)*conv(k) for k in range(1, 14))
    if s >= Fraction(3577, 100) or val >= Fraction(1925, 100):
        raise ArithmeticError("reference constants")


if __name__ == "__main__":
    for n in range(2, 42):
        check(n)
    reference()
    print("checked 40 trial gaps and the reference convolution")
