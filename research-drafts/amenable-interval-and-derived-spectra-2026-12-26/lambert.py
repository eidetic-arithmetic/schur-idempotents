"""Rational bounds for the price at the first free singleton, lambert.tex."""

from fractions import Fraction as Q


def require(test):
    if not test:
        raise ArithmeticError("Lambert bound failed")


def prices(r):
    q = r**2
    size = 260
    unit = 10**30
    f = p = 0
    a, b = q.as_integer_ratio()
    v = w = 1
    for _ in range(size):
        # Directed rounding after each term keeps the common denominator small.
        # v/w = q**j, left/right = q**(2*j+1).
        left, right = a*v*v, b*w*w
        delta = right - left
        f += unit * (b - a) * v * w // (2 * delta)
        p += unit * v * b * w * (right + left) // delta**2
        v, w = v*a, w*b
    x = Q(v, w)
    fl, pl = Q(f, unit), Q(p, unit)
    fh = Q(f + size, unit) + x / (2 * (1 - q))
    ph = Q(p + size, unit) + 2 * x / (1 - q)**3
    scale = 2 * (1 + q) / (1 - q)**2
    return fl, fh, scale / ph, scale / pl


def main():
    lo = Q("0.8763917209935206")
    hi = Q("0.8763917209935207")
    low, high = prices(lo), prices(hi)
    require(low[1] < 1 < high[0])
    require(Q("1.27507412558577")**2 < high[2])
    require(low[3] < Q("1.27507412558578")**2)
    u = (1 - lo**2) / (1 + lo**2)
    require(u < Q("0.132"))
    beta = Q("0.855")
    d, test = Q(1), Q(0)
    for j in range(30):
        x = beta * Q(2 * j + 1, 2 * j + 2)
        test += d**2 * (2 * x - 1)
        d *= x
    require(test + d**2 / (1 - beta**2) < 0)
    b = Q("1.013")
    require((beta + 1 / beta) / 2 < b)
    z = Q("0.132")**2
    first = (1 - z) / (3 + z)
    second = (5 + 10 * z + z*z) / (4 * (3 + z))
    require(second < 1)
    require((b - (2 - b) * first) * (b + (2 - b) * second) < 1)
    print("Lambert crossing, price, Fourier coefficient and slope bounds passed.")


if __name__ == "__main__":
    main()
