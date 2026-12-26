"""Check the six rational subtotals bounding the tilted inverse."""

from fractions import Fraction as Q


def psi(x):
    return (1 - x) / (1 + x)


def harmonic(x, y):
    return 2 * x * y / (x + y)


def subtotal(lo):
    hi = lo + Q(1, 1000)
    value = 0
    for m in range(50):
        t = hi ** (2 * m + 1)
        p = {0: psi(t), 1: psi(t * Q(1291, 1000)), -1: psi(t * Q(100, 129))}
        bound = min(
            harmonic(p[a], p[b]) + harmonic(p[-a], p[-b])
            for a in (0, 1)
            for b in (0, 1)
        )
        value += (
            Q(1275, 1000) * (1 - lo) * lo**m * bound / (4 * (1 - lo ** (2 * m + 1)))
        )
    return value


if __name__ == "__main__":
    if not 3 * 1290**2 < 5 * 1000**2 < 3 * 1291**2:
        raise ArithmeticError("slope endpoints")
    for i in range(763, 769):
        result = subtotal(Q(i, 1000))
        if result <= Q(4706, 10000):
            raise ArithmeticError(i)
        print(i, "floor at 1e-9", result * 10**9 // 1)
    print("PASS")
