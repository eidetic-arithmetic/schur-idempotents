"""Exact bulk bounds used in sided-girth.tex. Python 3, standard library only."""

from fractions import Fraction
from math import comb


def lower_bound(a, b, n):
    """Start on the degree-b side. Evaluate the binomial minorant."""
    layer = [1]
    moments = [Fraction(1)]
    for step in range(2 * n):
        updated = [0] * (len(layer) + 1)
        for j, count in enumerate(layer):
            degree = a if j % 2 else b
            if j:
                updated[j - 1] += count
            updated[j + 1] += count * (degree - int(j > 0))
        layer = updated
        if step % 2:
            moments.append(Fraction(layer[0], (a * b) ** len(moments)))

    coefficient = value = total = Fraction(1)
    for k in range(1, n + 1):
        complement = sum(
            (-1) ** j * comb(k, j) * moments[j] for j in range(k + 1)
        )
        coefficient *= Fraction(2 * k - 3, 2 * k)
        value += coefficient * complement
        total += coefficient
    return a * (value - total * complement)


if __name__ == "__main__":
    cases = [(3, 3, 80, 1516), (3, 4, 20, 1550), (3, 5, 32, 1620),
             (4, 4, 64, 1722), (5, 5, 12, 1781), (6, 6, 20, 2000)]
    for a, b, n, target in cases:
        bound = lower_bound(a, b, n)
        if 1000 * bound <= target:
            raise ArithmeticError((a, b, n, target))
        print(f"{a} {b}  order {n:2d}  floor(10^6 L) = {int(10**6 * bound)}")
