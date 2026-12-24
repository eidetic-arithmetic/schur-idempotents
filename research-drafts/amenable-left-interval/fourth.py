"""Exact bounds on the balanced tree cost in fourth.tex."""

from fractions import Fraction as Q


def verify():
    walks = [1]
    coefficient = partial = Q(1)
    for n in range(1, 1001):
        # walks[i] counts paths to the root from one vertex at level i.
        walks = [3 * (walks[1] if n > 1 else 0)] + [
            walks[i - 1] + (2 * walks[i + 1] if i + 1 < n else 0)
            for i in range(1, n + 1)
        ]
        coefficient *= Q(3 - 2 * n, 2 * n)
        if n % 2 == 0:
            partial += coefficient * walks[0] / 3**n
    lower = partial - Q(8, 9) ** 500
    digits = 133800991813542141722
    assert lower > 0
    assert Q(digits, 10**20) ** 2 < 2 * lower**2
    assert 2 * partial**2 < Q(digits + 1, 10**20) ** 2
    print(digits, "units of 1 / 10^20")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify()
