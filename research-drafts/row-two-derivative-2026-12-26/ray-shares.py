#!/usr/bin/env python3
"""Integer Gram trials for ray-shares.md."""

from pathlib import Path

D = 10**7
T = 127516
n = 11
m = 2 * n + 1
trials = [
    (253, dict(x=1)),
    (-437, dict(x=-1)),
    (350, dict(g=1)),
    (692, dict(g=1, x=1)),
    (2756, dict(g=4, x=3, y=1)),
    (3694, dict(b=2, g=3, y=6)),
    (650, dict(g=1, y=1)),
    (522, dict(x=1, y=1)),
]


def verify(data, bound, x=0, y=0, b=0, g=0):
    rank = next(data)
    assert 1 <= rank <= 2 * m
    r = [max(0, next(data)) * D for i in range(2 * m)]
    V = [[next(data) for i in range(2 * m)] for _ in range(rank)]

    def Z(i, j):
        return sum(v[i] * v[j] for v in V)

    def coeff(i, j):
        if (i, j) == (n, n + 1):
            return x
        if (i, j) == (n - 1, n):
            return y
        if i >= m and j == m + n:
            return g
        if i >= m and j == m + n - 1:
            return b
        return 0

    for k in (0, m):
        for i in range(k, k + m):
            for j in range(i + 1, k + m):
                s = coeff(i, j) * D**2 + 2 * Z(i, j) + r[i] + r[j]
                if s < 0:
                    r[j] -= s
    cross = sum(Z(j, j + m) for j in range(m)) - sum(
        Z(j + 1, j + m) for j in range(m - 1)
    )
    assert cross < 0
    h = -200000 * cross - T * (sum(Z(i, i) for i in range(2 * m)) + sum(r))
    assert 1000 * h > bound * T * D**2


if __name__ == "__main__":
    data = iter(map(int, Path(__file__).with_suffix(".dat").read_text().split()))
    for v, kw in trials:
        verify(data, v, **kw)
    assert next(data, None) is None
    print("eight Gram bounds verified")
