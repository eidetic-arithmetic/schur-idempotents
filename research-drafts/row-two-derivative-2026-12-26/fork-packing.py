"""Pack distinct prices in the first 1.4e-19 above the minimum.

See fork-packing.tex. Also needs fork-limit.py and its inputs.
"""

from fractions import Fraction
from functools import lru_cache
import json
import lzma
from pathlib import Path
from runpy import run_path
import tempfile
import time

import numpy as np

here = Path(__file__).resolve().parent
cert = run_path(str(here / "fork-limit.py"))
check = cert["check"]
M0 = 10630676  # denominator 100000
S = 1 << 130
unit = 10**90
depth = 8
starts = [70, 69, 69, 69, 69, 68, 68, 69, 70]
budgets = [132, 500, 1900, 4300, 3000, 1600, 830, 380, 160]  # units 10^-23


def trials():
    data = json.loads(lzma.decompress((here / "fork-limit.json.xz").read_bytes()))
    cases = [data["365.%d" % f] for f in range(9)]
    data = json.loads(lzma.decompress((here / "fork-prices.json.xz").read_bytes()))[
        "cylinders"
    ]
    word = max(
        (s for s, c in data.items() if c["side"] == "lower"), key=lambda s: (len(s), s)
    )
    A = [i + 1 for i, u in enumerate(word) if u == "1"]
    check(len(word) == 61 and max(A) == 61)
    # Fractions before rounding the pairs to binary128.
    roots = [sum(Fraction(float.fromhex(x)) for x in v[0].split()) for v in cases]
    order = [0, 8, 7, 6, 5, 4, 3, 2, 1]
    for i, j in zip(order, order[1:]):
        check(roots[i] + Fraction(budgets[i] + 31, 10**23) < roots[j])
    check(
        roots[1] + Fraction(budgets[1] + 31, 10**23) < roots[0] + Fraction(14, 10**20)
    )
    return A, cases


def enclose(box):
    K, E, a, A, R = box.run()
    p = box.p
    check(106.3067 < 2 * (4 * p[0] + sum(p[1:])) < 106.3068)
    check(p[-1] < 1.0e-60)
    check(R[0] + R[box.h + 1 :: 2].sum() < 0.00003)
    check(np.max(abs(K)) < 1 and np.max(abs(A)) < 1)
    check(max(A + np.maximum(0, -K) @ E) < 0.000009)
    f = box.first
    return K[f:, f:], E[f:], a[f:], A[f:], p[box.m + 2 + f : cert["size"] + 2]


def grid(x):
    def down(y):
        u, v = float(y).as_integer_ratio()
        return u * S // v

    return np.array([down(y) for y in x.flat], dtype=object).reshape(x.shape)


def multipliers(K, i, idx, masks):
    if len(idx) == 0:
        return np.zeros(masks.shape, dtype=object)
    used = masks.astype(float)
    square = K[np.ix_(idx, idx)]
    block = square[None, :, :] * used[:, :, None] * used[:, None, :]
    block += np.eye(len(idx))[None, :, :] * (1 - used[:, None, :])
    rhs = K[i, idx] * used
    # Proposals only. All tests below work for any nonnegative multipliers
    # on the indicated masks.
    lam = np.linalg.solve(block.transpose(0, 2, 1), rhs[:, :, None])[:, :, 0]
    y = grid(np.maximum(lam, 0.0) * used)
    check((y >= 0) & ((y == 0) | masks))
    return y


def costs(K, E, a, A, p, memory=depth):
    k = grid(K)
    cap = grid(E) + 1
    lo = grid(a)
    hi = grid(A) + 1
    mass = grid(p)
    n = len(p)
    check(np.min(cap) > 0 and np.min(mass) > 0)
    lower = [[0] * (1 << memory) for _ in range(n)]
    upper = [[0] * (1 << memory) for _ in range(n)]
    for i in range(n):
        l = min(memory, i)
        idx = np.arange(i - 1, i - 1 - l, -1)
        h = np.arange(1 << l)
        masks = ((h[:, None] >> np.arange(l)[None, :]) & 1).astype(bool)
        lam = multipliers(K, i, idx, masks)
        # C = K_i - lambda K_idx at scale S^2.
        y = k[i, : i + 1] * S - lam @ k[idx, : i + 1]
        cm = y - lam.sum(axis=1)[:, None]
        cp = y + S
        dm = cm[:, i]
        dp = cp[:, i]
        check(min(dm) > 0)
        # Penalize only earlier coordinates allowed to be positive.
        W = np.broadcast_to(cap[:i], (len(h), i)).copy()
        W[:, idx] = W[:, idx] * masks
        # A height numerator carries S^3. Height at h=0 carries S.
        left = (lo[i] * S - lam @ hi[idx]) * S - (W * np.maximum(0, cp[:, :i])).sum(1)
        right = (hi[i] * S - lam @ lo[idx]) * S + (W * np.maximum(0, -cm[:, :i])).sum(1)
        left = np.maximum(left, 0)
        right = np.maximum(right, 0)
        height = left // dp
        # Both minima over all submasks, since the active set can vary.
        for j in range(l):
            pos = h[(h >> j) & 1 != 0]
            sub = pos ^ (1 << j)
            left[pos] = np.minimum(left[pos], left[sub])
            height[pos] = np.minimum(height[pos], height[sub])
        for m in range(1 << l):
            num = unit * 10 * 9995 * mass[i] * left[m] * height[m]
            den = 2 * M0 * S**5
            lower[i][m] = num // den
            num = unit * 10 * 10005 * (mass[i] + 1) * right[m] ** 2
            den = 2 * M0 * dm[m] * S**5
            upper[i][m] = (num + den - 1) // den
            check(0 <= lower[i][m] <= upper[i][m])
    return lower, upper


def dynamic(low, up, budget, mode=3, bits=14):
    n, h = len(low), len(low[0])
    total = [[0] * h for _ in range(n + 1)]
    lower = [[0] * h for _ in range(n + 1)]
    trial = [[None] * h for _ in range(n)]
    shift = [0] * (n + 1)
    for i in range(n - 1, -1, -1):
        for w in range(h):
            k = (2 * w) % h
            lower[i][w] = max(lower[i + 1][k], low[i][w] + lower[i + 1][k + 1])
            total[i][w] = max(total[i + 1][k], up[i][w] + total[i + 1][k + 1])
            l = low[i][w]
            if l > 0:
                cs = [l] + [
                    l + low[i + j][(2 ** (j - 1) * (k + 1)) % h]
                    for j in range(1, min(mode + 1, n - i))
                ]
                trial[i][w] = tuple(x for x in cs if x and x <= total[i + 1][k] + 1)
        shift[i] = max(0, max(total[i]).bit_length() - bits)

    def cap(i, w, x, b):
        if x >= b or x > lower[i][w]:
            return 0
        if i == n:
            return 1
        s = shift[i]
        if x > 0:
            x = (((x - 1) >> s) + 1) << s
        if b > total[i][w]:
            b = total[i][w] + 1
        else:
            b = b >> s << s
        if x >= b:
            return 0
        return split(i, w, x, b)

    @lru_cache(maxsize=None)
    def split(i, w, x, b):
        k = 2 * w % h
        l = low[i][w]
        u = up[i][w]
        if b <= u:
            return cap(i + 1, k, x, b)
        if l > total[i + 1][k]:
            return cap(i + 1, k, x, b) + cap(i + 1, k + 1, max(x - l, 0), b - u)

        c = max(cap(i + 1, k, x, b), cap(i + 1, k + 1, max(x - l, 0), b - u))
        if trial[i][w]:
            for t in trial[i][w]:
                if x < t < b:
                    c = max(c, cap(i + 1, k, x, t) + cap(i + 1, k + 1, t - l, b - u))
        return c

    ans = cap(0, 0, 0, budget)
    size = split.cache_info().currsize
    split.cache_clear()
    return ans, size


def main():
    check(np.finfo(np.longdouble).eps <= 2**-63)
    check(np.finfo(float).eps == 2**-52)
    np.seterr(over="raise", invalid="raise", divide="raise", under="ignore")
    A, cases = trials()
    ans = 0
    t = time.perf_counter()
    with tempfile.TemporaryDirectory() as root:
        lib = cert["build"](root)
        for f, v in enumerate(cases):
            marks = A + [61 + f] if f else A
            data = cert["initial"](lib, marks, v)
            first = starts[f] - max(marks) - 1
            check(first >= 0)
            box = cert["Box"](marks, first, *data)
            low, up = costs(*enclose(box))
            count, states = dynamic(low, up, budgets[f] * (unit // 10**23))
            ans += count
            print(
                "offset",
                f,
                "from",
                starts[f],
                "packed",
                count,
                "states",
                states,
                "seconds",
                round(time.perf_counter() - t),
                flush=True,
            )
    check(ans > 2 * 10**22)
    print("PASS", ans, flush=True)


if __name__ == "__main__":
    main()
