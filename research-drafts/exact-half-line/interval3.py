"""Exact comb interpolation across the tripod. See interval3.tex.

Run with Python 3.10+, NumPy and python-flint. Common certificate routines
are in interval7.py, greedy.py, extension7.py and rays.py in this folder.
"""
from fractions import Fraction as F
from pathlib import Path
import json

import interval7 as proof
from interval7 import G, S, check
from extension7 import overlap
import greedy

FILE = Path(__file__)
LOW = 1289165800000
HIGH = 1290464000000
GAPS = ((3, 5, 5), (3, 3), (3, 5, 3))


def reflected(left, word, right):
    """Reflect the piece with the indicated gaps, with bare sites at both ends."""
    marks = [left]
    for step in word:
        marks.append(marks[-1]+step)
    m = 2*(marks[-1]+1+right)
    return m, marks+[m-1-i for i in reversed(marks)]


def patterns(q, k, u, end):
    p = q+2
    b = (q+1)//2
    for i in range(k+1):
        for j in range(u+1):
            m, marks = reflected(b+int(i < k), [p]*i+[q]+[p]*j, b+1)
            yield m, marks, max(3, 16//len(marks))
    for j in range(u+1):
        yield *reflected(b, [q]+[p]*j, end), 4

    yield *reflected(b+1, [q, p, p], end), 4
    yield *reflected(b, [p, q, p, p], end), 4


def endpoints():
    data = json.loads(FILE.with_suffix(".json").read_text())
    jobs = [(5, [0], 22), (3, [0], 19), *patterns(3, 11, 1, 22)]
    for i, ((n, marks, width), x) in enumerate(zip(jobs, data, strict=True)):
        check(all(type(w) is int for w in x), "integer weights")
        lo, hi = greedy.estimates(greedy.cell(n, marks), x, max(width, 7) if i == 2 else width, i < 3)
        if i == 1:
            check(lo > F(HIGH, S), "upper periodic endpoint")
        elif i == 2:
            check(F(LOW, S) < lo <= hi < F("1.289166"), "alternating 3,7")
        else:
            check(hi < F(LOW, S), "reflection upper bound")
    print("Verified the three periodic endpoints and 27 reflection bounds")


def tails(gaps=GAPS, d=1, length=42, boost=6, tail=16):
    """Boost in millionths. The root is the first spine site, indexed by zero."""
    a = proof.mask(d+length, [d], G)
    check(G*boost % 10**6 == 0, "edge scale")
    for j in range(d, d+length):
        a[(j+1)//2, j//2] += G*boost//10**6
    matrices = []
    for word in gaps:
        marks = [d+2]
        for step in word:
            marks.append(marks[-1]+step)
        matrices.append(proof.mask(marks[-1]+tail, marks))
    return a, matrices


def comparison(path, a, matrices, low, high):
    (rays, *tests), cones, upper_level, lower_level = proof.read(path)
    check(len(tests) == len(matrices) and low < high, "comparison format")
    levels = (high, low)
    budgets = [[] for _ in levels]
    for mask, bounds in zip(matrices, tests, strict=True):
        slopes = []
        for x, (data, value) in zip(rays, bounds, strict=True):
            proof.upper(x, data, value, mask=mask, level=high)
            slopes.append(sum(data[:sum(mask.shape)]))
        for level, budget in zip(levels, budgets, strict=True):
            budget.append([value-(high-level)*slope//S
                           for (_, value), slope in zip(bounds, slopes, strict=True)])
    print(f"Verified {len(rays)} upper tests on each of {len(matrices)} tails")
    for level, budget, (grams, mixtures) in zip(
            levels, budgets, (upper_level, lower_level), strict=True):
        for gram in grams:
            proof.lower(*gram, mask=a, level=level)
        worst = [max(values) for values in zip(*budget, strict=True)]
        pts, values = proof.bounds([[x, [], b]
                                    for x, b in zip(rays, worst, strict=True)])
        check(all(len(c) == 5 for c in cones), "dimension")
        cells = [c+m for c, m in zip(cones, mixtures, strict=True)]
        forms = proof.lower_forms(grams)
        proof.cover(pts, values, forms, cells)
        print(f"At {level}/{S} verified {len(cells)} cones, "
              f"{len(grams)} Grams and {len(forms)} forms")


if __name__ == "__main__":
    endpoints()
    overlap(F("1.0125"), F(LOW, S), 42, F("0.000006"))
    comparison(FILE.with_suffix(".json.xz"), *tails(), LOW, HIGH)
