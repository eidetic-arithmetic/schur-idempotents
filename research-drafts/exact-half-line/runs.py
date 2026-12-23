"""Exact tests for the run criterion in runs.tex. Python 3.10+, NumPy, python-flint."""
from fractions import Fraction as F
from pathlib import Path
import json

import asymmetric
import greedy
from interval3 import comparison, overlap, reflected, tails
from interval7 import S, check

ROOT = Path(__file__).parent


def words(q, n, k):
    """Order of the rooted upper tests. n = 0 denotes the asymmetric criterion."""
    if n == 0:
        return asymmetric.words(q)
    block = [q]*n
    if k == -1:
        return [block]
    p = q+2
    return [block+[p]*(k+1)] + [block+[p]*j+[q] for j in range(k+1)]


def pieces(q, n, k, d=22):
    b, p = (q+1)//2, q+2
    yield b, [q]*n, d
    for j in range(k+1):
        word = [q]*n+[p]*j
        yield b, word, b+2
        yield b, word+[p], d


def money(price):
    a = S*F(price)
    check(a.denominator == 1, "exact price")
    return int(a)


def periodic(q, lower, upper, thresholds):
    data = json.loads((ROOT / f"runs{q}.json").read_text())
    check(all(type(w) is int for x in data for w in x), "integer weights")
    lo, hi = greedy.estimates(greedy.blocks(q, 0), data[0], 22, True)
    check(F(upper[0]) < lo <= hi < F(upper[1]), "upper endpoint")
    asymmetric.periodic(data[1:6], q, 22, *map(F, lower))
    runs = max(n for n, k, price in thresholds)
    costs = []
    for i in range(1, runs+1):
        _, hi = greedy.estimates(greedy.blocks(q, i), data[5+i], max(4, 19//i))
        costs.append(hi)
    j = 6+runs
    for n, k, price in thresholds:
        bound = F(price)
        check(max(costs[:n]) < bound, "cost of run with separator")
        for piece in pieces(q, n, k):
            m, marks = reflected(*piece)
            _, hi = greedy.estimates(greedy.cell(m, marks), data[j], max(3, 20//len(marks)))
            check(hi < bound, "reflected piece")
            j += 1
        print(f"Verified all periodic tests for q={q}, n={n}, k={k} below {price}")
    check(j == len(data), "periodic test count")


def rooted(q, n, k, lo, hi, length, boost, extra, cosh, d=3):
    print(f"Rooted tests for q={q}, n={n}, k={k}")
    overlap(F(cosh), F(lo), length, F(boost, 10**6))
    path = ROOT / f"runs{q}-{n}.json.xz"
    comparison(path, *tails(words(q, n, k), d, length, boost, extra),
               money(lo), money(hi))


FIVE = [
    (0, 0, "1.2840757", "1.2848",    50, 9, 16, "1.0085"),
    (1, 3, "1.2848",    "1.286036",  52, 7, 14, "1.009"),
    (2, 0, "1.286036",  "1.28683",   46, 9, 16, "1.01"),
    (3, 0, "1.28683",   "1.28753",   46, 9, 12, "1.01"),
    (5, -1, "1.28753",  "1.28802",   46, 9, 10, "1.01"),
    (9, -1, "1.2875",   "1.2885441", 46, 9,  6, "1.01"),
]


def periodic5():
    tests = [(n, k, lo) for n, k, lo, *_ in FIVE[1:-1]] + [(9, -1, "1.28802")]
    periodic(5, ("1.2840757", "1.28407574"), ("1.288544", "1.28854401"), tests)


if __name__ == "__main__":
    periodic5()
    for row in FIVE:
        rooted(5, *row)
