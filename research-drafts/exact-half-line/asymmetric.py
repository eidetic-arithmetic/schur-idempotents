"""Check the half-line from spacing five. See asymmetric.tex."""
from fractions import Fraction as F
import json
from pathlib import Path

from interval3 import reflected, tails, comparison, overlap
from interval7 import S, check
import greedy

FILE = Path(__file__)
LOW, HIGH = 1288544000000, 1289166000000


def words(q):
    p, r = q+2, q+4
    return [(q, r, p), (q, q), (q, p), (q, r, q)]


def pieces(q, d):
    b, p, r = (q+1)//2, q+2, q+4
    return [(b, [q], b+4), (b, [q, r], b+2),
            (b, [q], d), (b, [q, p], d)]


def periodic(data, q, d, l, h):
    weights, *tests = data
    check(all(type(w) is int for w in weights), "integer weights")
    lo, hi = greedy.estimates(greedy.cell(q+2, [0]), weights, 22, True)
    check(l < lo <= hi < h, "periodic endpoint")
    for j, (piece, x) in enumerate(zip(pieces(q, d), tests, strict=True)):
        check(all(type(w) is int for w in x), "integer weights")
        a = greedy.cell(*reflected(*piece))
        _, hi = greedy.estimates(a, x, 7 if j < 2 else 5)
        check(hi < l, "reflected upper bound")
    print(f"Verified the periodic endpoint T_{q+2} and four reflection bounds")


if __name__ == "__main__":
    periodic(json.loads(FILE.with_suffix(".json").read_text()), 3, 22,
             F(LOW, S), F("1.28854401"))
    overlap(F("1.0119"), F(LOW, S), 42, F("0.000006"))
    comparison(FILE.with_suffix(".json.xz"), *tails(words(3)), LOW, HIGH)
