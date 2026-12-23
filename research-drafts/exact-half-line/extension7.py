"""Check the extension of the spacing-seven interval. See extension7.tex."""
from fractions import Fraction as F
import json
from pathlib import Path

import interval7 as proof
from interval7 import check, S
import greedy

FILE = Path(__file__)
LEVEL = 1278000000000


def endpoint():
    data = json.loads(FILE.with_name("greedy.json").read_text())
    for k in range(1, 8):
        x = data[k]
        check(all(type(w) is int for w in x), "periodic weights")
        lo, hi = greedy.estimates(greedy.blocks(7, k), x, max(3, 18//k), k == 7)
        if k < 7:
            check(hi < F("1.28364"), "short runs")
        else:
            check(F("1.2837081") < lo <= hi < F("1.2837087"), "seven marks")
    x = json.loads(FILE.with_suffix(".json").read_text())
    check(all(type(w) is int for w in x), "reflected weights")
    sites = [4+7*i for i in range(8)]
    sites += [125-j for j in reversed(sites)]
    _, hi = greedy.estimates(greedy.cell(126, sites), x, 3)
    check(hi < F("1.283548"), "reflected terminal piece")
    print("1.2837081 < R(7,7) < 1.2837087 and terminal reflection below 1.283548")


def overlap(b=F('1.008'), target=F('1.2837081'), N=52, extra=F('0.000064')):
    # U_{N-1}(b) = sinh(Nu)/sinh(u) with cosh(u)=b.
    check(F("1.27324")*b < target, "path budget")
    prev, term = F(0), F(1)
    for _ in range(N-1):
        prev, term = term, 2*b*term-prev
    check(2*extra*(b*b-1)*term**2 > 1, "overlap")


def comparison(base="interval7.json.xz", extension="extension7.json.xz",
               mask_a=proof.A, mask_b=proof.B, low=proof.LOW, level=LEVEL):
    uppers, _, rows = proof.read(FILE.with_name(base))
    extra, mixtures = proof.read(FILE.with_name(extension))
    for gram in extra:
        proof.lower(*gram, level=level, mask=mask_a)
    slopes = [sum(data[:sum(mask_b.shape)]) for _, data, _ in uppers]
    expanded = [slopes[0]]*3 + [0, 0] + [v for m in slopes[1:] for v in (m, m)]
    pts, bounds = proof.bounds(uppers)
    check(len(expanded) == len(bounds) and len(mixtures) == len(rows), "lists")
    adj = [b-((low-level)*m)//S for b, m in zip(bounds, expanded)]
    cells = [row[:5]+mix for row, mix in zip(rows, mixtures)]
    forms = proof.lower_forms(extra)
    proof.cover(pts, adj, forms, cells)
    print(f"Extended {len(cells)} cones using {len(extra)} Grams and {len(forms)} forms")


if __name__ == "__main__":
    greedy.check()
    endpoint()
    overlap()
    proof.verify(FILE.with_name("interval7.json.xz"))
    comparison()
