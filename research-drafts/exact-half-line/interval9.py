"""A second interval below the tripod. Run as in interval9.tex."""
from fractions import Fraction as F
import json
from pathlib import Path

import interval7 as proof
from interval7 import check, G, S
from extension7 import comparison, overlap
import greedy

FILE = Path(__file__)
LEVEL = 1277500000000
LOW = 1281421000000
HIGH = 1281611300000
A = proof.mask(67, [3], G)
for j in range(3, 67):
    A[(j+1)//2, j//2] = G*1000030//1000000
check((G*1000030) % 1000000 == 0, "exact edge scale")
B = proof.mask(72, [5+9*j for j in range(8)])


def endpoints():
    data = json.loads(FILE.with_suffix(".json").read_text())
    check(len(data) == 8, "periodic cases")
    for k, x in enumerate(data):
        check(all(type(w) is int for w in x), "periodic weights")
        lo, hi = greedy.estimates(greedy.blocks(9, k), x, max(3, 18//max(1, k)),
                                  k in (0, 7))
        if not k:
            check(F("1.28161125") < lo <= hi < F("1.28161126") < F(HIGH, S), "full comb")
        elif k < 7:
            check(hi < F("1.281346"), "short runs")
        else:
            check(F("1.28138797") < lo <= hi < F("1.28138813"), "seven marks")
    x = json.loads(FILE.with_name("extension9.json").read_text())
    check(all(type(w) is int for w in x), "reflected weights")
    sites = [5+9*i for i in range(8)]
    sites += [157-j for j in reversed(sites)]
    _, hi = greedy.estimates(greedy.cell(158, sites), x, 3)
    check(hi < F("1.281285"), "terminal run")
    print("1.28138797 < R(9,7) < 1.28138813 and 1.28161125 < T_9 < 1.28161126")


if __name__ == "__main__":
    endpoints()
    overlap(F("1.0063"), F("1.28138797"), 64, F("0.000030"))
    proof.verify(FILE.with_suffix(".json.xz"), A, B, LOW, HIGH)
    comparison("interval9.json.xz", "extension9.json.xz", A, B, LOW, LEVEL)
