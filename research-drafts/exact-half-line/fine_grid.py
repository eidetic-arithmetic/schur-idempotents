"""Exact constants and file joins in fine.tex. Use Python 3."""
from fractions import Fraction as F
from pathlib import Path
import lzma
import re


def check(ok):
    if not ok:
        raise ValueError("constant or data mismatch")


def series(x, hyper):
    value = sum(x**(2*j+1) * (1 if hyper else (-1)**j) / (2*j+1)
                for j in range(40))
    error = x**81 / (1-x*x)
    return value-error, value+error


def check_mesh():
    src = Path("fine.hpp").read_text()
    x = src.split("constexpr Real x[]={")[1].split("};")[0]
    pts = [F(s.strip()[:-1]) for s in x.split(",")]
    check(len(pts) == 7)
    eta = F(1, 2**70)
    for j, v in enumerate(pts):
        check((v*(1-eta))**7 < 2**j < (v*(1+eta))**7)
    a, b = series(F(1, 3), True)
    c, d = series(F(1, 5), False)
    e, f = series(F(1, 239), False)
    v = F(re.search(r"sum\(terms\)\*widen_f\(([\d.]+)L", src)[1])
    check(v*(1-eta) < 4*a/(7*(16*d-4*e))
          < 4*b/(7*(16*c-4*f)) < v*(1+eta))
    print("Grid and weight relative errors below 2^-70")


def ranges(name):
    data = lzma.decompress(Path(name).read_bytes()).decode().splitlines()
    prices, leaves, cap = [], [], None
    j = 0
    while j < len(data):
        row = data[j].split()
        check(len(row) == 10 and row[4] == "-512")
        low, high = (F(float(s)) for s in row[:2])
        check(low < high and (not prices or prices[-1][0] == high))
        prices.append((low, high))
        labels, seeds, arcs = map(int, data[j+1].split())
        check(labels == 1 and 1 <= arcs <= 15)
        info = data[j+3:j+4+78]
        if cap is None:
            cap = info
        check(cap == info and info[1:40] == info[40:])
        check(info[0].split()[-2:] == ["39", "39"])
        j += 4+78
        leaves += [int(s.split()[1]) for s in data[j:j+seeds]]
        j += seeds
        for s in data[j:j+arcs]:
            _, _, d, l, h, _ = s.split()
            leaves.append(int(d))
            check(F(".15") < F(float(l)) < F(float(h)) < F(".975"))
        j += arcs
    check(j == len(data) and all(d % 2 for d in leaves))
    print(name, len(prices), min(leaves), max(leaves))
    return prices[-1][0], prices[0][1], cap


if __name__ == "__main__":
    check_mesh()
    a, b, c = ranges("fine.dat.xz")
    d, e, f = ranges("scales-b.dat.xz")
    g, h, i = ranges("scales-a.dat.xz")
    check(c == f == i and b == d and e == g)
    check(a < F("1.274705123673335") and h > F("1.274937642416162"))
    print("Connected ranges", float(a), float(h))
