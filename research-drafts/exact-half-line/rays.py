"""Certify the part of the first derived set through 1.2745.

Run with Python 3.10+ and NumPy. Only integer and rational tests accept
candidates. The integer product uses two limbs to keep int64 products exact.
"""
from fractions import Fraction as F
from itertools import combinations
import json
from math import isqrt
import os
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from ends import check_pi, check_lower, require

ROOT = Path(__file__).resolve().parent
TARGET = F(12745, 10000)
SCALE = 10**15


def matrix_product(a, b):
    """Exact a @ b.T for signed int64 inputs of absolute value <= 2*10^15."""
    base = 10**8
    require(a.dtype == b.dtype == np.int64, "integer inputs")
    require(a.shape[1] == b.shape[1] <= 512, "length")
    for v in (a, b):
        require(int(v.min()) >= -2*SCALE and int(v.max()) <= 2*SCALE,
                "entry bound")
    # The bounds imply that each digit has magnitude < base, hence every
    # single product sum is at most 512*base**2 < 2**63. Recombine in Z.
    ah, al = np.divmod(a, base)
    bh, bl = np.divmod(b, base)
    top = (ah @ bh.T).astype(object)
    middle = (ah @ bl.T).astype(object) + (al @ bh.T).astype(object)
    bottom = (al @ bl.T).astype(object)
    return (top*base + middle)*base + bottom


def round_trial(v):
    require(np.isfinite(v).all() and abs(v).max() < 2.0, "finite trial")
    return np.rint(v*SCALE).astype(np.int64)


def rays(k, extra, n):
    """One finite ray through n edges past the last mark. -1 is the fork."""
    if k == -1:
        nodes = [-2, -1, -4, -3]+list(range(n+1))
        edges = [(-2, -1), (-1, 0), (-4, -3), (-3, 0)]
        last = n
    else:
        require(k >= 2 and k % 2 == 0 and len(set(extra)) == len(extra)
                and all(i in range(0, k, 2) for i in extra), "sites")
        last = k+n
        nodes = list(range(last+1)) + [-j-1 for j in (k, *extra)]
        edges = [(j, -j-1) for j in (k, *extra)]
    edges += [(i, i+1) for i in range(last)]
    a = np.zeros((len(nodes), len(nodes)), dtype=np.int64)
    for u, v in edges:
        i, j = nodes.index(u), nodes.index(v)
        a[i, j] = a[j, i] = 1
    b = a.copy()
    tip = nodes.index(last)
    b[tip, tip] = 1
    return a, b, nodes


def trials(b, x):
    """Only candidate generation uses floating point."""
    w = np.asarray(x, float)/10**18
    eigen, basis = np.linalg.eigh(w[:, None]*b*w)
    signs = np.where(eigen < 0, -1, 1).astype(np.int64)
    rows = round_trial(basis*np.sqrt(abs(eigen))/w[:, None])
    return rows, rows*signs, round_trial((basis*signs)@basis.T)


def bounds(a, b, rows, cols, polar, weights):
    residual = abs(b.astype(object)*SCALE**2 - matrix_product(rows, cols))
    row_cost = (rows.astype(object)**2).sum(1) + residual.sum(1)
    col_cost = (cols.astype(object)**2).sum(1) + residual.sum(0)
    upper = F(max(row_cost.max(), col_cost.max()), SCALE**2)

    gram = matrix_product(polar, polar)
    norm = isqrt(int(abs(gram).sum(1).max()))+1
    z = np.array(weights, dtype=object)
    require(all(type(i) is int and i > 0 for i in z), "positive weights")
    total = z @ z
    lower = F(z @ ((a*polar).astype(object) @ z), total*norm)
    require(0 < lower <= upper, "test bounds")
    return lower, upper, norm, total


def free_sites(k, extra, a, nodes, polar, z, lower, upper, norm, total):
    """Check that a signed combination of old rows supplies a new leaf."""
    if k == -1:
        return set()
    usable = set()
    v = {nodes.index(-k-1): 1}
    for j in range(k-2, -1, -2):
        v = {i: -m for i, m in v.items()}
        v[nodes.index(j+1)] = 1
        if j in extra:
            continue
        s = nodes.index(j)
        target = sum(m*a[i] for i, m in v.items())
        require(target[s] == 1 and np.count_nonzero(target) == 1, "singleton")
        gain = sum(F(m*int(polar[i, s])*z[s], norm*z[i]) for i, m in v.items())
        size = total*sum(F(m*m, z[i]**2) for i, m in v.items())
        if (0 <= gain < lower and
                2*size*(upper-lower)*upper < (lower-gain)**2):
            usable.add(j)
    return usable


def check_one(record):
    k, other, n = record["k"], record["other"], record["n"]
    require(n > 0, "positive tail")
    a, b, nodes = rays(k, other, n)
    rows, cols, polar = trials(b, record["x"])
    z = record["z"]
    lo, hi, norm, total = bounds(a, b, rows, cols, polar, z)
    usable = free_sites(k, other, a, nodes, polar, z, lo, hi, norm, total)
    return lo, hi, k, frozenset(other), usable


def obstruction_masks():
    """Edges for all extra exclusions used in the structural proof."""
    def graph(length, extra, marks=()):
        edges = [(j, j+1) for j in range(length)] + list(extra)
        edges.extend((j, -101-2*j if j % 2 == 0 else -100-2*j) for j in marks)
        nodes = sorted({i for e in edges for i in e})
        x = [i for i in nodes if i % 2 == 0]
        y = [i for i in nodes if i % 2 != 0]
        mat = [[0]*len(y) for _ in x]
        for u, v in edges:
            if u % 2:
                u, v = v, u
            mat[x.index(u)][y.index(v)] = 1
        return mat
    fork = [(0, -1), (-1, -2), (0, -3), (-3, -4)]
    yield "long", graph(48, fork+[(-4, -5)])
    yield "third", graph(20, fork+[(0, -5)])
    yield "mark22", graph(162, [], [22])
    for j in range(3, 22, 2):
        yield f"odd{j}", graph(j+96, [], [2, j])
    for j in range(1, 20):
        yield f"fork{j}", graph(j+90, fork, [j])
    for j in (16, 18):
        yield f"last{j}", graph(148, [], [20, j])


def format_sites(s):
    return ",".join(str(i) for i in sorted(s)) or "-"


def check():
    check_pi()
    data = json.loads((ROOT/"rays.json").read_text())
    for name, matrix in obstruction_masks():
        check_lower(name, matrix, data["obstructions"][name], 1274500)

    table = (ROOT/"rays.table").read_text().splitlines()[1:]
    results = sorted(check_one(entry) for entry in data["rays"])
    require(len(table) == len(results), "table length")
    require(len(results) == 23 and sum(k == -1 for _, _, k, _, _ in results) == 1,
            "list length")
    gaps = []
    previous = F(1273240, 10**6)
    print("index k   extra sites   inert sites                lower        upper")
    for i, (lo, hi, k, extra, free) in enumerate(results, 2):
        require(previous < lo <= hi < TARGET, "separation")
        number, last, end, left, right, marks = table[i-2].split()
        optional = set(range(0, int(end)+1, 2)) if end != "-" else set()
        require(int(number) == i and int(last) == k and marks == format_sites(extra)
                and free == optional, "table pattern")
        require(F(int(left), 10**9) < lo and hi < F(int(right), 10**9),
                "table enclosure")
        gaps.append(lo-previous)
        previous = hi
        print(f"{i:2}   {k:2}  {format_sites(extra):12}  {format_sites(free):23}"
              f" {lo*10**12//1}  {-((-hi*10**12)//1)}")
    print("Numerators above have denominator 10^12.")
    print("Smallest certified separation exceeds",
          min(gaps)*10**12//1, "/ 10^12.")

    count = 0
    for k in range(8, 22, 2):
        for m in range(k//2+1):
            for sites in combinations(range(0, k, 2), m):
                s = set(sites)
                if k == 20 and s.intersection({16, 18}):
                    continue
                covering = [p for p, (_, _, j, core, free) in enumerate(results)
                            if k == j and core <= s <= core | free]
                require(len(covering) == 1, f"coverage at {k}, {sites}")
                count += 1
    print(count, "site sets covered. Exactly 24 derived values including 4/pi.")


if __name__ == "__main__":
    check()
