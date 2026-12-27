"""Bound the actual input and the tail parameters on short prefixes.

Only the supplementary test for indices 80,...,349. See fork-horizon.tex.
"""

import argparse
from pathlib import Path
from runpy import run_path
import tempfile
import time

import numpy as np

here = Path(__file__).resolve().parent
tight = run_path(str(here / "fork-tight.py"))
cover = tight["cover"]
check = cover["check"]
sites = np.array([54, 56, 58, 60, 62, 64, 66, 68, 70, 72, 74, 84, 100, 118])
entry = tight["entry"]
entry.__globals__["sites"] = sites
entry.__globals__["bands"] = np.array([1.0e-7, 0.0065])
grid = np.r_[
    0.0,
    np.cumprod(np.full(2500, 128.0 / 129))[::-1],
    1.0,
    np.cumprod(np.full(2500, 129.0 / 128)),
]
size = 60


def inputbounds(n, lower, upper, d0, d1, q0, q1, z0, z1):
    """Resistance at column n for each grid point in units of p_n."""
    a = np.cumprod(q0[:n][::-1])[::-1]
    b = np.cumprod(q1[:n][::-1])[::-1]
    x = grid
    for i in range(n):
        lower = q0[i] / d1[i] + q0[i] * lower / (1 + (x * b[i] ** 2 + z1[i]) * lower)
        upper = q1[i] / d0[i] + q1[i] * upper / (1 + (x * a[i] ** 2 + z0[i]) * upper)
    return lower, upper


def reference():
    r = 130
    l = np.ones(r)
    q0 = 0.76806236 * l
    q1 = 0.76806245 * l
    d0 = 2 * q0 / (1 + q0)
    d1 = 2 * q1 / (1 + q1)
    # Bounds on the bare input before r steps and at infinite frequency.
    a, b = inputbounds(r, 0.8, 4.2, d0, d1, q0, q1, 0 * l, 0 * l)
    return a, b, (1 + q0[0]) / 2


def test(p, R, B):
    _, v, initial = p.case.center
    h, m = p.h, p.M
    r = p.rawrad + 1.0e-12
    V = np.r_[r[3 : 2 * m + 3 : 2], r[h::3]]
    U = np.r_[r[4 : 2 * m + 3 : 2], r[h + 1 :: 3]]
    ix = np.minimum(np.arange(len(U)), m + p.K - 1)
    q = v[3::2][ix]
    d = v[2::2][ix]
    z0 = np.zeros(len(U))
    z1 = z0.copy()
    z0[p.case.A] = initial[np.array(p.case.A) + 1] - r[3 + 2 * m : h] - 1.0e-12
    z1[p.case.A] = initial[np.array(p.case.A) + 1] + r[3 + 2 * m : h] + 1.0e-12
    z1[m + 1 :] = R[p.E1[: len(z1) - m - 1]] + 1.0e-12
    check(min(z0) >= 0 and max(z1) < 1)
    q0 = q * (1 - U) - 1.0e-11
    q1 = q / (1 - U) + 1.0e-11
    d0 = d * (1 - V - U * 0.5) - 1.0e-11
    d1 = d / (1 - V - U * 0.5) + 1.0e-11
    check((q0 > 0.5) & (q1 < 1.5) & (d0 > 0.5) & (d1 < 1.5))
    f = p.case.A[0]
    check(f < size - 1 and z0[f] > 1.0e-7 and size < len(U))
    i = f + 1
    s = slice(i, size)
    a, b = inputbounds(
        size - i,
        q0[f] / d1[f],
        q1[f] * (1 / d0[f] + 1 / z0[f]),
        d0[s],
        d1[s],
        q0[s],
        q1[s],
        z0[s],
        z1[s],
    )
    c, d, tail = B
    check(b[0] < 4.3)
    err = max(np.max(d - a), np.max(b - c))
    # Include both gaps between the finite grid and the ends 0 and infinity.
    err = max(
        err, d[0] - a[1], b[0] - c[1], d[-1] - q0[size - 1] / d1[size - 1], b[-1] - tail
    )
    return err + 7.0e-5


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", type=int, default=80)
    parser.add_argument("--stop", type=int, default=350)
    parser.add_argument("--manifest", type=Path, default=here / "fork-cover.txt.xz")
    opt = parser.parse_args()
    check(80 <= opt.start < opt.stop <= 350)
    check(np.finfo(float).eps == 2**-52 and np.finfo(np.longdouble).eps <= 2**-63)
    np.seterr(over="raise", invalid="raise", divide="raise", under="ignore")
    groups = cover["read_manifest"](opt.manifest)
    low = cover["low"]
    st = time.perf_counter()
    B = reference()
    with tempfile.TemporaryDirectory() as root:
        cover["build"](root)
        for l, u in [(80, 220), (220, 305), (305, 343), (343, 350)]:
            a, b = max(l, opt.start), min(u, opt.stop)
            if a >= b:
                continue
            e = 0.0
            bounds = 0.0
            total = 0
            for i in range(a, b):
                cover["tree"](i, groups[i])
                for w, L in groups[i]:
                    tr = cover["Prefix"](w).start(low[i]).nominal()
                    p = cover["Proof"](tr, L=L).prep()
                    R = p.go()
                    data = entry(p, R)
                    if data[0, 0, 0] > 0.0:
                        e = max(e, test(p, R, B))
                    bounds = np.maximum(bounds, data[0])
                    check(np.isfinite(bounds))
                    total += 1
                if i % 10 == 9:
                    print(
                        "tree", i, total, e, round(time.perf_counter() - st), flush=True
                    )
            for site, row in zip(sites, bounds):
                print("bound", site, *row[:3])
            print("PASS", a, b, total, "input", e, flush=True)


if __name__ == "__main__":
    main()
