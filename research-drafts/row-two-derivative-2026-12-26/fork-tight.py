"""Replay fork-cover.py and enclose the log displacements at the last trial cut."""

import argparse
from pathlib import Path
from runpy import run_path
import tempfile
from time import perf_counter
import numpy as np

here = Path(__file__).resolve().parent
cover = run_path(str(here / "fork-cover.py"))
check = cover["check"]
sigma = [sum(k for k in range(1, n + 1, 2) if n % k == 0) for n in range(1, 442, 2)]


def lambert(x):
    s = 0.0
    for coefficient in reversed(sigma):
        s = s * x + coefficient
    return (2 * (1 + x) / ((1 - x) ** 2 * s)) ** 0.5


# Fixed cuts on the ray and upper bounds for log(q_*/q_t).
sites = np.array([74, 78, 82, 86, 90, 94, 98, 102, 110, 118])
bands = np.array([1e-8, 1e-7, 5e-7, 1e-6, 2e-6, 5e-6, 1e-5, 5e-5, 0.0002, 0.0065])


def entry(p, R):
    t, v, initial = p.case.center
    d, q = v[-2:]
    r = p.rawrad + 1.0e-12
    delta = 80 * (abs(lambert(q) - t) + r[0] + 1.0e-10)
    a, b = q - delta, q + delta
    check(0.761 < a < q < b < 0.770)
    check(lambert(a) > t + r[0] + 1.0e-11 and lambert(b) < t - r[0] - 1.0e-11)
    # Tighten the bracket in each band. Skip disjoint cases with margin.
    b = min(b, 0.7680624486261)
    a = np.maximum(a, 0.7680624486259 * (1 - bands))
    use = a < b + 1.0e-12
    check(use[-1])
    a = np.minimum(a, b)[:, None]
    h, m = p.h, p.M
    V = np.r_[r[3 : 2 * m + 3 : 2], r[h::3]]
    U = np.r_[r[4 : 2 * m + 3 : 2], r[h + 1 :: 3]]
    idx = np.minimum(np.arange(len(U)), m + p.K - 1)
    q = v[3::2][idx]
    d = v[2::2][idx]
    c = lambda x: (d * (1 + x)) ** 2 / (4 * x * q)
    Dm = np.maximum(q / a, b / q) - 1 + U + 1.0e-11
    # The stored variation of log d equals V plus half that of log q.
    # The latter cancels in log c, leaving precisely the charge V.
    Vm = 0.5 * (np.maximum(c(a), 1 / c(b)) - 1) + V + 1.0e-11
    e = np.zeros(len(U))
    e[p.case.A] = initial[np.array(p.case.A) + 1] + r[3 + 2 * m : h]
    e[m + 1 :] = R[p.E1[: len(e) - m - 1]]
    e += 1.0e-11
    check(R[p.E1[-1]] <= e[-1])
    # Bound the past at the cut. Start just beyond the first known ground.
    f = p.case.A[0]
    z = initial[f + 1] - r[3 + 2 * m] - 1.0e-12
    check(z > 1.0e-10)
    start = 1.35 * (1.7 + 1 / z) + 5
    W = np.zeros_like(Dm)
    W[:, f + 1] = start
    Q = q / (1 - U) + 1.0e-11
    # First replace the input by the bare input, at cost at most Q times
    # its error. Q can exceed 1 here. On the bare input R <= 4.2 with
    # absolute log slope <= 2. Removing e costs 1.35*4.2**2 < 25 per unit.
    # Varying D,V next costs 1.35*(.5/.62+3*4.2) < 20 and 1.35/.62 < 3.
    cost = 20 * Dm + 3 * Vm + 25 * e
    for i in range(f + 1, sites[-1]):
        W[:, i + 1] = Q[i] * W[:, i] + cost[:, i]
    mx = lambda x: np.maximum.accumulate(x[..., ::-1], axis=-1)[..., ::-1][..., sites]
    bounds = np.stack(
        [
            mx(Dm),
            mx(Vm),
            np.broadcast_to(mx(e), mx(Dm).shape),
            W[:, sites] * (1 + 1.0e-8),
        ],
        axis=-1,
    )
    bounds[~use] = 0
    return bounds


def replay(start, stop, manifest):
    low = cover["low"]
    check(len(low) == 366 and 0 <= start < stop <= 366)
    check([sum(x.index("1") == i for x in low) for i in (11, 12, 13)] == [13, 209, 144])
    check(np.finfo(float).eps == 2**-52 and np.finfo(np.longdouble).eps <= 2**-63)
    np.seterr(over="raise", invalid="raise", divide="raise", under="ignore")
    groups = cover["read_manifest"](manifest)
    st = perf_counter()
    gap = np.inf
    high = -np.inf
    table = 0.0
    total = 0
    for i in range(start, stop):
        cover["tree"](i, groups[i])
        for w, L in groups[i]:
            trial = cover["Prefix"](w).start(low[i]).nominal()
            p = cover["Proof"](trial, L=L).prep()
            R = p.go()
            gap = min(p.gap, gap)
            extra = entry(p, R)
            table = np.maximum(table, extra)
            check(np.isfinite(table))
            stats = np.r_[p.normJA, p.gamma, p.pk, p.steps, table[-1, -1]]
            high = np.maximum(stats, high)
            check(np.isfinite(high))
            total += 1
            if total % 100 == 0:
                print(
                    "tested",
                    total,
                    i,
                    w,
                    int(perf_counter() - st),
                    high[-3:].tolist(),
                    flush=True,
                )
        print(
            "tree",
            i,
            len(groups[i]),
            "total",
            total,
            "gap",
            gap,
            "maxima",
            high.tolist(),
            "seconds",
            int(perf_counter() - st),
            flush=True,
        )
    for u, row in zip(bands, table):
        for i, values in zip(sites, row):
            print("bound", u, i, *values)
    print("PASS", start, stop, total, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--start", type=int, default=0)
    ap.add_argument("--stop", type=int, default=366)
    ap.add_argument("--manifest", type=Path, default=here / "fork-cover.txt.xz")
    args = ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        cover["build"](tmp)
        replay(args.start, args.stop, args.manifest)
