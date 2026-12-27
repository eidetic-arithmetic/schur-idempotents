"""Classify the first 6144 accumulation prices above t_*.

See fork-catalogue.tex. Add --list to print the actual order and enclosures.
"""

from fractions import Fraction
import argparse
from pathlib import Path
from runpy import run_path
import tempfile

import numpy as np

here = Path(__file__).resolve().parent
pack = run_path(str(here / "fork-packing.py"))
cert = pack["cert"]
check = cert["check"]
start = 142
width = 155 - start
S = 1 << 160
delta = Fraction(1, 10**10)
unit = 10**64
cut = 2 * 10**18  # 2e-46 in these units
mass_lo = Fraction("106.30676")
mass_hi = Fraction("106.306761")


def grid(x):
    def down(y):
        u, v = float(y).as_integer_ratio()
        return u * S // v

    return np.array([down(y) for y in x.flat], dtype=object).reshape(x.shape)


def initial_segments(lib, A, trials):
    # The other eight possible first additions in [62,69] are already
    # separated by the comparisons in pack['trials'].
    box = cert["Box"](A, 8, *cert["initial"](lib, A, trials[0]))
    K, E, a, b, p = pack["enclose"](box)
    for j in range(start - 70):
        check(a[j] > 0 and K[j, j] > 0)
        # A single available optional coordinate, no preceding choices.
        gap = Fraction(float(p[j])) * Fraction(float(a[j])) ** 2
        gap /= 2 * Fraction(float(K[j, j])) * Fraction("106.4")
        check(gap > Fraction(cut, unit))
    print("earlier additions through", start - 1, "pass", flush=True)


def final_segment(lib, A):
    trial = (here / "fork-contact.txt").read_text().splitlines()
    check(list(map(int, trial[0].split())) == A)
    cert["contact_grid"]()
    box = cert["Box"](A, start - 62, *cert["initial"](lib, A, trial[1:]))
    K, E, a, b, R = box.run()
    p = box.p
    check(R[0] + R[box.h + 1 :: 2].sum() + max(R) < 1.0e-13)
    check(max(E) < 3.0e-15 and max(R[2 : box.h]) < 3.0e-15)
    check(p[-1] < 1.0e-100)
    check(106.30676019 < 2 * (4 * p[0] + sum(p[1:])) < 106.30676023)
    j = start - 62
    return K[j:, j:], E[j:], a[j:], b[j:], p[start + 1 : 156]


def masses(K, E, a, b, p):
    """Enclose the masses and unused prices for each support."""
    k, cap, l, u, pc = grid(K), grid(E) + 1, grid(a), grid(b) + 1, grid(p)
    check(np.min(k) > 0 and np.min(l) > 0 and np.min(pc) > 0)
    n = len(l)
    check(n == width)
    for first in range(0, 1 << n, 256):
        code = np.arange(first, first + 256)
        mask = ((code[:, None] >> np.arange(n - 1, -1, -1)) & 1).astype(bool)
        square = K[None, :, :] * mask[:, None, :] * mask[:, :, None]
        square += np.eye(n)[None, :, :] * (~mask[:, None, :])
        # W is an arbitrary proposal on the support block.
        W = grid(np.linalg.inv(square) * mask[:, :, None] * mask[:, None, :])
        wp = np.maximum(W, 0)
        wm = np.maximum(-W, 0)
        # e = W r + (I-WK)e. Include the full caps for the defect.
        D = mask[:, :, None] * np.eye(n, dtype=object)[None, :, :] * S**2 - W @ k
        dm = D - wp.sum(2)[:, :, None]
        dp = D + wm.sum(2)[:, :, None]
        el = (wp @ l - wm @ u) * S + (np.minimum(dm, 0) * mask[:, None, :]) @ cap
        eh = (wp @ u - wm @ l) * S + (np.maximum(dp, 0) * mask[:, None, :]) @ cap
        el = el // S**2
        eh = -((-eh) // S**2)
        both = code % 4 == 3
        check(eh[both, -1] < 0)
        good = ~both
        el, eh, mask, code = [z[good] for z in (el, eh, mask, code)]
        check((el > 0) == mask)
        check((el <= eh) & (eh <= cap))
        check(eh[~mask] == 0)

        # Outside the support the excess is r-Ke.
        bl = (l * S - eh @ (k + 1).T) // S
        bh = -((el @ k.T - u * S) // S)
        bl *= ~mask
        bh *= ~mask
        negative = np.zeros_like(mask)
        negative[:, -1] = mask[:, -2]
        check(bh[negative] < 0)
        check(bl[~(negative | mask)] > 0)
        check(bl <= bh)
        # Use relative allowance delta for all p, then z at scale
        # S^2 times the denominator of delta.
        v = delta.denominator
        zl = el * pc * (v - 1)
        zh = eh * (pc + 1) * (v + 1)
        score = (el + eh) @ (pc * (l + u))
        for i in range(len(code)):
            yield int(score[i]), int(code[i]), zl[i], zh[i], bl[i], bh[i]


def excess(x, y, upper):
    _, _, zl, zh, _, _ = x
    b = y[5 if upper else 4]
    z = np.where(b >= 0, zh, zl) if upper else np.where(b >= 0, zl, zh)
    return Fraction(int(z @ b), S**3 * delta.denominator)


def compare(x, y):
    """Outward bounds for a positive difference in units of 1e-64."""
    f = 1 + delta
    lo = excess(x, y, False) - f * excess(y, x, True) - Fraction(1, 10**90)
    hi = f * excess(x, y, True) - excess(y, x, False) + Fraction(1, 10**90)
    check(0 < lo <= hi)
    return (lo * unit // ((1 + f) * mass_hi), -(-hi * unit // ((1 + f) * mass_lo)))


def catalogue(box, display):
    solutions = sorted(masses(*box))
    check(len(solutions) == 3 * (1 << (width - 2)))
    check([a[1] for a in solutions[:3]] == [0, 1, 2])
    start_point = solutions[0]
    last = start_point
    gaps = []
    if display:
        print("# bits at columns 142..154, total gain bounds, gap bounds in 1e-64")
        print("0" * width, 0, 0, 0, 0)
    for x in solutions[1:]:
        gap = compare(x, last)
        gains = compare(x, start_point)
        gaps.append((*gap, last[1], x[1]))
        if display:
            print(format(x[1], "013b"), *gains, *gap)
        last = x
    print("first gap", *gaps[0][:2])
    print("minimum gap", *min(gaps))
    print("last gain", *gains)
    check(gains[1] < cut)
    g, h = sorted(gaps)[:2]
    check(g[2:] == (8188, 8189))
    check(15125700000 < g[0] <= g[1] < 15126200000 < 15130000000 < h[0])
    check(any(x[2] == 3080 and x[3] == 2858 for x in gaps))
    check(2467341000000 < gaps[0][0] <= gaps[0][1] < 2467345000000)
    print("PASS", len(solutions), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--list", action="store_true")
    args = parser.parse_args()
    check(np.finfo(np.longdouble).eps <= 2**-63)
    check(np.finfo(float).eps == 2**-52)
    np.seterr(over="raise", invalid="raise", divide="raise", under="ignore")
    A, trials = pack["trials"]()
    with tempfile.TemporaryDirectory() as root:
        lib = cert["build"](root)
        initial_segments(lib, A, trials)
        box = final_segment(lib, A)
    catalogue(box, args.list)


if __name__ == "__main__":
    main()
