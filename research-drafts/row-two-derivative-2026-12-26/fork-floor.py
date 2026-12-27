"""Certified bottom prices by prefix group and the larger-shift estimates."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path
import numpy as np

root = Path(__file__).resolve().parent
cover = run_path(str(root / "fork-cover.py"))
prices = run_path(str(root / "fork-prices.py"))
tube = run_path(str(root / "ray-tube.py"))
check = tube["check"]


def floors():
    groups = [
        (0, 28, "4.1e-8"),
        (28, 80, "2e-9"),
        (80, 220, "2e-12"),
        (220, 305, "2e-14"),
        (305, 343, "1.7e-15"),
        (343, 350, "3.6e-16"),
    ]
    low = cover["low"]
    check(len(low) == 366)
    for i, j, floor in groups:

        def gap(w):
            u = cover["data"][w]
            A = prices["mask"](u["radius"], cover["markers"](w))
            return prices["lower_value"](A, u["trial"]) - prices["T_UPPER"]

        val = min(gap(w) for w in low[i:j])
        check(val > Fraction(floor))
        print("price", i, j, float(val), flush=True)


def large():
    A = tube["Hessian"]().run()
    W, T = tube["precondition"](A.J)
    lin, diag = tube["linear"](W, T, A.J)
    check(abs(W).sum((0, 2)) < 86)
    check(abs(T).sum((0, 2)) < 7)
    check(abs(T).sum(0)[:2, 2] < np.array([5.84, 0.69]))
    check(abs(A.J).sum((0, 2)) < 11)
    check(abs(A.H).sum((0, 1, 3, 4)) < 300)
    check(diag > 0.2280001)
    k = np.arange(-60, 61)
    check((abs(W) * (0.778 ** np.minimum(k, 0))[:, None, None]).sum((0, 2)) < 600)
    U = np.eye(3)[None, :, :]
    Z, err = tube["hquadratic"](A, W)
    Q = tube["qbound"](Z, U)

    def sweep(cap, E, goal, shifts):
        x = np.array(cap)
        y = x + np.array([5.84, 0.69, 0.0]) * x[2]
        for h in shifts:
            base = tube["Line"](U, np.zeros(3), h).cubic()
            b, r = tube["evaluate"](A, W, U, lin, Q, err, x, h, y, base)
            check(r < 0.012)
            bound = b[2] + 1.2 * 600 * E * 0.778**78
            print("shift", h, "price error", bound, "budget", goal, flush=True)
            check(bound + 1.0e-10 < goal)
            goal = 1.14 * h

    shifts = [0.0002, 0.001, 0.003, 0.0065]
    sweep([0.0002, 0.00002, 0.000005], 0.02, 1.8e-6, shifts)
    sweep([0.000053, 0.0000045, 0.0000041], 0.006, 8.8e-8, [1.0e-5] + shifts)


if __name__ == "__main__":
    np.seterr(over="raise", divide="raise", invalid="raise", under="ignore")
    check(np.finfo(float).eps == 2**-52)
    floors()
    large()
    print("PASS")
