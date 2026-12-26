"""Extra whole-line bounds for the quantitative cutoff in ray-depth.md."""

from decimal import Decimal as Dec
from pathlib import Path
from runpy import run_path
import numpy as np

tube = run_path(str(Path(__file__).with_name("ray-tube.py")))
check = tube["check"]


def ratios():
    # Sum sigma_1(2j+1) x^j and its log derivative on [.763,.769].
    sigma = [
        sum(k for k in range(1, n + 1, 2) if n % k == 0)
        for n in range(1, 882, 2)
    ]
    vals = []
    for x in range(7630, 7691):
        w = [s * x**j * 10000 ** (440 - j) for j, s in enumerate(sigma)]
        vals.append((sum(w), sum(j * v for j, v in enumerate(w))))
    # j>=441 contributes <1e-35 after rescaling, even with the j factor.
    check(441 * 883**2 * 769**441 * 10**35 * 5 < 1000**441)
    tail = 10 ** (4 * 440 - 35)
    for l, ((s0, _), (_, j1)) in enumerate(zip(vals, vals[1:]), start=7630):
        # Upper bound on -2*d(log T)/d(log x) < .04.
        m, n = 10000 + l, 10000 - l
        check(25 * (j1 + tail) * m * n < s0 * (m * n + 25 * l * (n + 2 * m)))
    r = Dec(1)
    for _ in range(9):
        r = r * (Dec(".60") * r + Dec(".004")) + Dec("1e-58")
    check(Dec(".0002") * r < Dec("2e-19"))
    print("Lambert slope and stopping index passed", flush=True)


def bounds():
    A = tube["Hessian"]().run()
    W, T = tube["precondition"](A.J)
    lin, diag = tube["linear"](W, T, A.J)
    check(abs(W).sum((0, 2)) < 86)
    check(abs(T).sum((0, 2)) < 7)
    check(abs(T).sum(0)[:2, 2] < np.array([5.84, 0.69]))
    check(abs(A.J).sum((0, 2)) < 11)
    check(abs(A.H).sum((0, 1, 3, 4)) < 300)
    check(diag > 0.2280001)
    U = np.eye(3)[None, :, :]
    Z, err = tube["hquadratic"](A, W)
    Q0 = tube["qbound"](Z, U)
    Q1 = tube["qbound"](Z, T)
    a = np.array([0.005, 0.001, 0.0008])
    v = a + np.array([5.84, 0.69, 0.0]) * a[2]
    h = 0.0002
    zero = tube["Line"](U, np.zeros(3), h).cubic()
    initial, _ = tube["evaluate"](A, W, U, lin, Q0, err, a, h, v, zero)
    p = np.array([0.00055, 0.000065, 0.0008])
    check(initial[:2] < p[:2] - 1e-7)
    f, d = tube["evaluate"](A, W, T, lin, Q1, err, p, h, p, zero)
    check(d < 0.0054)
    check(f < np.array([0.00013, 0.000011, 0.000105]))
    c = lin @ p + 1e-6 * p.max()
    c += abs(W).sum(0) @ ((0.0054 + h) * (1e-6 + 5e-8 * A.Jabs))
    check(c < np.array([5e-7, 4e-8, 6e-7]))
    k = np.arange(-60, 61)
    wt = (0.778 ** np.minimum(k, 0))[:, None, None]
    g = (abs(W) * wt).sum((0, 2))
    check(g < 600)
    # Componentwise constants for the moving cuts in ray-envelope.md.
    den = np.array([0.00055, 0.000065, 0.0001824])
    check(initial[:2] < np.array([0.000491, 0.000056]) - 1e-11)
    check(f < 0.5563 * den - 1e-11)
    check(c < 0.00291 * den - 1e-11)
    check(g < np.array([80., 28., 542.5]) - 1e-6)
    print("full transformed bounds", f)
    print("linear allowances", c)
    print("weights", g)
    return W, T


if __name__ == "__main__":
    np.seterr(over="raise", invalid="raise", divide="raise", under="ignore")
    check(np.finfo(float).eps == 2**-52)
    ratios()
    bounds()
    print("PASS")
