"""Certify strict slack at a moving target using a block of physical prices.

See fork-horizon.tex. Run with python-flint and NumPy. Integer indexing starts
at the cut. The target is 95 columns after the cut.
"""

from pathlib import Path
from runpy import run_path

from flint import arb
import numpy as np


here = Path(__file__).resolve().parent
linear = run_path(str(here / "ray-linear.py"))
check = linear["check"]
N, M = 220, 256
at = np.arange
rows = at(3 * N)
spine = rows % 3 != 2
single = ~spine


def kernel():
    """Critical translation derivative and the three local energy weights."""
    jac = linear["jacobian"]
    jac.__globals__["N"] = M
    check(jac.__globals__["M"] == 420)
    A = jac()
    q = linear["critical"]()
    d = 2 * q / (1 + q)
    for row in A:
        row[1] *= d
        row[0] += row[1] * arb(".5")
    J = np.empty((2 * M + 1, 3, 3))
    for i in range(3):
        for j in range(3):
            for k in range(2 * M + 1):
                a = A[i][j][k]
                v = float(a.mid())
                check(abs(a - arb(v)) < arb("1e-14") * abs(v) + arb("5e-23"))
                J[k, i, j] = v
    w, z = J[:, :, 1], J[:, :, 2]
    g = J[:, :, 0] - 0.5 * w
    p = w + g - np.vstack([g[:1] * 0, g[:-1]])
    p[M] = 0.0

    def energy(x):
        return (
            abs(x)
            + 1.0e-20
            + 1.0e-12
            * (
                abs(x)
                + abs(w)
                + abs(g)
                + np.vstack([abs(g[:1]) * 0, abs(g[:-1]) + abs(w[:-1])])
            )
        )

    return J, (energy(p), energy(w), energy(z))


def matrices(J):
    # Order the price outputs as (c_{j+1}, -a_j, -b_j).
    loc = at(N + M + 1)[None, :] - at(N)[:, None]
    A = np.zeros((3 * N, 3 * (N + M + 1)))
    for r, shift in enumerate((1, 0, 0)):
        l = loc - shift
        B = J[np.clip(M + l, 0, 2 * M), r]
        A[r::3] = (B * (abs(l) <= M)[:, :, None]).reshape(N, -1)
    # Trial inverse on the ordinary prices.
    H = A[:, : 3 * N]
    C = np.linalg.inv(H[spine][:, spine])
    W = np.eye(3 * N)
    W[np.ix_(spine, spine)] = C
    W[np.ix_(single, spine)] = -H[single][:, spine] @ C
    check(np.array_equal(W[:, single], np.eye(3 * N)[:, single]))
    check(np.max(abs(W).sum(1)) < 4900)
    # Signed singleton diagonal and propagation bounds.
    P = W @ A
    err = (abs(W) @ abs(A)) * 1.0e-10 + 5.0e-19
    diag = (np.diag(P)[single] - np.diag(err)[single]) * 0.999999999
    check(min(diag) > 0.1)
    P[rows, rows] -= 1
    fee = abs(P) + err
    fee[2::3, 2::3] = np.maximum(0, err[2::3, 2::3] - P[2::3, 2::3])
    fee[rows[single], rows[single]] = 0.0
    # Move the remaining e terms of spine rows into a final update.
    pay = fee[spine, : 3 * N][:, single]
    fee[np.ix_(rows[spine], rows[single])] = 0.0
    return W, diag, fee, pay


def response(bounds, eta):
    """Lower and upper coefficient arrays for the rank-one source."""
    s = np.r_[
        np.cumprod(np.full(1400, 8.0 / 9))[::-1], 1.0, np.cumprod(np.full(720, 9.0 / 8))
    ]
    y = s * s
    scale = 2 * (arb(9) / 8).log() / arb.pi()
    mu = s * float(scale.mid())
    check(abs(scale - arb(float(scale.mid()))) < arb("1e-16"))
    # Normalized bare resistance entering the cut, for sigma<=1e-7.
    ql, qu = 0.76806236, 0.76806245
    dl, du = 2 * ql / (1 + ql), 2 * qu / (1 + qu)
    a, b = 0.8, 4.2
    low = np.cumprod(np.full(150, ql * ql))
    high = np.cumprod(np.full(150, qu * qu))
    for j in range(149, -1, -1):
        a = ql / dl + ql * a / (1 + y * high[j] * a)
        b = qu / du + qu * b / (1 + y * low[j] * b)
    # Each q/d for this bare part is (1+q)/2.
    m = N + 70
    x, v, e = bounds[: m + 1].T
    lowq, upq = ql * (1 - x), qu / (1 - x)
    lowd, upd = dl * (1 - 0.5 * x - v), du / (1 - 0.5 * x - v)
    lowp = np.r_[1.0, np.cumprod(lowq)]
    upp = np.r_[1.0, np.cumprod(upq)]
    rl, ru = 0.0, 0.9
    al, au, cl, cu = np.empty((4, N, len(s)))
    for j in range(m - 1, -1, -1):
        yl = lowq[j] * rl + y / (upp[j] ** 2 * upq[j])
        yu = upq[j] * (ru + e[j + 1]) + y / (lowp[j] ** 2 * lowq[j])
        if j < N:
            al[j] = lowd[j] / (lowd[j] + yu)
            au[j] = upd[j] / (upd[j] + yl)
            cl[j] = yl / (upd[j] + yl)
            cu[j] = yu / (lowd[j] + yu)
        rl = lowd[j] * yl / (lowd[j] + yl)
        ru = upd[j] * yu / (upd[j] + yu)

    def costs(k, rho, drop, p):
        t = np.empty((N + 1, len(s)))
        t[0] = k
        for i in range(N):
            t[i + 1] = rho[i] * t[i]
        H = np.stack([t[1:] * (s / p[1 : N + 1, None]), drop * t[:-1], t[:-1]], axis=1)
        return H.reshape(3 * N, -1) ** 2 * mu

    lo = costs(1 / (1 + b * (ru + e[0] + y)), al, cl, upp)
    hi = costs(1 / (1 + a * (rl + y)), au, cu, lowp)
    return lo * (1 - 1.0e-7) / (1 + eta / 0.85), hi * (1 + 1.0e-7) / (1 - eta / 0.85)


def source(W, bounds, eta):
    lo, hi = response(bounds, eta)
    mid = 0.5 * (hi + lo)
    rad = 0.5 * (hi - lo) + 1.0e-9 * mid + 1.0e-45
    check(np.min(rad) >= 0.0)
    return (abs(W @ mid).sum(1) + abs(W) @ rad.sum(1)) * eta * (1 + 1.0e-7) + 1.0e-25


def local(energy, X, h):
    """Enclose all three local remainders, relative to the critical line."""
    p, w, z = energy
    D, V, Z = X.T
    l = at(N + 1)[:, None] + at(2 * M + 1)[None, :]
    y = np.r_[0.0, np.cumsum(D)]
    P = abs(y[l] - y[M + at(N + 1), None]) + abs(at(-M, M + 1)) * h + 5.0e-13
    W = P + 0.5 * (D[l] + h) + V[l] + 0.068 * h
    check(np.max(W) < 0.0119)
    a = (P * P) @ p + (W * W) @ w + 1.0e-24
    c = 60 * (Z[l] ** 2) @ z
    b = (P * Z[l]) @ z
    big = 0.55 * a + 1.04 * c + 2.08 * np.sqrt(a * c) + 1.015 * b
    small = 0.51 * a + 1.015 * b

    def order(r):
        return np.column_stack([r[1:, 0], r[:N, 1:]]).ravel()

    return order(big), order(small)


def certify(operators, energy, eta, tiers, goal):
    W, diag, fee, pay = operators
    R = np.zeros((N + 2 * M + 1, 3))
    for j, cap in tiers:
        R[M + j :] = np.array(cap) * 1.000000001e-6
    load = source(W, R[M:], eta * 1.000000001)
    plus = np.maximum(W, 0.0)
    minus = np.maximum(-W, 0.0)
    print("input", eta, "load", load[3 * 95 : 3 * 95 + 3], flush=True)
    for h, cut in (
        (1.0e-7, 1.0e-9),
        (1.0e-9, goal),
    ):
        h = h * 1.000000001
        X = R.copy()
        big, small = local(energy, X * 0.0, h)
        for _ in range(18):
            hi, lo = local(energy, X, h)
            # Lower bound the last price combination. Use both sides on the spine.
            L = hi + small + 1.0e-21
            U = lo + big + 1.0e-21
            both = np.maximum(L, U)
            cost = abs(W) @ both
            cost[single] = plus[single] @ L + minus[single] @ U
            lin = fee @ X[M:].ravel()
            rhs = (lin + cost + load) * (1 + 1.0e-7)
            active = np.minimum(X[M : M + N, 2], rhs[single] / diag * (1 + 1.0e-7))
            update = (rhs[spine] + pay @ active) * (1 + 1.0e-7)
            X[M : M + N] = np.minimum(
                X[M : M + N], np.column_stack([update.reshape(N, 2), active])
            )
        print(
            "shift",
            h,
            "cut",
            cut,
            "target",
            rhs[3 * 95 + 2],
            "earlier",
            rhs[3 * 92 + 2 : 3 * 95 : 3],
            "nonlinear",
            cost[3 * 95 + 2],
            "linear",
            lin[3 * 95 + 2],
            flush=True,
        )
        check(np.max(rhs[3 * 92 + 2 : 3 * 96 : 3]) < cut * 0.999)


def main():
    np.seterr(over="raise", divide="raise", invalid="raise", under="ignore")
    check(np.finfo(float).eps == 2**-52)
    J, en = kernel()
    ops = matrices(J)
    near = [
        (0, [31, 4, 8]),
        (2, [28, 3.2, 5.9]),
        (4, [28, 3.1, 4.55]),
        (6, [28, 3.1, 4.1]),
    ]
    certify(ops, en, 0.0012, near, 1.55e-14)
    certify(ops, en, 0.00165, near, 7.0e-14)
    certify(ops, en, 0.005, [(0, [42, 6, 15]), (6, [34, 4.3, 6])], 8.5e-13)
    print("PASS")


if __name__ == "__main__":
    main()
