"""Verify the small-input version of the admission test in ray-small.md."""

import importlib.util
import sys
from pathlib import Path

import numpy as np

spec = importlib.util.spec_from_file_location(
    "admit", Path(__file__).with_name("ray-admit.py")
)
admit = importlib.util.module_from_spec(spec)
was_disabled = sys.dont_write_bytecode
sys.dont_write_bytecode = True
try:
    spec.loader.exec_module(admit)
finally:
    sys.dont_write_bytecode = was_disabled
tube = admit.tube
check = tube.check
up = tube.up
Dec = tube.Dec
ETA = 1e-5


def near():
    z = np.tile([0.3, 0.16, 1.23], (29, 1))
    z[0] = [1.35, 0.16, 0.855]
    z[1, 2] = 1.08
    z[4:, 2] = [
        1.13,
        0.97,
        0.81,
        0.67,
        0.55,
        0.45,
        0.39,
        0.33,
        0.28,
        0.24,
        0.21,
    ] + [0.18] * 14
    return z * ETA


def far():
    return np.tile([1.8, 0.2, 0], (29, 1)) * ETA


def check_raw(B, z):
    cap = z[np.minimum(np.arange(len(B.T)), 28)]
    raw = np.einsum("iajb,jb->ia", abs(B.T[: B.size]), cap, optimize=True)
    print("p0", raw[0, 0], "raw radii", raw.max(0))
    check(raw[0, 0] < 4.629 * ETA)
    check(raw.max(0) < np.array([6.839, 0.929, 1.231]) * ETA)


def gradient(N=118):
    """Linear kernel only, by reverse sensitivities, at the current tube.q."""
    s, k = tube.fq()
    x = s * s
    L, R, l, r = tube.trace(N, s)
    d = tube.d
    g = 1 / (l + d * r / (d + r))
    a = 1 / (d + l * r / (l + r))
    P = np.stack([x * g * g * k, x * 0, g * g * k])
    Q = np.stack([x * 0, a * a * k, x * 0])
    ug = d / (d + r)
    vg = r / (d + r)
    va = r / (l + r)
    ua = l / (l + r)
    width = 3 * (2 * N + 1)
    J = np.zeros((3, width))
    cost = np.zeros(3)

    def term(weight, form):
        J[:] += np.outer(weight, form)
        cost[:] += weight * np.abs(form).sum()

    e = np.zeros(width)
    e[3 * N + 2] = 1
    term(P.sum(1) + Q @ (va**2), e)
    term(d * (Q.sum(1) + P @ (vg**2)), tube.stepforms(N, 1)[0])
    for sign, bases in [(-1, L), (1, R)]:
        adj = P + Q * va**2 if sign < 0 else P * ug**2 + Q * ua**2
        for j, base in enumerate(bases):
            i = (j + 1) * sign
            a, c, r, _b, u, v, _h = tube.parent(i, base, x)
            A, B, C, E = tube.stepforms(N, i)
            if i != 1:
                term((adj * a) @ (v * v), A)
                adj = adj * u * u
            term(adj @ r, C)
            adj = adj * c
            term(adj @ base, B)
            term(adj.sum(1), E)
    check(cost < 11)
    return J.reshape(3, -1, 3).transpose(1, 0, 2)


def inv2(H):
    a, _x, _e, al, _ah, at, ac, _ar = H
    return up * (ac + at * at / al) / (a * a)


def nonlinear(cap):
    """Envelope for the terms of order two or higher. Linear forms are discarded."""
    env = tube.Cubic()
    env.N = 118
    env.tail = np.tile(cap * up, (300, 1))
    env.s, env.m = tube.fq()
    env.x = env.s**2
    env.r = tube.bare(1, env.N, env.s)
    env.l = tube.bare(-1, env.N, env.s)
    left, _, _ = env.branch(120, -1, -1)
    right, w, r = env.branch(120, 1, -1)
    check(cap[2] == 0)
    l = tube.add(left, tube.constant(env.x))
    g = inv2(tube.add(l, right))
    a = inv2(tube.add(w, tube.series(l, r)))
    return up * np.array([g @ (env.m * env.x), a @ env.m, g @ env.m])


def verify_far(A, B, z):
    W = B.W[: B.size]
    src = admit.incoming(W, B.T, z, ETA, 0.0001, 0.0065)
    scale = abs(W).sum(2)
    lin = abs(B.R).sum(2) @ z[0] + 1e-6 * z.max()
    raw = np.array([1.8, 0.9, 0]) * ETA
    h0 = np.array([1, 0.068, 0]) * 0.0000501
    h1 = h0 + raw
    check(h1.max() < 0.001)
    lim = np.array([1.8 * ETA, 0.2 * ETA, 1.135 * 0.0001])
    critical = tube.critical
    peak = np.zeros(3)
    for i in range(1, 65):
        mid = Dec(2 * i + 1) / 20000
        tube.critical = critical * (-mid).exp()
        tube.q = float(tube.critical)
        tube.d = float(2 * tube.critical / (1 + tube.critical))
        J = gradient()
        drift = abs(J - A.J).sum(0) @ raw
        quad = nonlinear(h0) + nonlinear(h1)
        # Includes relative window and quadrature errors, plus coefficient errors.
        cost = drift + quad + 3e-6 * (h0.max() + h1.max())
        rows = (lin + src + scale @ cost) * up
        peak = np.maximum(peak, rows.max(0))
    print("far peaks", peak, "minimum margins", lim - peak)
    check(lim - peak > 1e-7)


def main():
    np.seterr(over="raise", invalid="raise", divide="raise", under="ignore")
    check(np.finfo(float).eps == 2.0 ** (-52))
    tube.transition()
    A = tube.Hessian().run()
    check(A.Jabs < 11)
    B = admit.Weighted(A)
    B.prepH()
    check_raw(B, near())
    check_raw(B, far())
    admit.verify(A, B, near(), ETA, 0.0, 0.0001, M=0, focus=-1)
    verify_far(A, B, far())
    print("PASS")


if __name__ == "__main__":
    main()
