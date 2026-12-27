"""A finite input whose optimized tail can gain pressure over 1, 2 or 3 steps.
See ray-growth.tex. Run with python-flint and numpy.
"""

from pathlib import Path
from runpy import run_path
from flint import arb, arb_mat, ctx
import numpy as np

critical = run_path(str(Path(__file__).with_name("ray-linear.py")))["critical"]
ctx.prec = 224
K = 16
n = 3792
N = 24
q = critical()
d = 2 * q / (1 + q)
Delta = -q.log() / K
err = arb(0, arb("1e-16"))


def check(test):
    if not test:
        raise ArithmeticError("growth test failed")


def green():
    I = range(-n - 2 * K, n + K * (N + 1) + 1)
    s = {j: (j * Delta).exp() for j in I}
    p, r, u, v = {}, {}, {}, {}
    seed = arb(0, arb("1e-42"))
    f = d / q
    for j in I:
        b = q * s[j] ** 2
        z = b + p.get(j - K, f * (1 - q) + seed) / q
        p[j] = 1 / (1 / f + 1 / z)
        u[j] = (f / (f + z)) ** 2 * (2 * b + u.get(j - K, seed) / q)
    for j in reversed(I):
        b = (s[j] / q) ** 2
        z = b + r.get(j + K, d + seed)
        r[j] = q / (1 / f + 1 / z)
        v[j] = q * (f / (f + z)) ** 2 * (2 * b + v.get(j + K, seed))
    h = {j: 1 / (s[j] ** 2 + p[j] + r[j]) for j in I}
    D = {j: h[j] * (p[j] - u[j]) for j in I}
    V = {j: h[j] * (2 * s[j] ** 2 + u[j] + v[j]) - 1 for j in I}
    return s, p, h, D, V


def data():
    s, p, h, D, v = green()
    R, A, B, H = {}, {}, {}, {}
    for j in range(-n, n + K * (N - 1) + 1):
        k = h[j + K] / q
        w = d * d * h[j] * k
        l = (1 + 4 * w).sqrt()
        c = 2 / (1 + l)
        b = d * h[j] * c
        a = w / l
        t = a * c
        R[j] = w * c * c
        A[j] = [-D[j + K], k * d * (1 - b) ** 2, h[j + K]]
        E = [-t * v[j + K], b - 2 * t, arb(0)]
        B[j] = [l * c * x + R[j] * y for x, y in zip(E, A[j])]
        if j <= n:
            F = [
                [-a * (v[j] + 2) * v[j + K], 2 * a * v[j + K], 0],
                [2 * a * v[j + K], 2 * t, 0],
                [0, 0, 0],
            ]
            H[j] = [
                [l * E[i] * E[m] + F[i][m] + A[j][i] * A[j][m] for m in range(3)]
                for i in range(3)
            ]
    I = range(-n, n + 1)
    X = {
        j: [
            h[j]
            * (-2 - 3 * p[j] / 2 + 5 * s[j] ** 2 / (2 * (s[j] ** 2 + arb(9) / 2500))),
            -D[j],
        ]
        for j in I
    }
    W = {j: 2 / arb.pi() * Delta * s[j] for j in I}
    return I, X, W, R, A, B, H, v


def indices(i):
    t = 2 + 2 * i + min(3, i)
    return list(range(t, t + 2 + (i < 3)))


dim = indices(N)[0]


def padded(A):
    for j in range(A.nrows()):
        for i in range(A.ncols()):
            A[j, i] += err
    return A


def table():
    I, X, W, R, A, B, H, v = data()
    # U maps to total L-stage loss with the squared terminal norm added.
    U = arb_mat(dim, dim)
    init = arb_mat(dim, dim)
    for i in range(2):
        for k in range(2):
            U[i, k] = sum(W[j] * X[j][i] * X[j][k] for j in I)
        init[i, 1] = init[1, i] = -sum(W[j] * v[j] * X[j][i] for j in I)
    J = [[sum(W[j] * H[j][i][k] for j in I) for k in range(3)] for i in range(3)]
    for i in range(N):
        for l, p in enumerate(indices(i)):
            for r, k in enumerate(indices(i)):
                U[p, k] = q**i * J[l][r]
    # Cross blocks. After a frequency change each strictly upper block
    # is the lag block starting at zero times q^i for its first index i.
    Z = {j: arb(1) for j in I}
    first = {j: arb(1) for j in I}
    for l in range(N):
        part = arb_mat(
            [[W[j] * B[j + l * K][r] for j in I] for r in range(len(indices(l)))]
        )
        rows = [[Z[j] * X[j][i] for j in I] for i in range(2)]
        if l > 0:
            rows.extend([[first[j] * A[j][i] for j in I] for i in range(3)])
        blocks = part * arb_mat(rows).transpose()
        for u, k in enumerate(indices(l)):
            for m in range(2):
                U[m, k] = U[k, m] = blocks[u, m]
        if l > 0:
            for i in range(N - l):
                for u, k in enumerate(indices(i + l)):
                    for a, p in enumerate(indices(i)):
                        U[p, k] = U[k, p] = q**i * blocks[u, 2 + a]
        for j in I:
            Z[j] *= R[j + l * K]
            if l > 0:
                first[j] *= R[j + l * K]
    padded(U)
    padded(init)

    def stage(t):
        T = indices(t)[0]
        left = arb_mat(T, len(I))
        right = arb_mat(len(I), T)
        for m, j in enumerate(I):
            x = [arb(0)] * T
            f = arb(1)
            for i in reversed(range(t)):
                b = j + i * K
                for r, k in enumerate(indices(i)):
                    x[k] = f * A[b][r]
                f *= R[b]
            x[0] = X[j][0] * f
            x[1] = X[j][1] * f
            for k, y in enumerate(x):
                left[k, m] = W[j] * y
                right[m, k] = y
        tail = padded(left * right)
        M = arb_mat(dim, dim)
        for j in range(T):
            for k in range(T):
                M[j, k] = U[j, k] - tail[j, k]
        return M

    return U, init, stage


def minor(A, lst):
    return arb_mat([[A[i, j] for j in lst] for i in lst])


def positive(A):
    # The numerical change of basis is only a trial. Verify strict
    # diagonal dominance with positive diagonal after congruence.
    L = np.linalg.cholesky(np.array(A.mid().tolist(), dtype=float))
    B = arb_mat(np.linalg.inv(L).tolist())
    G = B * A * B.transpose()
    for i in range(G.nrows()):
        check(G[i, i] > sum(abs(G[i, j]) for j in range(G.ncols()) if j != i))


def verify():
    U, P, stage = table()
    Q = stage(N)
    for j, a in enumerate([".7981725", ".7985469", ".9359284"], 1):
        inds = [0, 1] + [r for i in range(N) for r in indices(i)[:2]]
        z = indices(j - 1)[2]
        kept = inds + [z]
        T = arb_mat(dim, dim)
        T[0, 0] = arb(a)
        top = minor(P + U, kept)
        x = np.array(top.mid().tolist(), dtype=float)
        trial = arb_mat([[1.0, *np.linalg.solve(x[1:, 1:], -x[1:, 0])]])
        value = (trial * top * trial.transpose())[0, 0]
        check(trial[0, len(inds)] > 1 and value < T[0, 0])
        positive(minor(P + Q - T, inds))
        positive(
            minor((1 - arb(101) / 100 * q**j) * Q - stage(j) + 300 * (P + Q - T), kept)
        )
        print(j, "trial", value, "cap", a, flush=True)
    print("PASS")


if __name__ == "__main__":
    verify()
