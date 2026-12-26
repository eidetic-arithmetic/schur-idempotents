"""Certify the inverse after using the static resistance as a coordinate."""

from pathlib import Path
from runpy import run_path
from flint import arb, arb_poly
import numpy as np

rl = run_path(str(Path(__file__).with_name("ray-linear.py")))
check = rl["check"]
q = rl["critical"]()
d = 2 * q / (1 + q)
R = (1 + q) / (2 * (1 - q))
beta = arb(".74")
n, m, b = 236, 94, 104


def kernel():
    jac = rl["jacobian"]
    jac.__globals__["N"] = n
    check(jac.__globals__["M"] == 420)
    J = jac()
    X = [[[] for _ in range(3)] for _ in range(3)]
    dl = arb(13) * q ** (n + 1) / (1 - q)
    dr = arb(10**7) * q ** (2 * n + 2) / (1 - q * q)
    # Errors in the old log-ratio column before multiplication.
    for i, (a, u, e) in enumerate(J):
        for k in range(-m, m + 1):
            X[i][0].append(
                a[k + n] + arb(0, dl if k < 0 else dr) + (R + arb(".5")) * d * u[k + n]
            )
            X[i][1].append(d * d * (u[k + n] - u[k - 1 + n] / q))
            X[i][2].append(e[k + n] - d * d * R**2 * u[k + n])
    # B_1=(X_1-d/q X_2)/(1-q/z).
    for i in range(3):
        w = arb(0, arb("1e-11"))
        for k in range(2 * m, -1, -1):
            w = X[0][i][k] - (d / q) * X[1][i][k] + q * w
            X[0][i][k] = w
    return [[arb_poly(p) for p in row] for row in X]


def inverse_trial(B):
    nfft = 1024
    f = np.zeros((nfft, 3, 3))
    u = np.zeros((2 * b + 1, 3, 3))
    for low, high, x in [(-b, -1, 0.74), (0, b, 1.0)]:
        for i in range(3):
            for j in range(3):
                for k in range(-m, m + 1):
                    f[k, i, j] = float(B[i][j][m + k].mid()) * x**k
        t = np.fft.ifft(np.linalg.inv(np.fft.fft(f, axis=0)), axis=0).real
        for k in range(low, high + 1):
            u[k + b] = t[k] / (x**k)
    return [
        [arb_poly([arb(float(v)) for v in u[:, i, j]]) for j in range(3)]
        for i in range(3)
    ]


def norm(p, k):
    return sum(abs(p[j]) * beta ** min(0, j - k) for j in range(len(p)))


def evalq(p, k):
    return sum(p[j] * q ** (j - k) for j in range(len(p)))


def verify(B):
    U = inverse_trial(B)
    err = arb(0)
    v = arb(0)
    unit = arb_poly([0] * (m + b) + [1])
    for i in range(3):
        v = v.max(sum(norm(row, b) for row in U[i]))
        s = arb(0)
        for j in range(3):
            f = sum(U[i][k] * B[k][j] for k in range(3)) - (unit if i == j else 0)
            s += norm(f, m + b)
        err = err.max(s)
    print("partial norm, residual", v, err, flush=True)
    err += v * arb("1e-10")
    print("residual with tails", err)
    check(err < arb("0.00001"))
    h = U[2][2]
    diag = h[b]
    off = norm(h, b) - abs(diag)
    pos = sum(h[j].max(arb(0)) * beta ** min(0, j - b) for j in range(len(h)) if j != b)
    print("diag, off, positive", diag, off, pos)
    delta = err / (1 - err) * max(norm(row[2], b).upper() for row in U)
    print("last column error", delta)
    check(diag - delta > arb("5.34") and diag + delta < arb("5.35"))
    check(off + delta < arb("3.92"))
    check(pos + delta < arb(".001"))
    amp = -evalq(U[2][0], b)
    delta = err / (1 - err) * max(norm(row[0], b).upper() for row in U)
    print("amplitude and error", amp, delta, flush=True)
    check(amp - delta > arb("10.47") and amp + delta < arb("10.50"))
    # First log-ratio when the tail has no active shunts.
    c = -evalq(U[0][0], b)
    u13 = evalq(U[0][2], b)
    d3 = err / (1 - err) * max(norm(row[2], b).upper() for row in U)
    d1 = arb(0, delta)
    d3 = arb(0, d3)
    f = (c + d1) / (amp + d1) - (u13 + d3) / (evalq(h, b) + d3)
    print("free ratio coefficient", f)
    check(f > arb(".006") and f < arb(".008"))
    print("PASS")


if __name__ == "__main__":
    verify(kernel())
