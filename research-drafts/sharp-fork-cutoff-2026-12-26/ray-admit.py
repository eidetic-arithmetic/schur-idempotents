"""One-sided admission proof for arbitrary optional marks. See ray-admit.md.

Run with leancap-run env OPENBLAS_NUM_THREADS=1 python3 ray-admit.py
on ordinary binary64 NumPy. No saved output from ray-tube.py is needed.
"""

import importlib.util
import sys
from functools import lru_cache
from pathlib import Path
import numpy as np

spec = importlib.util.spec_from_file_location(
    "tube", Path(__file__).with_name("ray-tube.py")
)
tube = importlib.util.module_from_spec(spec)
was_disabled = sys.dont_write_bytecode
sys.dont_write_bytecode = True
try:
    spec.loader.exec_module(tube)
finally:
    sys.dont_write_bytecode = was_disabled
q = tube.q
ar = np.arange
Dec = tube.Dec
PI = tube.PI
dn = tube.dn
up = tube.up
eps = tube.eps
col = tube.col
es = tube.es
sp = tube.sp
absv = tube.absv
fq = tube.fq
bare = tube.bare
check = tube.check


def unit(n):
    return np.eye(3 * n).reshape(n, 3, n, 3)


def multiply(U, V):
    n, m = U.shape[0], U.shape[2]
    k = V.shape[2]
    return (U.reshape(3 * n, 3 * m) @ V.reshape(3 * m, 3 * k)).reshape(n, 3, k, 3)


def rows(a):
    return np.abs(a).sum((2, 3))


class Weighted:
    """Finite band calculations on the half-line, with an eventually constant stencil."""

    def __init__(self, A, K=60, I=60, KG=28, KH=52, ns=28):
        self.J = A.J
        self.H = A.H
        self.N = len(self.J) // 2
        self.K = K
        self.I = I
        self.KG = KG
        self.KH = KH
        self.ns = ns
        # Rows from index 242 onward have constant stencils and constant caps.
        self.size = self.N + K + I + 5
        self.build()

    def matrix(self, n):
        # The first variable at site i is the incoming log-ratio. V[-1] is
        # minus half its change at site 0 because the entering edge is fixed.
        J = self.J
        N = self.N
        p = np.zeros((n, 3, n, 3))
        k = ar(n)[None, :] - ar(n)[:, None]
        for j in range(3):
            z = k - (j == 0)
            t = J[np.clip(z + N, 0, 2 * N), :, j]
            p[:, :, :, j] = (t * (abs(z) <= N)[:, :, None]).transpose(0, 2, 1)
        cnt = min(N, n)
        p[:cnt, :, 0, 0] -= 0.5 * J[N - 1 :: -1, :, 1][:cnt]
        return p

    def trial(self, n):
        # Use a finite inverse only to choose trial coefficients.
        a = self.matrix(n).reshape(3 * n, 3 * n)
        ind = ar(3 * n) % 3 != 2
        L = np.linalg.inv(a[np.ix_(ind, ind)])
        W = np.eye(3 * n)
        W[np.ix_(ind, ind)] = L
        W[np.ix_(~ind, ind)] = -a[np.ix_(~ind, ind)] @ L
        U = W.reshape(n, 3, n, 3)
        T = np.eye(3 * n)
        T[np.ix_(ind, ~ind)] = -L @ a[np.ix_(ind, ~ind)]
        return U, T.reshape(n, 3, n, 3)

    def repeat(self, trial, n, K):
        I = self.I
        out = np.zeros((n, 3, n, 3))
        for i in range(n):
            k = ar(max(0, i - K), min(n, i + K + 1))
            j = min(i, I)
            out[i][:, k, :] = trial[j][:, k + j - i, :]
        return out

    def build(self):
        m = self.size
        n = m + self.K + self.N + 1 + self.KG + 1
        U, T = self.trial(self.I + self.K + 124)
        W = self.repeat(U, n, self.K)
        T = self.repeat(T, n, self.KG)
        check(W[:, :, :, 2] == unit(n)[:, :, :, 2])
        check(T[:, :, :, :2] == unit(n)[:, :, :, :2])
        check(T[:, 2] == unit(n)[:, 2])
        L = self.matrix(n)
        A = multiply(W, L)
        W0 = W.copy()
        W0[:, 2] = 0
        B = multiply(L, W0)
        idx = ar(3 * n) % 3 != 2
        ix = idx[: 3 * m]

        def residual(X):
            Y = X[:m].reshape(3 * m, 3 * n)[:, idx][ix]
            return np.max(abs(Y - np.eye(len(Y), Y.shape[1])).sum(1))

        check(residual(A) < 0.001 and residual(B) < 0.001)
        print("spine inverse errors", residual(A), residual(B))
        R = multiply(A, T)[:m]
        R -= unit(n)[:m]
        j = ar(m)
        self.diag = 1 + R[j, 2, j, 2]
        R[j, 2, j, 2] = 0
        R[:, 2, :, 2] = np.minimum(R[:, 2, :, 2], 0)
        self.W = W
        self.T = T
        self.L = L
        self.R = R
        check(rows(W[:m]) < 86)
        check(rows(T[:m]) < 7)
        check(rows(L[:m]) < 11)
        check(self.diag > 0.228)
        check(rows(R) < 0.001)
        print("linear residuals", rows(R).max(0), "min diag", self.diag.min())

    def mapX(self, j, lo, hi):
        # j is a vector of raw sites. Each raw x consists of D_j, V_j, E_j.
        # Interior unknowns are indexed by (D_{k-1}, V_k, E_k), transformed by T.
        n = hi - lo
        F = np.zeros((len(j), 3, n, 3))
        a = np.flatnonzero(j >= -1)
        b = np.flatnonzero(j >= 0)
        F[a, 0] = self.T[1 + j[a], 0, lo:hi]
        F[b, 1:] = self.T[j[b], 1:, lo:hi]
        F[j == -1, 1] = -0.5 * F[j == -1, 0]
        F = F.reshape(3 * len(j), 3 * n)
        F = np.column_stack([F, np.tile(np.eye(3)[:, :2], (len(j), 1))])
        return F

    def prepH(self):
        # Apply the price correction before substitution and absolute values.
        K = self.K
        B = self.KH
        I = self.I
        N = self.N
        n = 2 * B + 1
        ns = self.ns
        KG = self.KG
        a = K + B
        p = 3 * (2 * a + 1)
        H = self.H
        H0 = (
            H[N - B : N + B + 1, N - B : N + B + 1]
            .transpose(2, 0, 3, 1, 4)
            .reshape(3, 3 * n, 3 * n)
        )
        check(np.abs(H).sum((0, 1, 3, 4)) < 300)
        self.drop = np.abs(H).sum((0, 1, 3, 4)) - np.abs(H0).sum((1, 2))
        self.boundsH = np.zeros((self.size, 3, 3 * (ns + 1) + 2, 3 * (ns + 1) + 2))
        R = np.zeros((3, p, p))
        for i in range(self.size):
            if i <= I:
                R.fill(0)
                for j in range(max(i - K, 0), i + K + 1):
                    h = 3 * (j - i + K)
                    C = self.W[i, :, j, :]
                    R[:, h : h + 3 * n, h : h + 3 * n] += (
                        C @ H0.reshape(3, -1)
                    ).reshape(3, 3 * n, 3 * n)
            lo = max(i - a - KG, 0)
            hi = i + a + 2 + KG
            X = self.mapX(ar(i - a, i + a + 1), lo, hi)
            Z = np.abs((X.T @ R) @ X)
            Z[:, -2:, -2:] = 0
            # Collapse all columns at index >=ns, except the two bare shifts.
            b = max(0, ns - lo)
            e = 3 * b
            z = np.concatenate(
                [Z[:, :e], Z[:, e:-2].reshape(3, -1, 3, Z.shape[2]).sum(1), Z[:, -2:]],
                axis=1,
            )
            z = np.concatenate(
                [
                    z[:, :, :e],
                    z[:, :, e:-2].reshape(3, z.shape[1], -1, 3).sum(2),
                    z[:, :, -2:],
                ],
                axis=2,
            )
            self.boundsH[i, :, -z.shape[1] :, -z.shape[2] :] = z


class Cubic(tube.Cubic):
    """Pad the left with the exact comparison and group the unknown tail."""

    def __init__(self, T, z, da=0.0, va=0.0, N=118, M=352):
        self.N = N
        self.s, self.m = fq(M=M)
        self.x = self.s**2
        self.l = bare(-1, N, self.s)
        self.r = bare(1, N, self.s)
        ns = len(z) - 1
        self.k = 3 * ns + 2
        xx = T[:, :, :ns, :] * z[None, None, :ns, :]
        self.first = np.zeros((len(T) + 2, 3, self.k))
        self.re = np.zeros((len(T) + 2, 3))
        self.first[:, 0, 0] = da
        self.first[:, 1, 1] = va
        self.first[1:-1, 0, 2:] = xx[:, 0].reshape(len(T), 3 * ns)
        self.first[2:, 1:, 2:] = xx[:, 1:].reshape(len(T), 2, 3 * ns)
        self.first[1, 1, 2:] = -0.5 * self.first[1, 0, 2:]
        yy = (abs(T[:, :, ns:, :]) * z[-1][None, None, None, :]).sum((2, 3))
        self.re[1:-1, 0] = yy[:, 0]
        self.re[2:, 1:] = yy[:, 1:]
        self.re[1, 1] = 0.5 * yy[0, 0]
        self.re = up * (self.re + eps * sp(self.first))
        self.bounds = absv(self.first, self.re)
        self.tail = np.maximum.accumulate(self.bounds[::-1], axis=0)[::-1]

    def run(self, M=32, kfocus=18):
        # One monotone envelope handles all centers i>=M.
        v = np.array(
            [self.site(i + 2, kfocus) for i in range(M)] + [self.site(M + 2, -1)]
        )
        return v


@lru_cache(None)
def segment(hh):
    h = Dec(hh)
    K = int(Dec(40) / h)
    t = np.array([float((h * k).exp()) for k in range(-K, K + 1)])
    wt = float(2 * (h.exp() - 1) / PI) * t[:-1]
    return t[:-1] * dn, t[1:] * up, wt * up


def incoming(W, T, z, beta, dl, du, hh=".005", J=58, S=78):
    # d=log(q_*/q_t) lies in [dl,du]. z is the cap on transformed unknowns.
    n = len(W)
    m = len(T)
    r = len(z) - 1
    weights = z[np.minimum(ar(m), r)]
    low = q / es(du) * dn
    high = q * up / (1 + dl)
    fd = 2 * low / (1 + low) * dn
    gd = 2 * high / (1 + high) * up
    sm, sp, wt = segment(hh)
    xl = sm**2
    xh = sp**2

    def extrema(mat):
        y = mat * weights
        a = abs(y).sum((1, 2))
        e = y[:, :, 2]
        b = a - abs(e).sum(1)
        return -b + np.minimum(e, 0).sum(1) - eps * a, b + np.maximum(e, 0).sum(
            1
        ) + eps * a

    def interval(k, A, B):
        lo, hi = extrema(k)
        return A / np.array([es(-x) for x in lo]) * dn, B * np.array(
            [es(x) for x in hi]
        ) * up

    ql, qh = interval(T[1 : S + 1, 0], low, high)
    wd, wu = interval(T[1 : S + 1, 0] * 0.5 + T[:S, 1], fd, gd)
    pl, ph = interval(
        np.cumsum(T[:S, 0], axis=0),
        np.cumprod(np.r_[1.0, np.full(S - 1, low)]),
        np.cumprod(np.r_[1.0, np.full(S - 1, high)]),
    )
    el = weights[:, 2]
    # Enclose the bare input by monotonicity, then sweep the opposite branch.
    j = xl * 0 + 0.24
    jp = xh * 0 + 1.2
    ll = np.cumprod(np.full(180, low))
    hhp = np.cumprod(np.full(180, high))
    for k in range(90, 0, -1):
        g = j + xl * ll[2 * k - 1]
        j = dn * (fd / high) * g / (fd + g)
        g = jp + xh * hhp[2 * k - 1]
        jp = up * (gd / low) * g / (gd + g)
    R = xl * 0
    Rp = xh * 0 + 0.9
    vl = np.zeros((J, len(xl)))
    vh = vl.copy()
    for k in range(S - 1, -1, -1):
        a = ql[k] * R + xl / (ph[k] ** 2 * qh[k])
        b = qh[k] * (Rp + el[k + 1]) + xh / (pl[k] ** 2 * ql[k])
        if k < J:
            vl[k] = dn * wd[k] / (wd[k] + b)
            vh[k] = up * wu[k] / (wu[k] + a)
        R = dn * wd[k] * a / (wd[k] + a)
        Rp = up * wu[k] * b / (wu[k] + b)
    g = dn / (jp + ph[0] * (el[0] + Rp) + xh / pl[0])
    gp = up / (j + pl[0] * R + xl / ph[0])
    gl = dn * np.cumprod(np.vstack((g, vl[:-1])), axis=0)
    gh = up * np.cumprod(np.vstack((gp, vh[:-1])), axis=0)
    xmin = (
        np.stack(
            [xl * (gl / col(ph[:J])) ** 2, (gl * np.maximum(0.0, 1 - vh)) ** 2, gl**2],
            axis=1,
        )
        * dn
    )
    xmax = (
        np.stack([xh * (gh / col(pl[:J])) ** 2, (gh * (1 - vl)) ** 2, gh**2], axis=1)
        * up
    )
    # Keep signs in the frequency integral of the common input perturbation.
    P = W[:, :, :J, :].reshape(n * 3, J * 3)
    hi = xmax.reshape(3 * J, -1)
    lo = xmin.reshape(3 * J, -1)
    a = abs(P @ (0.5 * (hi + lo))) + abs(P) @ (0.5 * (hi - lo) + eps * hi)
    val = (a @ (wt * jp)).reshape(n, 3)
    # Analytic tails in frequency and in the column index.
    si = np.ones((m, 3))
    si[:J] = 1e-14
    si[J:] = 40 * (np.cumprod(np.r_[1.0, np.full(m - 1, 0.778)])[J:])[:, None]
    val += np.einsum("iajb,jb->ia", abs(W), si, optimize=True)
    return up * (beta / (1 - beta)) * val


def verify(A, B, z, eta, dl, du, M=32, focus=18, hh=".005"):
    T = B.T
    W = B.W[: B.size]
    R = B.R
    H = B.boundsH
    diag = B.diag
    n = len(W)
    m = len(T)
    ns = len(z) - 1
    cap = z[np.minimum(ar(m), ns)]
    # t shift
    vu = 0.068 * du
    pos = Cubic(T, z, du, vu)
    delta = pos.bounds.max() * up
    base = np.zeros_like(z)
    c = pos.run(M, focus)
    c += Cubic(T, base, du, vu).site(2, focus)
    vec = c[np.minimum(ar(m), M)]
    src = incoming(W, T, z, eta, dl, du, hh=hh)
    a = np.r_[z.flatten(), du, vu]
    hmax = a.max()
    quad = np.einsum("iajk,j,k->ia", H, a, a, optimize=True) * up + 1e-3 * hmax * hmax
    lin = np.einsum("iajb,jb->ia", abs(R), cap, optimize=True) * up + 1e-6 * z.max()
    err = (A.terr + B.drop + 3e-7 * A.Habs + 1e-9) * (delta**2 + du**2)
    err += (1e-6 + 5e-8 * A.Jabs) * (delta + du)
    rem = np.einsum("iajb,jb->ia", abs(W), vec + err, optimize=True) * up
    row = (lin + quad + rem + src) * up

    lim = cap[:n].copy()
    lim[:, 2] = lim[:, 2] * (diag - 1e-7) + 1.135 * dl
    slack = lim - row
    print(
        "shift",
        dl,
        du,
        "radius",
        delta,
        "max ratio",
        (row / lim).max(),
        "min slack",
        slack.min(0),
        flush=True,
    )
    check(delta < 0.012)
    check(slack > 1e-7)
    tail = abs(T[B.size - 1]).sum(axis=1) @ z[-1]
    print("tail", tail, flush=True)
    check(tail < np.array([0.00499, 0.00099, 0.00079]))


def cases():
    # Trial caps in millionths. Repeat the last entry indefinitely.
    def pad(u, v, e):
        def extend(a):
            return list(a) + [a[-1]] * (29 - len(a))

        return np.array([extend(x) for x in [u, v, e]]).T / 1e6

    yield (
        0.0,
        0.0003,
        pad(
            [1471, 368, 225, 175, 132, 97, 70, 51, 37, 30],
            [157, 63, 43, 32, 25, 19, 15, 12, 9, 8],
            [
                930,
                1209,
                1429,
                1481,
                1376,
                1192,
                992,
                811,
                656,
                528,
                424,
                340,
                273,
                219,
                177,
                143,
                116,
                96,
                80,
                69,
                61,
                55,
                51,
                48,
                44,
                41,
                40,
            ],
        ),
    )
    yield (
        0.0003,
        0.0012,
        pad(
            [1500, 300, 180, 100, 70, 50],
            [160, 70, 45, 30, 25],
            [660, 600, 480, 300, 50, 0],
        ),
    )
    yield 0.0012, 0.0045, pad([1600, 500], [180, 80], [0])
    yield 0.0045, 0.0065, pad([1800, 1200], [230, 115], [0])


def main():
    np.seterr(over="raise", invalid="raise", divide="raise", under="ignore")
    check(np.finfo(float).eps == 2.0 ** (-52))
    tube.transition()
    A = tube.Hessian().run()
    B = Weighted(A)
    B.prepH()
    for dl, du, z in cases():
        verify(A, B, z, 0.001, dl, du)
    print("PASS")


if __name__ == "__main__":
    main()
