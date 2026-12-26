"""Check simultaneous continuations in the 366 lower cylinders.
See fork-continuation.md and fork-coverage.md for the proof.
"""

import argparse
import json
import lzma
import subprocess
import tempfile
import time
from ctypes import CDLL, c_double, c_int, c_void_p
from decimal import Decimal as Dec
from decimal import getcontext
from pathlib import Path

import numpy as np

clock = time.perf_counter
rg = np.arange


def check(cond, why="unchecked inequality"):
    if not np.all(cond):
        raise ArithmeticError(why)


def ptr(*a):
    for x in a:
        if x.dtype not in (np.float64, np.int32) or not x.flags.c_contiguous:
            raise ArithmeticError("array convention")
    return [x.ctypes.data for x in a]


def load(binary):
    global lib, C, unfold, bounds, remote
    lib = CDLL(str(Path(binary).resolve()))
    C = lib.chain
    C.argtypes = 5 * [c_int] + 10 * [c_void_p]
    C.restype = None
    unfold = lib.unfold
    unfold.argtypes = [c_int, c_int] + 6 * [c_void_p]
    unfold.restype = None
    bounds = lib.polys
    bounds.argtypes = 4 * [c_int] + 9 * [c_void_p]
    bounds.restype = c_double
    remote = lib.remote
    remote.argtypes = 3 * [c_int] + 9 * [c_void_p]
    remote.restype = c_double


# Ground data. The older proof uses the same words, its lower bound is
# independent of the trial generator below.
DIR = Path(__file__).resolve().parent
data = json.load(lzma.open(DIR / "fork-prices.json.xz", "rt"))["cylinders"]
low = sorted(
    (s for s, c in data.items() if c["side"] == "lower"), key=lambda s: (len(s), s)
)


def markers(s):
    return [i + 1 for i, k in enumerate(s) if k == "1"]


T0 = 1.275074125585776
K = 48
# Physical quadrature grid. Slice down to indices reaching the last tested mass.
getcontext().prec = 55
first = -630
step = Dec(5) / 4
pi = Dec("3.14159265358979323846264338327950288419716939937510582")
powers = [step**i for i in range(first, 175)]
ss_grid = np.array([float(x * x) for x in powers])
mu_grid = np.array([float(x * 2 * step.ln() / pi) for x in powers])


def positions(m, ns):
    # Physical test order c,b,a at each vertex. Interface order pairs a,c
    # followed by the marked coordinates.
    nodes = np.r_[np.array(m) + 1, rg(ns[0] + 2, ns[1])]
    idx = np.empty(2 * ns[1] - 1, int)
    idx[::2] = rg(ns[1]) * 3
    idx[1::2] = rg(ns[1] - 1) * 3 + 2
    return np.r_[idx, nodes * 3 + 1]


class Chain:
    def __init__(self, base, A, M, t, m=0):
        price, v, e = base
        n = len(e)
        check(len(v) == 2 * n - 2 and 0 <= m <= t < n - 2 and n < 450, "tree size")
        check(e[0] == 0 and e[1] == 0 and (v > 0).all())
        p = np.r_[
            0.5 * v[0], 1.0, v[3::2].astype(np.longdouble).cumprod().astype(float)
        ]
        w = np.r_[2 * v[1], p[1:-1] * v[2::2]]
        z = p * e
        # t,m are ray indices. From here use counts including the collapsed arm and the root.
        t += 2
        if m:
            m += 2
        if m:
            j = np.searchsorted(ss_grid, (p[t - 1] * 1.0e-17) ** 2) - 1
            check(j > 0 and p[t - 1] > 1.0e-35)
            ss = ss_grid[j:]
            mu = mu_grid[j:]
            src = np.sort(positions(A, (M, m))).astype(np.int32)
        else:  # inexpensive Newton trial
            s = np.exp(0.39 * rg(int((np.log(p[t - 1]) - 25) / 0.39), 67))
            ss = s * s
            mu = s * (0.78 / np.pi)
            src = np.empty(0, np.int32)
        self.ss, self.mu = ss, mu
        k = len(ss)
        f = len(src)
        val = np.zeros(3 * t)
        J = np.zeros((3 * t, 3 * n))
        X = np.zeros((k, f * (f + 1) // 2))
        Y = np.empty((k, f))
        st = clock()
        C(n, t, m, k, f, *ptr(src, p, w, z, ss, mu, val, J, X, Y))
        st1 = clock()
        a, b = positions(A, (M, t)), positions(A, (M, n))
        a[:3] = [3, 0, 2]
        self.ix = a
        u = (v[1] / v[0]) ** 0.5
        val[0] = 0.25 * val[0] + 0.5 * u
        val[2] += 0.5 / u
        self.val = val[a] - price
        self.raw = J
        self.F = (p, w, e)
        rows = J[a]
        rows[:, ::3] += rows[:, 1::3] * e
        j = rows[:, b]
        j[:, 3 : 2 * n - 1 : 2] = rows[:, 5:-1:3]
        j[:, 4 : 2 * n - 1 : 2] = (
            np.cumsum((rows[:, 6::3] + rows[:, 8::3])[:, ::-1], axis=1)[:, ::-1]
            + 0.5 * j[:, 3 : 2 * n - 1 : 2]
        )
        j[:, 1:3] = rows[:, [0, 2]]
        j[1] *= 0.25
        j[1, 1:3] += [-0.25 * u, 0.25 * u]
        j[2, 1:3] += [0.25 / u, -0.25 / u]
        j[:, 0] = -1
        self.jac = j
        self.tim = [st1 - st, clock() - st1]
        if m:
            st = clock()
            self.sub = src
            i = rg(f)
            self.diag = X[:, i * (2 * f + 1 - i) // 2].sum(0)
            self.B = X.T @ Y
            self.tim.append(clock() - st)


def order(m, b, L):
    # h0 pure spine before active e, h fixed before new free sites
    e = 3 + 2 * (m + L)
    return np.r_[
        rg(2 * m + 3),
        rg(e, e + b),
        np.stack(
            (2 * m + 3 + 2 * rg(L), 2 * m + 4 + 2 * rg(L), e + b + rg(L)), axis=1
        ).ravel(),
    ]


def ids(A, M, L):
    h = 2 * M + 3 + len(A)
    return np.r_[rg(h), (h + 3 * rg(L)[:, None] + rg(2)).ravel()], h + 3 * rg(L) + 2


def extended(base, n):
    t, v, e = base
    ext = n - len(e) + 2
    return t, np.r_[v, np.tile(v[-2:], ext)], np.pad(e, (0, ext))


def rescaled(base, v, idx):
    t, vars, e = base
    n = len(vars)
    h = v[1 : n + 1].copy()
    h[2::2] += 0.5 * h[3::2]
    a = e.copy()
    a[idx] += v[n + 1 :]
    return t + v[0], vars * np.exp(h), a


class Prefix:
    def __init__(self, word):
        self.word = word
        check(all(c in "01" for c in word) and 12 <= len(word) <= 70)
        self.A = markers(word)
        self.N = K
        self.M = len(word)
        self.ids = np.r_[np.array(self.A) + 1, rg(self.M + 2, self.M + 2 + K)]

    def start(self, root):
        # The rational witness in the old threshold proof is used only as a
        # source of initial guesses for Newton. Work with a bare continuation.
        check(self.word.startswith(root))
        c = data[root]
        r = c["radius"]
        a = markers(root)
        u = np.array(c["trial"], float) ** 2
        u /= u[r + 2 + len(a)]
        w = u[:r]
        p = u[r + 2 + len(a) :]
        z = u[r + 2 : r + 2 + len(a)]
        e = np.zeros(self.M + K + 2)
        e[np.array(a) + 1] = z / p[a]
        cut = min(r - 30, max(len(root) + 6, 36))
        q = 0.76806245
        v = np.r_[
            p[-2],
            u[r],
            np.stack((w[:cut] / p[:cut], p[1 : cut + 1] / p[:cut]), 1).ravel(),
            np.tile([2 * q / (1 + q), q], self.M + K - cut),
        ]
        self.base = T0, v, e
        return self

    def nominal(self, allow=0.91):
        base = self.base
        N = self.N
        n = self.M + N
        n0 = 3 + 2 * n + len(self.A)

        def probe(base):
            X = Chain(extended(base, n + 55), self.A, self.M, n)
            j = X.jac
            z = 2 * n + 3
            j[:, z - 2] += j[:, z : z + 110 : 2].sum(1)
            j[:, z - 1] += j[:, z + 1 : z + 110 : 2].sum(1)
            return X.val, np.c_[j[:, :z], j[:, z + 110 : -55]]

        def update(base):
            for _ in range(16):
                v, J = probe(base)
                if max(abs(v[:n0])) < 3.0e-10:
                    return base, v, J
                base = rescaled(
                    base,
                    np.r_[np.linalg.solve(J[:n0, :n0], -v[:n0]), np.zeros(N)],
                    self.ids,
                )
                np.maximum(base[2], 0, out=base[2])
            raise ArithmeticError("trial iteration")

        base, v, J = update(base)
        G = np.linalg.solve(J[:n0, :n0], -J[:n0, n0:])
        d = -np.diag(J[n0:, n0:] + J[n0:, :n0] @ G)
        E = np.maximum(0, v[n0:] / d)
        self.excess = max(v[n0:])
        e0 = allow * 0.5 * E + 1.0e-6
        e0[-11:] = 0
        base = rescaled(base, np.r_[G @ e0, e0], self.ids)
        self.center = update(base)[0]
        return self

    def matrix(self, n, b, hh=20):
        # n b nominal total counts after M; test through n, extra input through b
        A, M = self.A, self.M
        X = Chain(extended(self.center, M + b), A, M, M + n, (M + hh) if hh else 0)
        i, j = order(M, len(A), n), order(M, len(A), b)
        return X.val[i], X.jac[np.ix_(i, j)], X


class Schedule:
    def __init__(self, case, D=23, H=28, F=9, L=33, W=140, B=135):
        # W: extra rows through last copied derivative, B: extra input for J; K is number of trial columns after M
        self.case = case
        check(12 <= L <= 42, "quadratic length")
        A = case.A
        K = case.N
        M = case.M
        self.K = K
        self.M = M
        self.h = h = 3 + 2 * M + len(A)
        self.a = a = 3 + 2 * M + sum(j <= M - F for j in A)
        self.KD = K - D
        self.N = N = K + W
        self.B = N + B
        self.H = H
        self.D = D
        self.L = L
        st = clock()
        v, J, self.X = case.matrix(N, N + B, hh=L)
        self.v = v
        self.J = J
        self.s, self.e = ids(A, M, N + B)
        T = self.T = K + H
        s, e = ids(A, M, T)
        Z = J[: h + 3 * T, : h + 3 * T]
        # choose preconditioners
        V = np.linalg.inv(Z[np.ix_(s, s)])
        G = -V @ Z[np.ix_(s, e)]
        Y = -Z[np.ix_(e, s)] @ V
        S = np.zeros((len(s), h - a))
        I = np.r_[rg(a), rg(h, len(s))]
        S[I] = np.linalg.solve(Z[np.ix_(s[I], s[I])], -Z[np.ix_(s[I], rg(a, h))])
        W0 = np.eye(len(Z))
        T0 = W0.copy()
        W0[np.ix_(s, s)] = V
        W0[np.ix_(e, s)] = Y
        T0[np.ix_(s, e)] = G
        self.beta = np.where((rg(T) < 6) | (case.center[0] > 1.27507418), 0.0, 85.0)
        W0[e] -= self.beta[:, None] * W0[0]
        self.W0 = W0
        W0[s] -= S @ W0[a:h]
        T0[s, a:h] += S
        T0[0, h + 3 * (K - D) :] = 0  # price row stays fixed
        self.T0 = T0
        self.tim = [clock() - st]

    def repeat(self, X, U):
        h, K, D, T = self.h, self.K, self.D, self.T
        n = h + 3 * U
        c = h + 3 * (K - D)
        k = h + 3 * K
        Y = np.zeros((n, n + 3 * self.H))
        Y[:k, : h + 3 * T] = X[:k, :]
        if U > K:
            Y[k:, :c] = np.tile(X[k - 3 : k, :c], (U - K, 1))
            i = 3 * rg(1, U - K + 1)
            cols = i[:, None] + rg(c, h + 3 * T)
            for j in range(3):
                Y[k - 3 + j + i[:, None], cols] = X[k - 3 + j, c:]
        return Y

    def product(self):
        st = clock()
        h, K, D, _T, N = self.h, self.K, self.D, self.T, self.N
        a = self.a
        b0 = h + 3 * self.B
        n0 = h + 3 * N
        k = h + 3 * K
        c = h + 3 * (K - D)
        # W needs rows up to B. J needs last P=N+D+H extra. T through B+P
        P = D + self.H
        SP = self.s
        S = SP[SP < n0]
        WX = self.repeat(self.W0, self.B)
        self.W = WX[: n0 + 3 * D, : n0 + 3 * P]
        sL = np.r_[
            SP, b0 + np.array([3 * i + j for i in range(self.H) for j in range(2)])
        ]
        A = WX[np.ix_(SP, sL)]
        X = self.repeat(self.T0, self.B)[np.ix_(SP, rg(a, h))]
        A += X @ A[a:h]
        A[a:h] *= 0.5
        j = self.J[np.ix_(S, SP)]
        j = np.vstack([j, j[-2:]])
        j[-2:, 1 : h + 2 * K] = 0
        defect = j @ A
        defect[rg(len(S)), rg(len(S))] -= 1
        defect[-2:, -2 + len(S) : len(S)] -= np.eye(2)
        self.normJA = abs(defect).sum(1).max()
        # The price and the corrections from the fixed singleton equations
        # may contribute even beyond the start of the moving columns.
        edge = h + 2 * (K - D)
        fixed = (j[-2:, 1:] @ X[1:]) @ A[a:h, edge:] - A[0, edge:]
        self.normJA += 2 * abs(fixed).sum(1).max()
        check(self.normJA < 0.5, "inverse")
        check(
            abs(self.W0).sum(1).max() < 5000 and abs(self.T0).sum(1).max() < 12,
            "matrices",
        )
        check(abs(self.J).sum(1).max() < 60, "linear price size")
        self.TX = TX = self.repeat(self.T0, self.B + P)
        # assemble W*J*T
        J = self.J
        R = J @ TX[:b0]
        J1 = J[-3:].copy()
        J1[:, 1:k] = 0
        E = J1 @ TX[:b0]
        # for shift>=1, T fixed columns before c, others shift
        A = np.zeros((n0 + 3 * P, R.shape[1]))
        A[:n0] = R
        A[n0:, :c] = np.tile(E[:, :c], (P, 1))
        for j in range(1, P + 1):
            A[n0 + 3 * (j - 1) : n0 + 3 * j, c + 3 * j :] = E[:, c : -3 * j]
        W = self.W
        Z = W @ A
        self.beta1 = np.r_[self.beta[:K], np.repeat(self.beta[K - 1], N + D - K)]
        Z[h + 2 :: 3] += self.beta1[:, None] * TX[0]
        # post n0+D-1 the shifting columns are disjoint from all but the contribution from fixed W cols
        tail = W[-3:, :c] @ A[:c]
        tail[:, :c] = 0
        Z[-3:] -= tail
        s, e = ids(self.case.A, self.M, N + D)
        Z[s, s] -= 1
        self.diag = -Z[e, e]
        Z[e, e] = 0
        # retain signed positive entries of the price as a function of e
        u = h + 3 * rg(self.B + P + self.H) + 2
        self.eidx = u
        self.Elinear = Z[np.ix_(e, u)]
        self.rhs = W @ np.r_[self.v, np.tile(self.v[-3:], P)]
        self.Z = Z
        self.tail = tail
        self.tim.append(clock() - st)
        return self


def tensor(d, U):
    st = clock()
    X = d.X
    L = d.L
    M = d.M
    p, w, e = X.F
    n0 = 2 * (M + L) + 3
    sub = X.sub.astype(np.int32)
    m = len(sub)
    nodes = M + L + 2
    check(m == d.h + 3 * L)
    P = np.c_[p, p, np.r_[w, 1.0]].ravel()
    raw = np.empty((m, m, m))
    diag = X.diag
    unfold(len(p), m, *ptr(sub, P, X.raw, X.B, diag, raw))
    Z = np.nonzero(sub % 3 == 1)[0]
    z = sub[Z]
    raw[:, Z - 1, Z - 1] -= 0.5 * X.raw[np.ix_(sub, z)] * e[z // 3]
    # define variations
    J = np.eye(m)
    ix = np.where(sub % 3 == 0)[0]
    iux = np.where(sub % 3 == 2)[0]
    C = np.zeros((nodes, m))
    C[0, 1] = 1
    C[2:, 4:n0:2] = np.tri(nodes - 2)
    V = C.copy()
    V -= C[-1]
    F = np.empty((m, m))
    F[ix] = V
    F[Z] = V[z // 3] * e[z // 3, None]
    F[Z, n0:] += np.eye(len(Z))
    F[iux[0]] = J[2] - C[-1]
    F[iux[1:]] = V[1:-1] + J[3:n0:2] + 0.5 * J[4:n0:2]
    ia = order(M, len(d.case.A), L)
    F = F[:, ia]
    ix[1]
    po = np.searchsorted(sub, X.ix[order(M, len(d.case.A), d.N)[:m]])
    F = F @ U
    h0 = clock()
    B = F.T @ (raw @ F)
    B = B[po]
    B[1] *= 0.25
    a = 0.5 * (U[2] - U[1])
    r = (d.case.center[1][1] / d.case.center[1][0]) ** 0.5
    B[1] += 0.25 * r * np.outer(a, a)
    B[2] += 0.25 / r * np.outer(a, a)
    d.tim.append(h0 - st)
    d.tim.append(clock() - h0)
    return B


class Proof(Schedule):
    def prep(self, rho=0.265, D=16):
        self.product()
        self.s1, self.e1 = ids(self.case.A, self.M, self.N + self.D)
        self.n1 = self.M + self.N + 2
        self.rho = np.zeros(len(self.eidx))
        self.rho[:D] = rho
        l = self.eidx[: D + 1]
        self.TX[:, l[1:]] -= self.TX[:, l[:-1]] * rho
        m = self.h + 3 * self.L
        M = self.M
        h = self.h
        self.sel = np.r_[
            rg(3 + 2 * max(M - 10, 0), h),
            rg(h, h + 3 * 10),
            rg(h + 3 * 10 + 2, h + 3 * (self.L + 3), 3),
        ]
        U = self.TX[:m, self.sel]
        A = tensor(self, U)
        st = clock()
        n = self.h + 3 * max(self.K, self.L + self.D)
        self.Hshape = self.H
        self.H = abs(self.W[:n, :m] @ A.reshape(m, -1))
        self.nH = n
        self.tim.append(clock() - st)
        h = self.h
        self.ny = len(self.Z[0])
        self.E0 = np.zeros(self.ny)
        self.E0[h + 2 : h + 3 * self.K : 3] = self.case.center[2][self.M + 2 :]
        self.e00 = self.E0.copy()
        for j in range(D - 1, -1, -1):
            self.E0[l[j]] += rho * self.E0[l[j + 1]]
        for j in range(D):
            for k in range(j + 1, D + 1):
                self.Elinear[j, k] += self.diag[j] * rho ** (k - j)
        self.S1, self.E1 = ids(self.case.A, self.M, (self.ny - h) // 3)
        self.aidx = order(self.M, len(self.case.A), self.B)
        self.midx = np.r_[
            np.array(self.case.A) + 1, rg(self.M + 2, self.B + self.M + 2)
        ]
        self.n_p = h + 3 * self.K
        self.basecaps = np.zeros(self.ny)
        self.basecaps[h::3] = 0.00000045
        self.basecaps[h + 1 :: 3] = 0.000004
        self.basecaps[h + 2 :: 3] = 0.000004
        return self

    def remainder(self, r, coarse=False):
        p, w, e = self.X.F
        h, K, M, L, _B = self.h, self.K, self.M, self.L, self.B
        N = len(p)
        t = self.n1
        b = h + 3 * self.B
        T = self.TX[:b]
        raw = abs(T) @ r
        track = np.r_[h + 3 * rg(11) + 2, h - rg(1, 4)]  # 14 tracked y
        # use extra scalar tail above nH
        A = np.zeros((b, 16))
        A[:, :14] = T[:, track] * r[track]
        m = h + 3 * L
        x = r.copy()
        x[self.sel] = 0
        lost = abs(T[:m]) @ x
        A[:m, 15] = lost
        A[m:, 15] = raw[m:]
        A[m:, :14] = 0
        A[:m, 14] = np.maximum(0, raw[:m] - np.abs(A[:m, :14]).sum(1) - lost)
        check(np.isin(track, self.sel).all())
        # to raw x
        u = A[np.argsort(self.aidx)]
        dp = np.zeros((N, 16))
        dw = np.zeros_like(dp)
        de = np.zeros_like(dp)
        dp[0] = u[1]
        dp[0, :14] *= -1
        dw[0] = u[2] + dp[0]
        dp[1:-1] = u[4 : 2 * N - 1 : 2]
        dw[1:-1] = u[3 : 2 * N - 1 : 2] + 0.5 * dp[1:-1]
        de[self.midx] = u[2 * N - 1 :]
        for V in (dp, dw, de):
            V[:, 14:] = V[:, 14:] * (1 + 1e-9) + 1.0e-12
        self.rawrad = raw
        self.shifts = dp, dw, de
        if coarse:
            a = np.log(p[t - 1])
            y = np.exp(0.45 * rg(int((a - 16) / 0.45), 38))
            s, mu = y * y, y * (0.9 / np.pi)
        else:
            s, mu = self.X.ss, self.X.mu
        multiple = (-len(s)) % 8
        s = np.pad(s, (0, multiple), mode="edge")
        mu = np.pad(mu, (0, multiple))
        result = np.zeros((N, 6))
        st = clock()
        self.pk = bounds(
            N, len(s), M + L + 2, t, *ptr(dp, dw, de, p, w, e, s, mu, result)
        )
        self.btime = clock() - st
        check(
            self.pk < 0.65 and np.isfinite(result).all() and result.min() >= 0, "series"
        )
        result[0, 0::3] *= 0.25
        anti = (self.case.center[1][1] / self.case.center[1][0]) ** 0.5
        u = 0.5 * abs(dw[0]).sum()
        # Pay even the whole quadratic term for the antisymmetric mode.
        result[0, 0] += 0.5 * anti * u * u
        result[0, 2] += 0.5 / anti * u * u
        sub = self.X.ix[order(self.M, len(self.case.A), self.N)]
        y = result[:, :3].ravel()[sub] + result[:, 3:].ravel()[sub]
        late = y[-3:]
        if not coarse:
            # At a translated center the slots before K are frozen. Later raw
            # radii are bounded by the suffix maxima for the actual trial.
            late = np.zeros(3)
            q = M + K + 1

            def after(x, j):
                a = abs(x).sum(1)
                a[:j] = 0
                return (
                    np.maximum.accumulate(a[::-1])[::-1].copy()
                    * (rg(N) >= j)
                    * 1.000001
                )

            dr, wr, zr = after(dp, q), after(dw, q), after(de, q + 1)
            check(dr.sum() < 0.3 and wr.max() < 0.1, "late shifts")
            j = remote(N, len(s), t, *ptr(dr, wr, zr, p, w, e, s, mu, late))
            check(
                j < 0.65 and np.isfinite(late).all() and late.min() >= 0, "late series"
            )
        return np.r_[y, np.tile(late, self.D + self.Hshape)] * 1.000001

    def one(self, R, coarse):
        E = self.e1
        s = self.s1
        y = np.maximum(R - self.E0, self.E0)
        # Include rounding of the coupled-trial coordinates.
        y[self.E1] += 1.0e-14
        n = self.nH
        r = self.remainder(y, coarse=coarse)
        z = y[self.sel]
        A = self.H @ (z[:, None] * z).ravel()
        # Rounding and analytical allowances. Check geometry and all
        # preconditions at the final inclusion, independently of the iteration.
        G = abs(self.W) @ (r + 4.0e-10) + 1.0e-9
        uy = y.copy()
        uy[self.E1[:-1]] += self.rho[:-1] * y[self.E1[1:]]
        S = abs(self.Z) @ uy
        S[E] = (
            abs(self.Z[np.ix_(E, self.S1)]) @ y[self.S1]
            + np.maximum(self.Elinear, 0) @ R[self.E1]
            - self.Elinear @ self.e00[self.E1]
        )
        # From the final row onwards, columns before the split stay fixed.
        # Take absolute values separately on the moving part and on spills
        # from the fixed part, removing the singleton diagonal as usual.
        c = self.h + 3 * self.KD
        moving = uy.copy()
        for j in range(c, c + 3):
            moving[j::3] = np.maximum.accumulate(uy[j::3][::-1])[::-1]
        S[-3:] = abs(self.Z[-3:]) @ moving + abs(self.tail) @ uy
        z = self.Z[-1]
        v = z[self.E1]
        early = self.KD
        cap = R[self.E1].copy()
        ec = self.e00[self.E1].copy()
        cap[early:] = np.maximum.accumulate(cap[early:][::-1])[::-1]
        ec[early:] = np.maximum.accumulate(ec[early:][::-1])[::-1]
        S[-1] = (
            abs(z[self.S1]) @ moving[self.S1]
            + abs(self.tail[-1]) @ uy
            + np.maximum(v, 0) @ cap
            + np.maximum(-v, 0) @ ec
        )
        U = G + S
        U[:n] += A
        U[n:] += np.tile(A[-3:], (len(U) - n) // 3)
        U[s] += abs(self.rhs[s])
        U[E] += self.rhs[E] + self.E0[E] * self.diag
        U[E] += self.beta1 * (self.case.center[0] - T0)
        U[E] = np.maximum(0, U[E] / self.diag)
        p = self.n_p
        u = np.zeros_like(R)
        u[: p - 3] = U[: p - 3]
        u[p - 3 :] = np.tile(U[p - 3 :].reshape(-1, 3).max(0), (len(R) - p) // 3 + 1)
        return u

    def go(self, nit=12, verbose=0):
        R = np.maximum(self.basecaps, 2 * self.E0)
        E = self.E1
        for k in range(nit):
            for j in range(15, -1, -1):
                R[E[j]] = max(R[E[j]], self.rho[j] * R[E[j + 1]] + 1.0e-9)
            u = self.one(R, coarse=True)
            if verbose:
                print(
                    k,
                    "gap",
                    max(u - R),
                    np.argmax(u - R),
                    "peak",
                    self.pk,
                    "late",
                    u[-3:],
                    "tim",
                    self.btime,
                )
            if np.all(u + 2.0e-10 < R):
                u = self.one(R, coarse=False)
                if verbose:
                    print(
                        "final gap",
                        max(u - R),
                        np.argmax(u - R),
                        "late",
                        u[-3:],
                        "tim",
                        self.btime,
                    )
                if np.all(u + 2.0e-10 < R):
                    self.conditions(R)
                    self.gap = min(R - u)
                    self.steps = k
                    return R
            check(u.max() < 0.015, "trial escape")
            R = np.maximum(self.basecaps, u * 1.13 + 1.0e-8)
            R[E] = np.maximum.reduce(
                [self.basecaps[E], 2 * self.E0[E], u[E] * 1.05 + 1.0e-7]
            )
        raise ArithmeticError("no inclusion")

    def conditions(self, R):
        p, w, e = self.X.F
        t, v, initial = self.case.center
        m = self.M
        K = self.K
        A = np.array(self.case.A) + 1
        r = R[self.E1]
        h = self.h
        check(np.isfinite(R).all() and np.min(R) > 0 and max(R) < 0.012, "radius")
        check((r[:-1] >= self.rho[:-1] * r[1:] + 1.0e-12).all(), "coupling")
        check(np.all(self.diag > 0.15) and np.all(self.diag < 0.4), "mark derivative")
        check(
            np.max(abs(self.v + t)) < 1.8 and np.min(self.v + t) > 0.5, "trial prices"
        )
        check(abs(t - T0) < 0.0001 and len(p) < 410 and len(self.X.sub) < 340)
        check(len(self.X.ss) < 810 and len(self.Z[0]) < 1650)
        check(np.all(np.isfinite(self.Z)) and np.all(np.isfinite(self.H)))
        check(np.all(self.E0 < 0.012) and np.all(initial >= 0))
        mask = np.ones(m + 2, dtype=bool)
        mask[A] = False
        check(
            np.all(initial[: m + 2][mask] == 0) and np.all(initial[-2:] == 0),
            "fixed sites",
        )
        check(p.min() > 1.0e-54 and p.max() < 6 and w.min() > 1.0e-54 and w.max() < 6)
        check(min(p[: m + K + 2]) > 1.0e-17 and p[self.n1 - 1] > 1.0e-35)
        check(max(abs(self.TX).sum(1)) < 15)
        # Uniform Taylor radii, both in the initial and all translated maps.
        rad = self.rawrad.copy() + 1.0e-12
        for j in range(h + 3 * K, h + 3 * K + 3):
            rad[j::3] = np.maximum.accumulate(rad[j::3][::-1])[::-1]
        check(rad[0] < 2.0e-6, "price")
        a = rad[np.argsort(self.aidx)]
        n = len(p)
        V = a[3 : 2 * n - 1 : 2]
        U = a[4 : 2 * n - 1 : 2]
        D = V + 0.5 * U
        Z = np.zeros(n)
        Z[self.midx] = a[2 * n - 1 :]
        ell = U.sum() + D.max() + a[1] + a[2]
        check(ell < 0.15 and Z.max() < 0.015 and e.max() < 0.5, "log shift")
        check((e[A] - Z[A] > 1.0e-9).all(), "positive marks")
        # Bound the inverse at zero frequency by a grounded circuit.
        z = e * p
        left = np.zeros(n)
        right = np.zeros(n)
        for j in range(n - 1):
            l = left[j] + z[j]
            left[j + 1] = w[j] * l / (w[j] + l)
        for j in range(n - 2, -1, -1):
            u = right[j + 1] + z[j + 1]
            right[j] = w[j] * u / (w[j] + u)
        rho = p / (left + right + z)
        self.gamma = ell + rho @ Z
        check(
            self.gamma < 0.28 and max(rho) < 20 and p[m + K + 1] < 5 * left[m + K + 1],
            "resistance",
        )
        # All trial ratios are dyadic. Enclose the logarithmic perturbations
        # using exp(x) <= 1/(1-x) on [0,1).
        q = np.r_[v[3::2], np.repeat(v[-1], n - len(initial))]
        d = np.r_[v[2::2], np.repeat(v[-2], n - len(initial))]
        check(np.min(q * (1 - U)) > 0.61 and np.max(q / (1 - U)) < 1.34, "q")
        check(np.min(d * (1 - D)) > 0.63 and np.max(d / (1 - D)) < 1.35, "d")
        check(np.all(v[:2] > 0.16) and np.all(v[:2] < 0.60), "arm")
        j = m + K
        check(
            np.all(q[j:] * (1 - U[j:]) > 0.75) and np.all(q[j:] / (1 - U[j:]) < 0.772)
        )
        check(np.all(d[j:] * (1 - D[j:]) > 0.85) and np.all(d[j:] / (1 - D[j:]) < 0.90))
        # Split the Lambert price interval in two.
        band = (0.765, 0.7681) if t < 1.27512 else (0.763, 0.766)
        for x in band:
            y = q[j:] / x
            c = (d[j:] * (1 + x) / (2 * x)) ** 2 / y
            check(
                np.min(y * (1 - U[j:])) > 0.9951 and np.max(y / (1 - U[j:])) < 1.0049,
                "ratio entry",
            )
            check(
                np.min(c * (1 - 2 * V[j:])) > 0.9981
                and np.max(c / (1 - 2 * V[j:])) < 1.0019,
                "edge entry",
            )
        check(r[-1] < 0.00079, "singleton entry")


def build(directory):
    binary = Path(directory) / "fork.so"
    subprocess.run(
        [
            "g++",
            "-O3",
            "-std=c++17",
            "-fPIC",
            "-shared",
            "-march=native",
            "-ffp-contract=off",
            "-Wno-psabi",
            str(DIR / "fork-kernel.cpp"),
            str(DIR / "fork-major.cpp"),
            "-o",
            str(binary),
        ],
        check=True,
    )
    load(binary)


def verify(prefix, L, verbose=False):
    p = Proof(prefix, L=L).prep()
    p.go(verbose=verbose)
    return np.array([p.gap, p.normJA, p.gamma, p.pk, p.steps])


def choice(p):
    # Untrusted search policy. The proof uses only individual successful boxes.
    a = (p.center[0] - T0) * 1.0e6
    if a > 35:
        return 0.0014, 14
    if a > 20:
        return 0.00125, 14
    if a > 9:
        return 0.0011, 14
    if a > 3:
        return 0.00099, 14
    if a > 1:
        return 0.00093, 16
    if a > 0.25:
        return 0.00088, 22
    if a > 0.08:
        return 0.000835, 28
    return 0.00080, 36


def generate(i, word):
    root = low[i]
    try:
        p = Prefix(word).start(root).nominal()
    except ArithmeticError as err:
        raise ArithmeticError((i, word, "failure of initial iteration")) from err
    stop, L = choice(p)
    if p.excess <= stop:
        try:
            score = verify(p, L)
        except ArithmeticError as err:
            if p.excess < 0.00040:
                if L == 38:
                    raise
                try:
                    score = verify(p, 38)
                except ArithmeticError as fail:
                    raise ArithmeticError((word, str(err), str(fail))) from fail
                else:
                    yield word, 38, score
                    return
        else:
            yield word, L, score
            return
    for bit in "01":
        yield from generate(i, word + bit)


def tree(i, records):
    # Verify prefix-freeness and the Kraft sum using integers.
    root = low[i]
    check(bool(records), "empty certificate")
    byword = sorted(w for w, L in records)
    for w in byword:
        check(w.startswith(root) and set(w) <= {"0", "1"} and len(w) <= 70, "prefix")
    check(
        all(not v.startswith(w) for w, v in zip(byword, byword[1:])),
        "duplicates or overlap",
    )
    check(sum(1 << (70 - len(w)) for w in byword) == 1 << (70 - len(root)), "coverage")


def read_manifest(path):
    out = [[] for _ in low]
    with (lzma.open if path.suffix == ".xz" else open)(path, "rt") as f:
        for row in f:
            a, w, b = row.split()
            i = int(a)
            check(0 <= i < len(low) and 12 <= int(b) <= 42)
            out[i].append((w, int(b)))
    return out


def execute(args):
    check(
        len(low) == 366
        and [sum(x.index("1") == i for x in low) for i in (11, 12, 13)]
        == [13, 209, 144]
    )
    check(np.finfo(float).eps == 2**-52 and np.finfo(np.longdouble).eps <= 2**-63)
    np.seterr(over="raise", invalid="raise", divide="raise", under="ignore")
    if args.word:
        w = args.word
        (r,) = [s for s in low if w.startswith(s)]
        p = Prefix(w).start(r).nominal()
        L = args.length or choice(p)[1]
        print("PASS", w, L, verify(p, L, True))
        return
    start, end = args.start, args.stop
    check(0 <= start < end <= len(low), "range")
    if args.generate:
        check(not args.coverage_only)
        dest = open(args.generate, "x", buffering=1)
    else:
        groups = read_manifest(Path(args.manifest))
    total = 0
    high = -np.inf
    gap = np.inf
    st = clock()
    for i in range(start, end):
        if args.generate:
            records = []
            tasks = generate(i, low[i])
        else:
            records = groups[i]
            tree(i, records)
            if args.coverage_only:
                total += len(records)
                continue
            tasks = (
                (w, L, verify(Prefix(w).start(low[i]).nominal(), L)) for w, L in records
            )
        for w, L, s in tasks:
            if args.generate:
                print(i, w, L, file=dest)
                records.append((w, L))
            total += 1
            gap = min(gap, s[0])
            high = np.maximum(high, s[1:])
            if total % 100 == 0:
                print(
                    "tested",
                    total,
                    "through",
                    i,
                    w,
                    "seconds",
                    int(clock() - st),
                    flush=True,
                )
        if args.generate:
            tree(i, records)
        print(
            "tree",
            i,
            len(records),
            "total",
            total,
            "gap",
            gap,
            "maxima",
            high.tolist(),
            "seconds",
            int(clock() - st),
            flush=True,
        )
    if args.generate:
        dest.close()
    print("COVERAGE" if args.coverage_only else "PASS", start, end, total, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--manifest", default=DIR / "fork-cover.txt.xz", help="word list from the proof"
    )
    p.add_argument(
        "--start", type=int, default=0, help="first lower cylinder (zero-based)"
    )
    p.add_argument("--stop", type=int, default=len(low), help="exclusive upper index")
    p.add_argument("--word", help="check this single binary prefix")
    p.add_argument("--length", type=int, help="quadratic calculation length for --word")
    p.add_argument("--generate", help="subdivide and check, writing a new text file")
    p.add_argument(
        "--coverage-only", action="store_true", help="check combinatorial coverage only"
    )
    args = p.parse_args()
    if args.coverage_only:
        check(not args.word)
        execute(args)
    else:
        with tempfile.TemporaryDirectory() as directory:
            build(directory)
            execute(args)


if __name__ == "__main__":
    main()
