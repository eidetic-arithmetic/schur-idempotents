"""Certify simultaneous inactivity from 155 on the last 16 lower prefixes.

See fork-limit.tex. The two source files must be in the same directory.
"""

import argparse
from ctypes import CDLL, c_int, c_void_p
import json
import lzma
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np

rg = np.arange
here = Path(__file__).resolve().parent
k = 208
length = 274
b = k + length
n = b + length
N = 264
D = 40
size = 154
eps = 1.5e-22
fine = False


def contact_grid():
    """Select the longer trial and tighter errors of fork-catalogue.tex."""
    global k, length, b, n, N, eps, fine
    k, length, N = 272, 336, 334
    b, n = k + length, k + 2 * length
    eps, fine = 1.0e-28, True


def check(x):
    if not np.all(x):
        raise ArithmeticError("failed inequality")


def ptr(*x):
    for t in x:
        check(t.flags.c_contiguous and t.dtype in (np.float64, np.int32, np.longdouble))
    return [t.ctypes.data for t in x]


def build(root):
    file = Path(root) / "kernel.so"
    subprocess.run(
        [
            "g++",
            "-std=gnu++17",
            "-O3",
            "-ffp-contract=off",
            "-fno-fast-math",
            "-fPIC",
            "-shared",
            str(here / "fork-contact.cpp"),
            str(here / "fork-limit.cpp"),
            "-o",
            str(file),
        ],
        check=True,
    )
    lib = CDLL(str(file.resolve()))
    lib.contact.argtypes = [c_int] * 3 + [c_void_p] * 5
    lib.contact.restype = None
    lib.derivative.argtypes = [c_int] * 2 + [c_void_p] * 3
    lib.derivative.restype = None
    lib.derivative_contact.argtypes = [c_int] * 2 + [c_void_p] * 3
    lib.derivative_contact.restype = None
    return lib


def initial(lib, A, records):
    # First component of a pair is the working high part.
    a = np.array(A, dtype=np.int32)
    h0 = 5 + len(A)
    x = np.array([[float.fromhex(u) for u in t.split()] for t in records])
    check(x.shape == (h0 + 2 * k, 2))
    check((x[:, 0] > 0) & (abs(x[:, 1]) < 1.7e-16 * x[:, 0]))
    check(x[1:3] == x[3:5])
    full = np.vstack((x, np.tile(x[-2:], (n - k, 1))))
    hi, lo = full.T.copy()
    check(1.275 < hi[0] < 1.276)
    check((hi[1:5] > 0.15) & (hi[1:5] < 0.61))
    check((hi[5:h0] > 1.0e-7) & (hi[5:h0] < 0.15))
    v = np.r_[hi[1:3], hi[h0:]]
    d, q = v[2::2], v[3::2]
    check((q > 0.742) & (q < 1.277) & (d > 0.845) & (d < 1.115))
    check(q[70:] < 0.7685)
    p = np.r_[0.5 * v[0], 1.0, q.astype(np.longdouble).cumprod().astype(float)]
    w = np.r_[2 * v[1], p[1:-1] * d]
    check(max(p) < 4.98 and min(p[:72]) > 1.0e-6)
    check(sum(p[:72]) > 35)
    e = np.zeros(n + 2)
    e[a + 1] = hi[5:h0]
    y = np.empty(h0 + 2 * b + n + 3)
    lib.contact(n, b, len(A), *ptr(a, hi, lo, y), None)
    check(np.max(abs(y[: h0 + 2 * b])) < (1.0e-30 if fine else 1.25e-22))
    marks = y[h0 + 2 * b + max(A) + 1 : h0 + 2 * b + b + 1]
    check(max(abs(marks)) < 0.001)
    raw = np.zeros((3 * b + 6, 3 * n + 6))
    if fine:
        total = hi.astype(np.longdouble) + lo
        vel = np.r_[total[1:3], total[h0:]]
        elt = np.zeros(n + 2, dtype=np.longdouble)
        elt[a + 1] = total[5:h0]
        check(min(p) > 1.0e-119 and min(p[: b + 2]) > 1.0e-78)
        lib.derivative_contact(n + 2, b + 2, *ptr(vel, elt, raw))
    else:
        lib.derivative(n + 2, b + 2, *ptr(v, e, raw))
    check(np.isfinite(raw))
    u = (v[1] / v[0]) ** 0.5
    raw[0] *= 0.25
    raw[0, [0, 2]] += [-0.25 * u, 0.25 * u]
    raw[2, [0, 2]] += [0.25 / u, -0.25 / u]
    return raw, p, w, e, marks


class Box:
    def __init__(self, A, first, raw, p, w, e, marks):
        self.A = A = np.asarray(A, dtype=int)
        self.p, self.e = p, e
        h = self.h = 2 + len(A)
        m = self.m = max(A)
        m0 = self.m0 = size - m
        self.first = first
        self.T = 2.0e-16 if m >= 58 else 1.8e-14
        if fine:
            self.T = 1.0e-26
        ns = h + 2 * b
        nt = h + 2 * n
        nk = h + 2 * k
        self.step = lcut = nk - 2 * D
        self.sl = sl = ns + 2
        ncore = h + 2 * N
        nd = ncore + (nt - nk) - 2

        # First tip pair, then prescribed marks, then pairs (edge, next column).
        ia = np.r_[0, 2, 3 * (A + 1) + 1]
        ed = rg(1, n + 1)
        ib = np.stack((3 * ed + 2, 3 * ed + 3), axis=1).ravel()
        iz = 3 * (rg(m + 1, b + 1) + 1) + 1
        iaa = np.r_[ia, ib[: 2 * b], iz]
        ibb = np.r_[ia, ib, iz[:m0]]
        loc = iaa // 3 - 1
        rows = raw[iaa]
        rows[:, ::3] += rows[:, 1::3] * e
        sums = rows[:, ::3] + rows[:, 2::3]
        plus = np.cumsum(sums[:, ::-1], axis=1)[:, ::-1][:, 2:]
        minus = -np.cumsum(sums, axis=1)[:, 1:-1]
        J = rows[:, ibb].copy()
        J[:, h + 1 : nt : 2] = np.where(ed[None, :] <= loc[:, None], minus, plus)

        # Propose the linear substitution, using a finite inverse.
        V0 = np.linalg.inv(J[:ncore, :ncore])
        V = np.zeros((nt, nd))
        V[:nk, :ncore] = V0[:nk]
        G = np.zeros((nt, m0))
        G[:nk] = -V0[:nk] @ J[:ncore, nt:]
        g = np.r_[V0[:nk].sum(1), np.tile(V0[nk : nk + 2].sum(1), n - k)]
        for i in range(n - k):
            V[nk + 2 * i : nk + 2 * i + 2, lcut + 2 * i : ncore + 2 * i] = V0[
                nk : nk + 2, lcut:
            ]
        # One extra pair and one extra singleton test cover all translates.
        ix = np.r_[rg(ns), ns - 2, ns - 1, rg(ns, len(J)), len(J) - 1]
        self.loc = loc[ix]
        L = J[ix, :nt]
        L[[ns, ns + 1, -1], :nk] = 0.0
        self.K = -(L @ G + J[ix, nt:])
        self.K[[ns, ns + 1, -1]] = 0.0
        self.c = L @ g - 1.0
        JV = L @ V
        JV[rg(ns), rg(ns)] -= 1.0
        JV[ns, ns - 2] -= 1.0
        JV[ns + 1, ns - 1] -= 1.0
        self.JV = JV
        self.res = np.r_[marks, marks[-1]]
        self.V, self.G, self.g = abs(V), abs(G), abs(g)

        # The grounding path test bounds p_j times the resistance, and
        # gives row sums of a positive matrix dominating shunt interactions.
        use = np.r_[A + 1, rg(m + 2, size + 2)]
        L = np.full(len(p), np.inf)
        for j in A + 1:
            dist = np.r_[np.cumsum(1 / w[:j][::-1])[::-1], 0.0, np.cumsum(1 / w[j:])]
            L = np.minimum(L, 1 / (p[j] * e[j]) + dist)
        check(max(p * L) < 18 and p[k + 1] * L[k + 1] < 7.9)
        rsum = np.minimum(L[:, None], L[use]) * np.sqrt(p[:, None] * p[use])
        self.Cz = rsum.sum(1) * 1.0001
        check(max(self.Cz[use]) < 150)
        self.js = np.abs(raw[iaa[ix]])
        check(max(self.js.sum(1)) < 35)
        self.column = np.zeros(len(ix), bool)
        self.column[0] = True
        self.column[h + 1 : sl : 2] = True

    def test(self, lo, up, E, final=False):
        h, m, sl, m0, loc = self.h, self.m, self.sl, self.m0, self.loc
        Y = np.maximum(lo, up)
        R = 1.000001 * (self.V @ Y + self.G @ E + self.g * self.T)
        z = np.zeros(n + 2)
        z[self.A + 1] = R[2:h]
        z[m + 2 : size + 2] = E
        # Cumulative absolute log errors. Keep the column at the test fixed.
        tot = np.r_[0.0, np.cumsum(np.r_[R[0], R[h + 1 :: 2]], dtype=np.longdouble)]
        U = abs(tot[loc + 1, None] - tot[None, :]).astype(float) + 1.0e-17
        W = U.copy()
        W[:, 0] = U[:, 1] + R[1]
        W[:, 1 : n + 1] += R[h::2]
        if final:
            check(np.isfinite(R))
            check(max(z) < 1.9e-5)
            check((z[self.A + 1] < 0.97 * self.e[self.A + 1]))
            check(tot[-1] + max(R) < 0.001)
            check(np.all(E[: self.first] == 0) and min(E[self.first :]) > 1.0e-21)
            check(min(np.r_[lo, up]) > 0)
            check(np.max(np.r_[lo, up]) < 0.0001)
            # Price projection. We may discard the entire ray after 154.
            price = (
                eps
                + 1.01
                * np.dot(
                    E * self.p[m + 2 : size + 2], np.maximum(self.res[:m0], 0.0) + eps
                )
                / 60
            )
            check(price < 0.99 * self.T)

        # Frozen row derivatives (own log-mass coefficients are immaterial).
        j = self.js
        a, r, w = j[:, ::3], j[:, 1::3], j[:, 2::3]
        A = ((a + r * self.e) * (U**2) + w * (W**2)).sum(1)
        B = (r * z * U).sum(1)
        C = r @ (self.Cz * z**2)

        # Charges for trial errors, quadratures, finite models and
        # arithmetic. Special handling of the antisymmetric tip mode.
        scale = ((a + r * self.e) * U + w * W + r * z).sum(1)
        rel, absolute = (2.0e-11, 2.0e-28) if fine else (1.0e-8, 2.0e-22)
        err = rel * (scale + self.T) + absolute
        err[:sl] += rel * Y[:sl]
        err[sl:] += rel * abs(self.res)
        err[:2] += 2 * (R[0] + R[1]) ** 2 + 2 * rel * (R[0] + R[1])
        large = 0.516 * A + 1.014 * C + 2.028 * np.sqrt(A * C) + 1.01 * B + err
        small = 0.502 * A + 1.01 * B + err
        large[:2] += A[:2]
        # y minus the spine prices. Order of upper and lower errors
        # depends on whether this is a column or a row.
        y = abs(self.JV[:sl]) @ Y + abs(self.K[:sl]) @ E + abs(self.c[:sl]) * self.T
        yp = np.where(self.column, large, small)[:sl] + y
        ym = np.where(self.column, small, large)[:sl] + y
        # Direct singleton tests. Keep the favorable sign in the
        # price column, and use the signed intervals for y.
        j = self.JV[sl:]
        c = self.c[sl:]
        Hi = self.res + large[sl:] + np.maximum(j, 0) @ up + np.maximum(-j, 0) @ lo
        Hi += (
            np.maximum(0, -self.K[sl:]) @ E
            + np.maximum(0, c) * self.T
            + abs(c) * 2 * eps
        )
        d = np.diag(self.K[sl:])
        if final:
            check(min(d) > 0.18)
            s = slice(self.first, m0)
            ratios = np.array(
                [max(yp / up[:sl]), max(ym / lo[:sl]), max(Hi[s] / (d[s] * E[s]))]
            )
            print(
                "faces",
                ratios,
                "price",
                price / self.T,
                "late",
                max(Hi[m0:]),
                "mass",
                max(z),
                flush=True,
            )
            check(max(ratios) < 0.999)
            check(max(Hi[m0:]) < -1.0e-20)
            # The first fifteen prefixes also exclude sites 152 to 154.
            if m < 61:
                check(max(Hi[m0 - 3 :]) < -3.0e-17)
            # Optional price enclosures for the marginal cost certificate.
            # Keep the displayed binary64 K explicitly, with its arithmetic
            # error against the caps already charged in the linear tests.
            spread = abs(c) * price
            lower = self.res - small[sl:] - np.maximum(j, 0) @ lo
            lower -= np.maximum(-j, 0) @ up + spread
            upper = self.res + large[sl:] + np.maximum(j, 0) @ up
            upper += np.maximum(-j, 0) @ lo + spread
            return self.K[sl : sl + m0], E, lower[:m0], upper[:m0], R
        # Proposal only. Start the common plateau early enough that the
        # shifted inverse rows never sample a nonconstant cap.
        t = self.step
        minimum = 3.0e-28 if fine else 3.0e-22
        floor = max(minimum, 1.06 * max(max(yp[t:]), max(ym[t:])))

        def next_cap(f):
            r = np.full_like(up, floor)
            r[:t] = np.maximum(minimum, 1.05 * f[:t])
            return r

        enew = np.maximum(Hi[:m0] / d * 1.02, 1.0e-20)
        enew[: self.first] = 0.0
        return next_cap(ym), next_cap(yp), enew

    def run(self):
        lo = up = np.full(self.V.shape[1], 1.0e-20)
        E = (
            np.maximum(0, self.res[: self.m0]) / np.diag(self.K[self.sl :]) * 1.02
            + 1.0e-19
        )
        E[: self.first] = 0
        for _ in range(20):
            lo, up, E = self.test(lo, up, E)
        check(np.all(lo[self.step :] == lo[-1]) and np.all(up[self.step :] == lo[-1]))
        return self.test(lo, up, E, True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", type=int, default=350)
    parser.add_argument("--stop", type=int, default=366)
    opt = parser.parse_args()
    check(350 <= opt.start < opt.stop <= 366)
    check(np.finfo(np.longdouble).eps <= 2**-63)
    check(np.finfo(float).eps == 2**-52)
    np.seterr(over="raise", invalid="raise", divide="raise", under="ignore")
    trials = json.loads(lzma.decompress((here / "fork-limit.json.xz").read_bytes()))
    data = json.loads(lzma.decompress((here / "fork-prices.json.xz").read_bytes()))[
        "cylinders"
    ]
    low = sorted(
        (s for s, c in data.items() if c["side"] == "lower"), key=lambda s: (len(s), s)
    )
    check(len(low) == 366)
    start = time.perf_counter()
    count = 0
    with tempfile.TemporaryDirectory() as root:
        lib = build(root)
        for i in range(opt.start, opt.stop):
            s = low[i]
            check(len(s) >= 53 and s[-1] == "1")
            check((len(s) < 61) == (i < 365))
            for f in range(9 if i == 365 else 1):
                A = [l + 1 for l, w in enumerate(s) if w == "1"]
                if f:
                    A.append(len(s) + f)
                check(max(A) < 70)
                key = "%d.%d" % (i, f)
                first = 8 if key == "365.0" else 0
                print("case", key, "through", max(A) + first, flush=True)
                model = initial(lib, A, trials[key])
                Box(A, first, *model).run()
                count += 1
    print(
        "PASS",
        opt.start,
        opt.stop,
        count,
        "seconds",
        round(time.perf_counter() - start),
    )


if __name__ == "__main__":
    main()
