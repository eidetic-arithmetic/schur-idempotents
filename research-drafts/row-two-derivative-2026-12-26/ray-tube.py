"""Verify the translated ray tube of ray-tube.md with binary64 NumPy.

Use the ordinary dense matrix product. The proposed Laurent polynomials
use numerical FFTs. Their errors are bounded afterwards in coefficient norm.
All other roundoff allowances and the two truncations are in ray-tube.md.
Run with leancap-run env OPENBLAS_NUM_THREADS=1 python3 ray-tube.py.
"""

from decimal import Decimal as Dec, getcontext
import numpy as np

getcontext().prec = 64
ar = np.arange
critical = Dec("0.76806244862598497233994275942600164688342424468611")
q = float(critical)
d = float(2 * critical / (1 + critical))
PI = Dec("3.14159265358979323846264338327950288419716939937510582")


def qp(k):
    return float(critical ** int(k))


def fq(h=Dec(1) / 8, M=352):
    y = [(h * k).exp() for k in range(-M, M + 1)]
    s = np.array([float(v) for v in y])
    m = np.array([float(v * 2 * h / PI) for v in y])
    return s, m


def bare(j, N, s):
    x = s * s
    if j > 0:
        r = x * 0
        for k in range(N + 192, N, -1):
            b = q * r + x * qp(1 - 2 * k)
            r = d * b / (d + b)
    else:
        r = x * 0 + d * (1 - q) / q
        for k in range(N + 192, N, -1):
            b = r / q + x * qp(2 * k - 1)
            r = (d / q) * b / (d / q + b)
    return r


def parent(k, base, x):
    """Bare coefficients and derivatives of one series connection."""
    u = abs(k)
    if k < 0:
        a = d / q
        c = 1 / q
        r = x * qp(2 * u - 1)
    else:
        a = d
        c = q
        r = x * qp(1 - 2 * u)
    b = c * base + r
    h = a + b
    f = a / h
    g = b / h
    return a, c, r, b, f, g, h


def trace(N, s):
    x = s * s
    L = [None] * N
    R = L.copy()
    left = bare(-1, N, s)
    right = bare(1, N, s)
    for j in range(N, 0, -1):
        L[j - 1] = left
        R[j - 1] = right
        a, c, r, b, u, v, h = parent(-j, left, x)
        left = a * v
        a, c, r, b, u, v, h = parent(j, right, x)
        right = a * v
    return L, R, left + x, b


def stepforms(N, k):
    """The local linear forms A, B, C and E, in raw coordinates."""
    n = 3 * (2 * N + 1)
    A = np.zeros(n)
    B = A.copy()
    C = A.copy()
    E = A.copy()
    j = k - (k > 0)
    A[3 * (N + j)] = -0.5 if k < 0 else 0.5
    A[3 * (N + j) + 1] = 1
    B[3 * (N + j)] = -1 if k < 0 else 1
    C[3 * (N + min(k, 0)) : 3 * (N + max(k, 0)) : 3] = 2 if k < 0 else -2
    C += B
    E[3 * (N + k) + 2] = 1
    return A, B, C, E


def sp(a):
    return np.sum(abs(a), axis=-1)


def col(a):
    return a[..., None]


class Hessian:
    """Accumulate the linear and quadratic kernels using reverse sensitivities."""

    def __init__(self, N=118, M=352, h=Dec(1) / 8, keep=52):
        self.N = N
        self.keep = keep
        self.s, self.m = fq(h, M)
        self.x = self.s**2
        self.L, self.R, self.l, self.r = trace(N, self.s)
        n = 3 * (2 * N + 1)
        self.J = np.zeros((3, n))
        self.H = np.zeros((3, n, n))
        self.terr = np.zeros(3)
        self.Jabs = np.zeros(3)
        self.Habs = np.zeros(3)
        self.P = np.arange(3 * (N - keep), 3 * (N + keep + 1))

    def rank(self, fac, A, rad):
        # fac is nonnegative. Drop rank terms beyond 'keep', paying the full error.
        idx = self.P
        av = A[:, idx]
        va = sp(av)
        v = sp(A)
        r = np.maximum(v - va, 0)
        self.terr += fac @ (r * (v + va))
        self.Habs += fac @ (rad * rad)
        sl = slice(idx[0], idx[-1] + 1)
        for j in range(3):
            self.H[j, sl, sl] -= (av.T * fac[j]) @ av

    def direct(self, fac, A, rad, Y=None, T=None):
        if Y is None:
            w = fac.sum(1)
            self.H += w[:, None, None] * np.outer(A, A)
            self.Habs += w * rad * rad
        else:
            w = fac @ Y
            P = w[:, :, None] * A
            self.H += 0.5 * (P + P.transpose(0, 2, 1))
            self.Habs += (fac @ T) * rad

    def price(self, fac, A, rad):
        self.J += fac @ A
        self.Jabs += fac @ rad

    def run(self):
        # The three outputs have weights (s^2 g^2, a^2, g^2) for changes
        # of their denominators. P selects the two g outputs and Q selects a.
        N = self.N
        g = 1 / (self.l + d * self.r / (d + self.r))
        a = 1 / (d + self.l * self.r / (self.l + self.r))
        gfac = g * g * self.m
        afac = a * a * self.m
        fac = np.stack([self.x * gfac, afac, gfac])
        ug = d / (d + self.r)
        vg = self.r / (d + self.r)
        ua = self.l / (self.l + self.r)
        va = self.r / (self.l + self.r)
        F = np.ones_like(fac)
        F[1] = 0
        P = fac * F
        Q = fac * (1 - F)
        AD = stepforms(N, 1)[0]
        EZ = np.zeros_like(AD)
        EZ[3 * N + 2] = 1
        self.direct(0.5 * d * Q, AD, 1.5)
        Yleft, Yright = None, None
        for sign, bases in [(-1, self.L), (1, self.R)]:
            if sign < 0:
                adj = P + Q * va**2
            else:
                adj = P * ug**2 + Q * ua**2
            # Move the three sensitivities from the output towards the boundary.
            maps = []
            for j, base in enumerate(bases):
                k = (j + 1) * sign
                a0, c, r, b, u, v, t = parent(k, base, self.x)
                maps.append((k, a0, c, r, b, u, v, t, base, adj))
                adj = adj * c if k == 1 else adj * u * u * c
            # Return with the linear response. T bounds its absolute coefficient sum.
            Y = np.zeros((len(g), len(AD)))
            T = g * 0
            for k, a0, c, r, b, u, v, t, base, adj in maps[::-1]:
                A, B, C, E = stepforms(N, k)
                Y += E
                T += 1
                P1 = c * (Y + col(base) * B) + col(r) * C
                T1 = c * (T + base) + r * sp(C)
                beta = adj if k == 1 else adj * u * u
                self.direct(0.5 * beta * c * base, B, 1.0)
                self.direct(0.5 * beta * r, C, sp(C))
                self.direct(beta * c, B, 1.0, Y, T)
                if k == 1:
                    Yright = P1
                    Tright = T1
                self.direct(
                    0.5 * P * vg * vg * a0 if k == 1 else 0.5 * adj * v * v * a0, A, 1.5
                )
                UY = col(v * a0) * A - col(u) * P1
                UT = v * a0 * 1.5 + u * T1
                # Edge k=1 is used differently for the column and edge tests.
                if k == 1:
                    self.rank(P / t, UY, UT)
                    break
                self.rank(adj / t, UY, UT)
                Y = col(v * v * a0) * A + col(u * u) * P1
                T = v * v * a0 * 1.5 + u * u * T1
            if sign < 0:
                Yleft = Y + EZ
                Tleft = T + 1
        YR = Yright
        TR = Tright
        YL = Yleft
        TL = Tleft
        Yg = YL + col(vg * vg * d) * AD + col(ug * ug) * YR
        Tg = TL + vg * vg * d * 1.5 + ug * ug * TR
        Ya = d * AD + col(va * va) * YL + col(ua * ua) * YR
        Ta = d * 1.5 + va * va * TL + ua * ua * TR
        self.price(P, Yg, Tg)
        self.price(Q, Ya, Ta)
        self.rank(P * g, Yg, Tg)
        self.rank(Q * a, Ya, Ta)
        self.rank(Q / (self.l + self.r), col(va) * YL - col(ua) * YR, va * TL + ua * TR)
        n = 2 * N + 1
        self.J = self.J.reshape(3, n, 3).transpose(1, 0, 2)
        self.H = self.H.reshape(3, n, 3, n, 3).transpose(1, 3, 0, 2, 4)
        return self


# Each remainder state contains the bare value, linear coefficients,
# their error radius, lower and upper bounds, and the three estimates
# for the tails of orders 1, 2 and 3.
eps = 2e-9
up = 1 + eps
dn = 1 - eps


def absv(v, e):
    # First two coordinates are D_t,V_t shifts, then z columns 0,...,3k-1.
    if v is None:
        return e
    pos = v[..., 4::3]
    s = np.sum(abs(v), axis=-1)
    return up * (e + s - 0.5 * (np.sum(abs(pos), axis=-1) - abs(np.sum(pos, axis=-1))))


def es(k):
    # Positive upper bound on exp(k).
    if not 0 <= k <= 8:
        raise ArithmeticError("exponent bound")
    y = 1 / (1 - k / 262144)
    for _ in range(18):
        y = y * y
    return y * up


def expo(w, A):
    x, e = A
    a = absv(x, e)
    b = es(a)
    if x is None:
        y = None
        u = w * e
    else:
        y = w * x
        u = w * e + eps * w * a
    return (
        w,
        y,
        u * up,
        w / b * dn,
        w * b * up,
        w * b * a * up,
        0.5 * w * b * a * a * up,
        w * b * a * a * a * (up / 6),
    )


def beta(F, B, E, C, c, r):
    f, y, p, lo, hi, t, l, h = F
    X, u = B
    Z, v = E
    Y, w = C
    b = absv(X, u)
    e = absv(Z, v)
    a = absv(Y, w)
    eb = es(b)
    ea = es(a)
    if y is None:
        yn = Z
        qn = p + v
    else:
        yn = y + Z
        qn = p + v + eps * (absv(y, p) + e)
    m = absv(yn, qn)
    if X is None:
        x = None
    else:
        x = col(c * f) * X + c * yn + col(r) * Y
    flin = c * (qn + f * u) + r * w + eps * (c * (m + f * b) + r * a)
    fl = c * (f * b * eb + t + e + eb * b * (t + e)) + r * a * ea
    fc = c * eb * (l + b * m + 0.5 * f * b * b) + r * ea * 0.5 * a * a
    fr = c * (h + eb * b * (l + 0.5 * b * m + f * b * b / 6)) + r * ea * a * a * a / 6
    return (
        c * f + r,
        x,
        flin * up,
        (c * lo / eb + r / ea) * dn,
        (c * eb * (hi + e) + r * ea) * up,
        fl * up,
        fc * up,
        fr * up,
    )


def series(W, F):
    a, x, e, al, ah, at, ac, ar = W
    b, y, p, bl, bh, bt, bc, br = F
    H = a + b
    u = a / H
    v = b / H
    if x is None:
        yn = None
        z = None
    else:
        lx = x if np.ndim(v) == 0 else col(v) * x
        ly = y if np.ndim(u) == 0 else col(u) * y
        z = lx - ly
        yn = col(v) * lx + col(u) * ly
    lin = absv(z, v * e + u * p + eps * (v * (at + ac) + u * (bt + bc)))
    err = v * v * e + u * u * p + eps * (v * v * (at + ac) + u * u * (bt + bc))
    mn = (al + bl) * dn
    t = up * (v * bh / (al + bh) * at + u * ah / (ah + bl) * bt)
    z2 = (v * ac + u * bc) * up
    za = np.minimum(v * at + u * bt, lin + z2) * up
    c = up * (v * v * ac + u * u * bc + za * za / mn)
    r = up * (
        v * v * ar + u * u * br + ((za + lin) * z2 + lin * lin / H * (at + bt)) / mn
    )
    return (
        a * v,
        yn,
        err * up,
        dn * (al * bl / (al + bl)),
        up * (ah * bh / (ah + bh)),
        t,
        c,
        r,
    )


def add(X, Y):
    a, x, e, al, ah, at, ac, ar = X
    b, y, p, bl, bh, bt, bc, br = Y
    z = y if x is None else x if y is None else x + y
    return (
        a + b,
        z,
        (e + p + eps * (at + ac + bt + bc)) * up,
        (al + bl) * dn,
        (ah + bh) * up,
        (at + bt) * up,
        (ac + bc) * up,
        (ar + br) * up,
    )


def inv3(H):
    a, x, e, al, ah, at, ac, ar = H
    lin = absv(x, e)
    b = np.minimum(lin + ac, at)
    return up * (ar + ((b + lin) * ac + lin * lin * at / a) / al) / (a * a)


def constant(x):
    return x, None, 0.0, x * dn, x * up, 0.0, 0.0, 0.0


class Cubic:
    """Bound the cubic remainders at one site.

    The arrays give linear forms of all raw coordinates on a common box.
    Inward steps close to the center keep the forms, more distant steps
    retain only their bounds. A negative focus accepts a tail envelope.
    """

    def branch(self, i, sign, kfocus):
        N = self.N
        right = sign > 0
        F = constant(self.r if right else self.l)
        j = np.maximum(0, (i + ar(1, N + 1) - 1 if right else i - ar(1, N + 1)))
        k = j + 1 if right else j
        if kfocus < 0:
            aa = self.tail[j, 1] + 0.5 * self.tail[j, 0]
            bb = self.tail[j, 0]
            ee = self.tail[k, 2]
            cc = 2 * np.cumsum(bb) - bb
        else:
            X = self.first[j]
            p = self.re[j]
            Z = self.first[k, 2]
            pe = self.re[k, 2]
            A = X[:, 1] + 0.5 * sign * X[:, 0]
            B = sign * X[:, 0]
            C = B - 2 * np.cumsum(B, axis=0)
            minit = up * (p + eps * sp(X))
            pa = up * (minit[:, 1] + 0.5 * minit[:, 0])
            pb = up * minit[:, 0]
            pc = up * (2 * np.cumsum(pb) - pb)
            aa = absv(A, pa)
            bb = absv(B, pb)
            ee = absv(Z, pe)
            cc = absv(C, pc)
        for d0 in range(N - 1, -1, -1):
            if d0 < kfocus:
                Ar = A[d0], pa[d0]
                Br = B[d0], pb[d0]
                Cr = C[d0], pc[d0]
                Er = Z[d0], pe[d0]
            else:
                Ar = None, aa[d0] * up
                Br = None, bb[d0] * up
                Cr = None, cc[d0] * up
                Er = None, ee[d0] * up
            w = d if right else d / q
            c = q if right else 1 / q
            r = self.x * qp((-2 * d0 - 1) * sign)
            W = expo(w, Ar)
            P = beta(F, Br, Er, Cr, c, r)
            F = series(W, P)
        return F, W, P

    def site(self, i, kfocus=18):
        L, _, _ = self.branch(i, -1, kfocus)
        R, W, P = self.branch(i, 1, kfocus)
        if kfocus < 0:
            E = self.tail[i, 2]
            z = None
            p = E
        else:
            z = self.first[i, 2]
            p = self.re[i, 2]
            E = absv(z, p)
        l = add(L, (self.x, z, p, self.x * dn, (self.x + E) * up, E, 0.0, 0.0))
        g = inv3(add(l, R))
        a = inv3(add(W, series(l, P)))
        return up * np.array([g @ (self.m * self.x), a @ self.m, g @ self.m])


def check(t):
    if not np.all(t):
        raise ArithmeticError("tube certificate")


def transition():
    def F(x):
        return (1 - x) * sum(x**j / (1 - x ** (2 * j + 1)) for j in range(300)) / 2

    check(F(critical - Dec("1e-24")) < 1 - Dec("1e-25"))
    check(F(critical + Dec("1e-24")) > 1 + Dec("1e-25"))
    x = Dec(".7631")

    def sigma(n):
        return sum(i for i in range(1, n + 1) if n % i == 0)

    sig = sum(sigma(2 * j + 1) * x**j for j in range(150))
    check(2 * (1 + x) / (1 - x) ** 2 > (sig + Dec("1e-10")) * Dec("1.275164") ** 2)
    check(critical * (-Dec(".0065")).exp() < x - Dec("1e-6"))
    check(critical * (-Dec(".0065")).exp() > Dec(".763"))
    for a in range(7630, 7690):
        l = Dec(a) / 10000
        u = Dec(a + 1) / 10000
        lower = Dec(0)
        for j in range(1, 61):
            r = 2 * j + 1
            b = l**j / (1 - l**r)
            lower += (1 - u) * b * (j + r * l**r / (1 - l**r)) - u * u**j / (1 - u**r)
        check(lower * Dec("1.275") / 2 > Dec("1.14"))
    print("transition bounds passed", flush=True)


def prod(A, B):
    return np.stack(
        [
            [
                sum(np.convolve(A[:, i, k], B[:, k, j]) for k in range(3))
                for j in range(3)
            ]
            for i in range(3)
        ],
        axis=-1,
    ).transpose(1, 2, 0)


def precondition(J, K=60, B=28):
    # These are only proposals for dyadic polynomials.
    n = 600
    F = np.zeros((n, 3, 3))
    N = len(J) // 2
    F[ar(-N, N + 1)] = J
    f = np.fft.fft(F, axis=0)
    v = np.zeros_like(f)
    v[:, :2, :2] = np.linalg.inv(f[:, :2, :2])
    v[:, 2:, :2] = -f[:, 2:, :2] @ v[:, :2, :2]
    w = np.fft.ifft(v, axis=0).real[ar(-K, K + 1)]
    w[:, :, 2] = 0.0
    w[K, 2, 2] = 1.0
    t = np.zeros((2 * B + 1, 3, 3))
    t[B] = np.eye(3)
    t[:, :2, 2] = np.fft.ifft(-v[:, :2, :2] @ f[:, :2, 2:], axis=0).real[
        ar(-B, B + 1), :, 0
    ]
    return w, t


def stencil(T, n):
    # Impulses on [-n,n], padded for the support of T.
    b = len(T) // 2
    k = ar(-n - b, n + b + 1)[None, :] - ar(-n, n + 1)[:, None]
    v = T[np.clip(k + b, 0, 2 * b)]
    v[abs(k) > b] = 0
    return v.transpose(0, 2, 1, 3)


def hquadratic(A, W, R=52):
    """Shift both indices of H by the same lag before summation."""
    n = A.N
    a = len(W) + 2 * R
    z = slice(n - R, n + R + 1)
    y = A.H[z, z]
    drop = abs(A.H).sum((0, 1, 3, 4)) - abs(y).sum((0, 1, 3, 4))
    err = drop + A.terr + 3e-7 * A.Habs + 1e-9
    r = 2 * R + 1
    f = y.transpose(2, 0, 3, 1, 4).reshape(3, -1)
    z = np.zeros((3, 3 * a, 3 * a))
    for i, w in enumerate(W):
        p = slice(3 * i, 3 * (i + r))
        z[:, p, p] += (w @ f).reshape(3, 3 * r, 3 * r)
    return z, err


def qbound(z, T):
    """Substitute the trial variables and split the norm into five groups."""
    r = z.shape[1] // 3
    x = stencil(T, r // 2).reshape(3 * r, -1)
    # Last two columns are the common shifts of D and V.
    x = np.column_stack([x, np.tile(np.eye(3)[:, :2], (r, 1))])
    y = abs((x.T @ z) @ x)
    s = ar(y.shape[1])
    f = np.eye(5)[np.r_[s[:-2] % 3, 3, 4]]
    b = f.T @ y @ f
    b[:, 3:, 3:] = 0
    return b


class Line(Cubic):
    def __init__(self, T, radii, shift, N=118, M=352):
        self.N = N
        self.s, self.m = fq(M=M)
        self.x = self.s**2
        self.l = bare(-1, N, self.s)
        self.r = bare(1, N, self.s)
        b = len(T) // 2
        self.first = np.zeros((2 * N + 1, 3, 2 + 3 * (2 * N + 1 + 2 * b)))
        self.first[:, 0, 0] = shift
        self.first[:, 1, 1] = 0.068 * shift
        self.first[:, :, 2:] = (stencil(T, N) * radii).reshape(2 * N + 1, 3, -1)
        self.re = eps * sp(self.first)
        self.bounds = absv(self.first, self.re)

    def cubic(self, focus=18):
        return self.site(self.N, focus)


def linear(W, T, J):
    # Off-center nonnegative singleton coefficients only help the lower bound.
    A = prod(prod(W, J), T)
    m = len(A) // 2
    A[m] -= np.eye(3)
    diag = 1 + A[m, 2, 2]
    A[m, 2, 2] = 0
    A[:, 2, 2] = np.minimum(A[:, 2, 2], 0)
    e = abs(A).sum(0)
    return e, diag


def evaluate(A, W, T, lin, quad, err, radii, shift, zmax, base):
    obj = Line(T, radii, shift)
    r = obj.cubic() + base
    delta = obj.bounds.max() * up
    rem = r + (
        err * (delta * delta + shift * shift) + (1e-6 + 5e-8 * A.Jabs) * (delta + shift)
    )
    b = np.r_[radii, shift, 0.068 * shift]
    h = (quad @ b) @ b
    out = lin @ zmax + h + abs(W).sum(0) @ rem
    return out * up + 1e-6 * zmax.max() + 1e-3 * b.max() * b.max(), delta


def certify(A):
    W, T = precondition(A.J)
    lin, diag = linear(W, T, A.J)
    print("linear residuals", lin, "singleton diagonal", diag)
    check(abs(W).sum((0, 2)) < 86)
    check(abs(T).sum((0, 2)) < 7)
    check(abs(T).sum(0)[:2, 2] < np.array([5.84, 0.69]))
    check(abs(A.J).sum((0, 2)) < 11)
    check(abs(A.H).sum((0, 1, 3, 4)) < 300)
    check(diag > 0.2280001)
    Z, err = hquadratic(A, W)
    U = np.eye(3)[None, :, :]
    Q0 = qbound(Z, U)
    Q1 = qbound(Z, T)
    print("Taylor errors", err)
    a = np.array([0.005, 0.001, 0.0008])
    z = a + np.array([5.84, 0.69, 0]) * a[2]
    for hi, r1, r2, b3 in [
        (0.0002, 0.00055, 0.000065, 0.00012),
        (0.001, 0.00070, 0.00008, 0.00021),
        (0.003, 0.0012, 0.00013, 0.00085),
        (0.0065, 0.0027, 0.00025, 0.0033),
    ]:
        h = Line(U, np.zeros(3), hi).cubic()
        b, d0 = evaluate(A, W, U, lin, Q0, err, a, hi, z, h)
        x = np.array([r1, r2, a[2]])
        y, d1 = evaluate(A, W, T, lin, Q1, err, x, hi, x, h)
        print(
            "shift",
            hi,
            "raw",
            b,
            "transformed",
            y,
            "total deviations",
            d0,
            d1,
            flush=True,
        )
        check(d0 < 0.012)
        check(b[0] < r1 - 1e-7 and b[1] < r2 - 1e-7)
        check(y[2] < b3 - 1e-7)
    print("PASS")


if __name__ == "__main__":
    np.seterr(over="raise", invalid="raise", divide="raise", under="ignore")
    check(np.finfo(float).eps == 2.0 ** (-52))
    transition()
    A = Hessian().run()
    certify(A)
