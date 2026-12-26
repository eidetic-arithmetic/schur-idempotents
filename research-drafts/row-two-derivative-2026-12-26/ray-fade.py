"""One-sided exponentially weighted linearization for ray-fade.md.

Run with python-flint and NumPy. The two finite preconditioners can be
proposed in floating point. All extra inequalities below use Arb.
"""

from pathlib import Path
from runpy import run_path

from flint import arb, arb_poly
import numpy as np

here = Path(__file__).resolve().parent
depth = run_path(str(here / "ray-depth.py"))
linear = run_path(str(here / "ray-linear.py"))
check = linear["check"]
rate = arb(84) / 100
n = 236
P = list(map(arb, [".00055", ".000065", ".0008"]))
denom = [P[0], P[1], P[2] * arb(".228")]


def price_kernel():
    # Same quadrature as ray-linear.py, with a longer retained interval.
    jac = linear["jacobian"]
    jac.__globals__["N"] = n
    check(jac.__globals__["M"] == 420)
    J = jac()
    q = linear["critical"]()
    d = 2 * q / (1 + q)
    for row in J:
        row[1] *= d
        row[0] += row[1] * arb(".5")
    return J


def matrix(A):
    return [
        [arb_poly([arb(float(x)) for x in A[:, i, j]]) for j in range(3)]
        for i in range(3)
    ]


def mul(A, B):
    return [
        [sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)
    ]


def rows(A, m, v, r=rate):
    return [
        sum(
            sum(abs(row[j][k + m]) * r ** min(0, k) for k in range(-m, m + 1)) * v[j]
            for j in range(3)
        )
        for row in A
    ]


def linear_bounds(W, S):
    a, b = len(W) // 2, len(S) // 2
    check((a, b) == (60, 28))
    W, S = matrix(W), matrix(S)
    line = arb_poly([0] * a + [1])
    check(len(W[0][2]) == len(W[1][2]) == len(W[2][2] - line) == 0)
    check(all(len(S[j][j] - arb_poly([0] * b + [1])) == 0 for j in range(3)))
    check(len(S[1][0]) == len(S[2][0]) == len(S[0][1]) == len(S[2][1]) == 0)
    sp = rows(S, b, P)
    check(sp[0] < arb(".00523") and sp[1] < arb(".00060"))
    v = rows(W, a, [1, 1, 1])
    check(v[0] < 74 and v[1] < 10 and v[2] < 174)
    u = rows(W, a, [1, 1, 1], arb(".778"))
    check(u[0] < 80 and u[1] < 28 and u[2] < 550)
    J = price_kernel()
    C = mul(mul(W, J), S)
    m = n + a + b
    check(C[2][2][m] > arb(".228"))
    for i in (0, 1):
        C[i][i][m] -= 1
    C[2][2] = arb_poly(
        [x.min(arb(0)) if k != m else arb(0) for k, x in enumerate(C[2][2].coeffs())]
    )
    err = rows(C, m, P)
    q = arb(".769")
    r = q / rate
    omitted = 110 * r ** (n + 1) / (1 - r) + arb("1e-30")
    charge = omitted * arb(".00523") * 174
    check(charge < arb("1e-6"))
    print("W, S, residual, omitted contribution", v, sp, err, charge, flush=True)
    for j in range(3):
        check(err[j] + charge < denom[j] * arb(".07"))


def quadratic():
    q = arb(".778")
    s = lambda x: (1 + x) / (1 - x) ** 3
    h = arb(".0055") ** 2
    z = arb(".0008") ** 2
    a = arb(".769") / rate
    # Resolvent energy estimates. Decimal constants in this calculation
    # are exact rationals or enclosing balls.
    factor = (
        3 * arb(".89") * arb("2.6") * arb("5.3")
        + 3 * arb("1.5") * arb("2.85")
        + arb("1.01") * arb("1.5") * arb("5.3")
    ) * h
    common = 201 * z * arb("1.5") * arb("5.3") / (1 - a)
    right = (
        (3 * arb(".89") + arb("1.01")) * h * 40 * s(q)
        + 201 * z * 40 / (1 - q)
        + 3 * h * 4 * s(q.sqrt())
    )
    center = 3 * h * 120 + 201 * z * arb("5.3")
    v = common + center + right
    left = factor * s(a) + v
    other = factor * arb("7.25") ** 2 / (1 - a) + v
    print("two factors", left, other)
    check(left * other < 16)
    for j, v in enumerate([74, 10, 174]):
        check(arb(".07") + v * 36 * arb("1.5e-8") / denom[j] < arb(".65"))
    check(arb("4e6") * 101 * q**92 < arb(".3"))
    check(arb(".0002") * arb("1.5e-8") * rate**90 < arb("1e-18"))


if __name__ == "__main__":
    quadratic()
    np.seterr(over="raise", invalid="raise", divide="raise", under="ignore")
    check(np.finfo(float).eps == 2**-52)
    linear_bounds(*depth["bounds"]())
    print("PASS")
