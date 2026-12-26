"""Finite bounds for sided-fans.tex. Requires NumPy and python-flint."""
import numpy as np
from flint import arb, ctx, fmpz_mat, fmpq as Q


def check(ok):
    if not ok:
        raise ArithmeticError("certificate failure")


COUNT = 128
DEN = 2 ** 30
ROOT = 10 ** 10


def rounded(A):
    return fmpz_mat(np.rint(DEN * A).astype(np.int64).tolist())


def bounds(length, amplitudes):
    x = [ROOT] + amplitudes
    d = len(x)
    check(d == 1 + length or d == 1 + 2 * length)
    X = np.array(x, float) / ROOT
    A = np.zeros((d, d), dtype=np.int64)
    for i in range(length):
        A[i, i + 1] = 1
        if d == 1 + 2 * length:
            A[i + 1, length + i + 1] = 1
    A = fmpz_mat((A + A.T).tolist()) * (DEN * DEN)
    bills = [0] * d
    polar_sum = 0
    # One unit in DEN^2 for the error in twice the cosine.
    for j in range(COUNT):
        r = 2 * (2 * j * arb.pi() / COUNT).cos() * DEN ** 2
        z = (r + Q(1, 2)).mid().floor().unique_fmpz()
        check(abs(r - z) < 1)
        A[0, 0] = z
        H = np.array(A.tolist(), float) * X[:, None] * X / DEN ** 2
        U, s, V = np.linalg.svd(H, full_matrices=False)
        L = rounded((U * np.sqrt(s)) / X[:, None])
        R = rounded((V.T * np.sqrt(s)) / X[:, None])
        E = A - L * R.transpose()
        for i in range(d):
            bills[i] += int(i == 0) + max(
                sum(L[i, k] ** 2 + abs(E[i, k]) for k in range(d)),
                sum(R[i, k] ** 2 + abs(E[k, i]) for k in range(d)))
        W = rounded(U @ V)
        P = W * W.transpose()
        for i in range(d):
            check(sum(abs(P[i, k]) for k in range(d)) * 10 ** 6
                  <= DEN ** 2 * 1000001)
        polar_sum += sum(x[i] * x[k] * W[i, k] * A[i, k]
                         for i in range(d) for k in range(d))
        polar_sum -= x[0] ** 2 * abs(W[0, 0])
    c = Q(99969, 100000)
    check((arb.pi() / COUNT).cos() > arb(c))
    lower = c * Q(polar_sum * 1000000,
                  DEN ** 3 * COUNT * 1000001 * sum(a * a for a in x))
    upper = Q(max(bills), DEN ** 2 * COUNT) / c
    print(d, "vertices per cell, millionths between",
          (lower * 10 ** 6).floor(), (upper * 10 ** 6).ceil())
    return lower, upper


def main():
    ctx.prec = 120
    check(bounds(1, [4587870593])[1] < Q(1345, 1000))
    check(bounds(3, [5551959965, 3319747326, 1551639464])[1]
          < Q(1373, 1000))
    check(bounds(6, [5653946247, 3570349265, 2095767584, 1287307911,
                     717146326, 376374306])[0] > Q(1374, 1000))
    l, u = bounds(16, [
        6353776627, 4291746380, 2860316860, 1903888687, 1270011440,
        846989885, 564765524, 376529676, 250955886, 167143882,
        111146361, 73644483, 48395602, 31193575, 19193732, 10553151,
        2595503662, 1874891327, 1241785299, 827585214, 552100335,
        368182756, 245502095, 163681234, 109099589, 72673194,
        48340685, 32054133, 21102679, 13632549, 8289513, 5918712])
    check(l > Q(13976, 10000))
    check(u < Q(13986, 10000))
    b, a = Q(104, 100), Q(10004, 10000)
    p, q = Q(0), Q(1)
    for j in range(15):
        p, q = q, 2 * b * q - p
    check(2 * (a - 1) * (b * b - 1) * q * q > 1)


if __name__ == "__main__":
    main()
