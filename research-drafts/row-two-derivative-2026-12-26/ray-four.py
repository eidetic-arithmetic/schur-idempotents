"""Verify the finite quadratic inequalities in ray-four.tex using Arb."""

import sys
from itertools import product
from flint import arb, arb_mat, ctx

ctx.prec = 224
I = arb_mat


def check(p):
    if not p:
        raise ArithmeticError("four transitions")


def get(A, j, k):
    return I([[A[a, b] for b in k] for a in j])


def sym(A):
    return (A + A.transpose()) / 2


def red(A, j, k):
    P = get(A, k, j)
    return sym(get(A, k, k) - P * get(A, j, j).solve(P.transpose()))


def positive(A):
    for j in range(A.nrows()):
        p = A[j, j]
        check(p > 0)
        for i in range(j + 1, A.nrows()):
            w = A[i, j] / p
            for k in range(j + 1, i + 1):
                A[i, k] -= w * A[k, j]


def readbox(f):
    M = I(27, 27)
    X = I(27, 27)
    E = I(27, 27)
    for i in range(27):
        for j in range(i + 1):
            m, x, p, e = map(arb, next(f).split())
            check(e >= 0)
            M[i, j] = M[j, i] = m
            X[i, j] = X[j, i] = x
            E[i, j] = E[j, i] = abs(p) + e + arb("1e-8")
    for i in range(27):
        check(sum(E[i, j] for j in range(27)) < arb(".00003"))
        M[i, i] -= arb(".00003")
    return M, X


def case(M, X, mark):
    c = [3 * i + j for i in range(4) for j in range(2)]
    z = [3 * i + 2 for i, b in enumerate(mark) if b]
    ids = c + z
    left = ids + ([14] if z else [])
    trial = [15 + i for i in ids]
    cols = left + trial
    J = red(M, [12, 13], cols)
    u = list(range(len(left)))
    y = list(range(len(left), len(cols)))
    mult = -get(J, y, y).solve(get(J, y, u))
    Y = I(27, len(left) + 2)
    for j, i in enumerate(left + [12, 13]):
        Y[i, j] = 1
    for j, i in enumerate(trial):
        for k in u:
            Y[i, k] = mult[j, k].mid()
    count = 0
    for A in [M - X, M + X]:
        G = sym(Y.transpose() * A * Y)
        free = list(range(8)) + [len(left), len(left) + 1]
        marked = list(range(8, 8 + len(z)))
        positive(get(G, free + marked, free + marked))
        if not z:
            continue
        C = red(G, free, marked + [len(ids)])
        for mask in product([0, 1], repeat=len(z)):
            face = [j for j, x in enumerate(mask) if x]
            v = C[len(z), len(z)]
            if face:
                b = get(C, face, [len(z)])
                p = get(C, face, face).solve(-b)
                if any(p[j, 0] < 0 for j in range(len(face))):
                    count += 1
                    continue
                v += (b.transpose() * p)[0, 0]
            check(v > 0)
    return count


def proof(f):
    for i in range(12):
        M, X = readbox(f)
        count = 0
        for m in product([0, 1], repeat=4):
            count += case(M, X, m)
        print("box", i + 1, "skipped faces", count, flush=True)
    check(next(f, None) is None)
    print("PASS")


if __name__ == "__main__":
    with open(sys.argv[1]) as file:
        proof(iter(file))
