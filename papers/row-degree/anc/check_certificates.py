"""Check the certificates of "Row Degree and the Set of Norms of Idempotent Schur Multipliers".

Standard library only; all arithmetic is exact. Run: python3 check_certificates.py
The notation is that of the paper.
"""
import json
from fractions import Fraction as F
from math import comb
from pathlib import Path

DATA = json.loads(Path(__file__).with_name("certificates.json").read_text())


def check_test_matrix(c):
    """Lemma 3.3: if the rows of T^t T have absolute sums at most H, then
    ||A||^2 >= ||(A o T) xi||^2 / (H ||xi||^2)."""
    A, T, x, H = c["mask"], c["T"], c["xi"], c["H"]
    R, C = range(len(T)), range(len(x))
    for j in C:
        assert sum(abs(sum(T[i][j]*T[i][k] for i in R)) for k in C) <= H
    out = sum(sum(T[i][j]*x[j] for j in C if A[i][j])**2 for i in R)
    value = F(out, H*sum(t*t for t in x))
    assert value > F(c["norm_sq_above"])
    return value


def check_factorization(c):
    """The two costs of an (a,b)-factorization, after the correction that makes it exact."""
    a, b, n, U, eta = c["a"], c["b"], c["n"], F(c["U"]), F(c["eta"])
    u = [[F(t, c["scale"]) for t in r] for r in c["u"]]
    v = [[F(t, c["scale"]) for t in r] for r in c["v"]]
    g = [F(1, b-1) if i % 2 == 0 else F(1, a-1) for i in range(n+1)]
    g1 = [F(1, a-1) if i % 2 == 0 else F(1, b-1) for i in range(n+1)]
    w, w1 = [F(1)], [F(1)]
    for i in range(n):
        w.append(w[-1]*g[i]); w1.append(w1[-1]*g1[i])
    h = [[w[i] if j == i+1 else w1[j] if i == j+1 else F(0) for j in range(n+1)] for i in range(n+1)]
    dot = lambda x, y: sum(s*t for s, t in zip(x, y))
    tail = w[n] + w1[n]
    row = sum((1-g[i])*(dot(u[i], u[i]) + eta**2) for i in range(n+1)) + tail
    col = sum((1-g1[j])*(dot(v[j], v[j]) + sum((h[i][j]-dot(u[i], v[j]))**2 for i in range(n+1))/eta**2)
              for j in range(n+1)) + tail
    assert row <= U and col <= U
    return max(row, col)


def check_walk_bound(c):
    """The lower bound from closed walks in the (a,b)-biregular tree."""
    a, b, J = c["a"], c["b"], c["J"]
    level, W = [1], [1]
    for step in range(2*J+2):
        at = lambda k: level[k] if 0 <= k < len(level) else 0
        deg = lambda k: a if k == 0 else (a-1 if k % 2 == 0 else b-1)
        level = [at(k-1) + deg(k)*at(k+1) for k in range(len(level)+1)]
        if step % 2:
            W.append(level[0])
    mu = [F(W[j], (a*b)**j) for j in range(J+2)]
    q = [sum((-1)**i*comb(k, i)*mu[i] for i in range(k+1)) for k in range(J+2)]
    value = b*sum(F(comb(2*k, k), 4**k)*(q[k]-q[k+1]) for k in range(J+1))
    assert value > F(c["bound"])
    return value


if __name__ == "__main__":
    for c in DATA["test_matrices"]:
        print(f"{c['name']}: norm > {float(check_test_matrix(c))**.5:.6f}")
    for c in DATA["factorizations"]:
        print(f"({c['a']},{c['b']}), n = {c['n']}: cost {float(check_factorization(c)):.7f} <= {float(F(c['U']))}")
    for c in DATA["walk_bounds"]:
        print(f"({c['a']},{c['b']}), J = {c['J']}: bound {float(check_walk_bound(c)):.6f} > {float(F(c['bound']))}")
    print("All certificates pass.")
