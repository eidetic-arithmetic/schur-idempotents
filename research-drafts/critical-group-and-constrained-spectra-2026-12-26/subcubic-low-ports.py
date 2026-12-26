"""Verify the failed comparison at the zero atom in subcubic-low-ports.tex."""
import json
from pathlib import Path

import interval3
import interval7 as proof
import numpy as np

HERE = Path(__file__).resolve().parent
S, G = proof.S, proof.G


def check_upper(A, level, data):
    r, c, v, p, bound = data
    m, n = A.shape
    proof.check(len(r) == len(v) == m and len(c) == len(p) == n and v[0] == S,
                'upper dimensions')
    proof.check(min(r+c) >= 0, 'nonnegative dual charges')
    v = proof.Mat(m, 1, v)
    W = proof.diag(r)*S-v*v.transpose()
    proof.positive(W, S*S)
    M = proof.Mat(A.tolist())
    H = M.transpose()*W*M
    P = proof.Mat(p)*(S*G**2)
    C = proof.diag(c)*(S*G**2)
    joint = proof.Mat([a+b for a, b in zip(H.tolist()+P.transpose().tolist(),
                                          P.tolist()+C.tolist(), strict=True)])
    proof.positive(joint, S*S*G*G)
    objective = level*sum(r+c)-2*S*sum(p[i][i] for i in range(n))
    proof.check(objective <= S*bound, 'dual upper bound')
    return bound


def check_lower(B, level, data):
    xd, yd, bound = data
    m, n = B.shape
    X = proof.symmetric(xd, m, level)
    Y = proof.symmetric(yd, n, level)
    full = proof.Mat(np.block([[X, B*G], [B.T*G, Y]]).tolist())
    proof.positive(full, G)
    shifted = proof.Mat(X.tolist())*S
    shifted[0, 0] -= bound*G
    proof.positive(shifted, S*G)
    return bound


if __name__ == '__main__':
    data = json.loads((HERE/'subcubic-low-ports.json').read_text())
    A, (B,) = interval3.tails(gaps=((3, 5, 3),))
    level = data['price']
    proof.check(level == 1292699000000, 'comparison price')
    upper = check_upper(A, level, data['upper'])
    lower = check_lower(B, level, data['lower'])
    proof.check(upper == 1106155904385 and lower == 1106255904385 and upper < lower,
                'strict reverse comparison')
    print('At the zero atom the upper bound is', upper, 'and lower bound', lower,
          'in units of 1/', S)
