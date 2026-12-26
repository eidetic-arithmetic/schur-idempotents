"""Exercise the finite weighted inequality independently on Markov matrices."""

import numpy as np

rng = np.random.default_rng(77141)


def chain(a, b):
    diag = np.r_[1., np.cumprod(a / b)]
    r = np.sqrt(a * b)
    cov = np.eye(len(diag))
    for i in range(len(diag)):
        cov[i, i+1:] = cov[i+1:, i] = np.cumprod(r[i:])
    root = np.sqrt(diag)
    return root[:, None] * cov * root


def test(q, n):
    a, b = rng.uniform(.08, .999, (2, n-1))
    ratio = q ** rng.uniform(-1, 1, n-1)
    v = q * rng.choice([1., .999, .6, .1], n-1)
    A, B = np.sqrt(v * ratio), np.sqrt(v / ratio)
    g, g0 = chain(a, b), chain(A, B)
    basis = np.eye(n)
    rows = np.empty((2*n-1, n))
    rows[::2] = basis
    rows[1::2] = basis[:-1] - basis[1:]
    H = (rows @ g @ rows.T) * (rows @ g0 @ rows.T)
    D = q ** (-np.arange(2*n-1)/2)
    c = (1-np.sqrt(q))*(q+1/q)/(np.sqrt(q)*(1+np.sqrt(q)))
    u = a*b
    coef = (1-c)*(1-u)*(1-q)/(4*(1-u*v))
    weights = (np.r_[coef, 0.] + np.r_[0., coef])*D[::2]/np.diag(H)[::2]
    gap = (D[:, None]+D[None, :])*H/2 - H[:, ::2] @ (weights[:, None]*H[::2])
    scale = np.sqrt(np.diag(H)*D)
    return np.linalg.eigvalsh(gap / np.outer(scale, scale))[0]


if __name__ == "__main__":
    mins = [test(q, n) for q in (.41, .5, .7, .768, .89, .999)
            for n in (2, 3, 6, 12) for _ in range(40)]
    assert min(mins) > 0
    print(len(mins), "positive gaps, smallest scaled eigenvalue", min(mins))
