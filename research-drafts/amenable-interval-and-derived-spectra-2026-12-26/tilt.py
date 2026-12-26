"""Simultaneous Gram bounds for a box of perturbations. See tilt.tex.

The SVD and linear solve produce integer proposals only. The signed
64-bit checks in bill() use the bit bounds given there. Python integers
and python-flint handle the larger products and all interval tests.
"""
from itertools import cycle, islice
import numpy as np
from flint import arb, arb_mat, fmpq as Q, fmpz_mat
from pivots import GRID, UNIT, BOX, ERR, check, cover
from subcubic import DEN, new_trial, size, structure, tangent_data


def plan(word, x):
    # Propose row vectors F and linear prices for one strip.
    a, b, A, target = structure(word)
    check(len(x) == len(a)+len(b))
    U, d, W = np.linalg.svd(x[a, None]*A*x[b], full_matrices=False)
    order = np.argsort(a+b)
    signs = np.r_[np.ones(len(a)), -np.ones(len(b))][order].astype(np.int64)
    Z = np.vstack([U, W.T])[order]
    F = Z*np.sqrt(d)[None, :]/x[:, None]
    H = Z[:, :, None]*Z[:, None, :]*signs[:, None, None]
    r = d[:, None]*d[None, :]
    c = -2/np.maximum(1.e-100, d[:, None]+d[None, :])
    J = (H*(c*r)).reshape(len(x), -1) @ H.reshape(len(x), -1).T
    return (J/x[:, None]**2, F, H*(c*np.sqrt(r)), signs, a, b, target)


def side(x):
    # The extra edge of weight 1/2 on a two-prong arm.
    h = x[1]/(2*x[0])
    v = np.array([h, .25/h])
    return (-v[:, None]*np.array([[1., -1.], [-1., 1.]]),
            np.sqrt(v)[:, None], np.array([[[-1.]], [[1.]]]),
            np.array([1, -1]), [0], [1], fmpz_mat([[DEN**2//2]]))


def bill(data, changes):
    """Upper constant and signed coefficients, all in units 2^-38."""
    _, base, H, signs, a, b, target = data
    n, m = base.shape
    check(1 <= m <= 192 and n <= 384 and DEN == 2**40)
    check(np.max(np.abs(base)) <= 3 and np.all(np.isfinite(base)))
    F = np.rint(base*DEN).astype(np.int64)
    check(np.max(np.abs(F)) <= 4*DEN)
    # Gram prices and all cross-color errors, including prescribed zeros.
    C = [sum(int(v)**2 for v in f) for f in F.tolist()]
    error = target-fmpz_mat(F[a].tolist())*fmpz_mat(F[b].tolist()).transpose()
    for i, row in zip(a, error.tolist(), strict=True):
        for j, val in zip(b, row, strict=True):
            u = abs(int(val))
            C[i] += u
            C[j] += u
    C = [(v+2**42-1) >> 42 for v in C]
    check(max(C) <= 8*2**38)
    C = np.array(C, dtype=np.int64)
    k = changes.shape[1]
    check(k <= 301)
    if not k or np.max(abs(changes-changes[:1])) < 1.e-10:
        return C, np.zeros((n, k), dtype=np.int64)

    # Integer symmetric perturbations K/2^32. These are free choices.
    G = (changes.T@H.reshape(n, -1)).reshape(k, m, m)
    G = .5*(G+G.transpose(0, 2, 1))
    check(np.max(np.abs(G)) <= 4)
    K = np.rint(G*(1 << 32)).astype(np.int64)
    check(np.array_equal(K, K.transpose(0, 2, 1)))
    check(np.max(np.sum(abs(K), axis=2)) <= 4*2**32)

    # Exact matrix products. Split F into high and low signed integers.
    # Each first product is at most 4 * 4 * 2^58 in absolute sum.
    # At scale 2^36, the true coordinates lie in [Y,Y+2].
    Y = ((K @ (F.T >> 14)) >> 22) + ((K @ (F.T % 2**14)) >> 36)
    Y = Y.transpose(0, 2, 1)
    check(np.max(np.sum(abs(Y), axis=2)) <= 16*2**36)
    # Each following dot product has absolute sum <= 16 * 4 * 2^56.
    Z = ((Y*(F >> 20)).sum(axis=2) >> 18)
    Z += ((Y*(F % 2**20)).sum(axis=2) >> 38)
    Z *= signs
    # Individual rounding cost <= 2 + 8 times the row's l1 norm.
    C += k*(2+((8*abs(F).sum(axis=1)+DEN-1) >> 40))
    # A componentwise upper bound in units 2^-26 for |sum_j u_j K_j F|.
    D = (abs(Y).sum(axis=0)+2*k+1023) >> 10
    check(np.max(D.sum(axis=1)) <= 32*2**26)
    C += ((D*D).sum(axis=1)+2**15-1) >> 15  # includes the half
    check(max(C) <= 16*2**38 and np.max(np.abs(Z)) <= 16*2**38)
    return C, Z.T


def blocks(first, repeat, D, J, N, certificate):
    check(3 not in repeat)
    d, k = size(first), size(repeat)
    end = d+(N-1)*k
    check(len(certificate) == end+k and
          all(type(v) is int and v > 0 for v in certificate))
    x = [1.]+[v/DEN for v in certificate[:end]]
    ratio = certificate[-1]/DEN
    base = [1.]+[v/DEN for v in certificate[end:-1]]
    x = np.array(x[:-1]+[x[-1]*ratio**i*y for i in range(D) for y in base]
                 +[x[-1]*ratio**D])
    parts = []

    def add(j, weight, word):
        r = 1+sum(map(size, word))
        parts.append((j, weight, plan(word, x[j:j+r])))

    add(0, 1 << (D-1), (first,)+(repeat,)*(D-1))
    i = 0
    for arm in first:
        if arm == 3:
            parts.append((i+2, 1 << D, side(x[i+2:i+4])))
        i += 1+abs(arm)
    for j in range(1, N+1):
        w = (1 << (D-1)) + int(j >= D)
        if J < D and j == J:
            w += 1 << (D-J-1)
        add(d+(j-1)*k, w, (repeat,)*D)
    return parts, end, len(x), k


def prices(first, repeat, D, J, N, V, certificate):
    """Return one affine price per vertex through the end of the last strip."""
    parts, end, count, k = blocks(first, repeat, D, J, N, certificate)
    n = V.nrows()
    U = np.array(V.tolist(), dtype=float)
    active = np.flatnonzero(abs(U).max(axis=0) > 1.e-14)
    # Numerical proposal only. The last tail is constant in log shifts.
    L = np.zeros((count, count))
    for i, w, data in parts:
        r = len(data[0])
        L[i:i+r, i:i+r] += (w/2**D)*data[0]
    L[:, end] = L[:, end:].sum(axis=1)
    X = np.zeros((count, len(active)))
    X[1:end+1] = -np.linalg.inv(L[1:end+1, 1:end+1])[:, :n]@U[:, active]
    X[end:] = X[end]

    # At most D+1 strips and one extra edge at a site. All contributions
    # have absolute value <= 2^(42+D) with D <= 14.
    C = np.zeros(count, dtype=np.int64)
    H = np.zeros((count, len(active)), dtype=np.int64)
    for i, w, data in parts:
        r = len(data[0])
        y, z = bill(data, X[i:i+r])
        for j in range(i, count, k) if i == end else (i,):
            l = min(r, count-j)
            C[j:j+l] += w*y[:l]
            H[j:j+l] += w*z[:l]
    scale = 1 << (38+D)
    return (C.tolist(), H.tolist(), active.tolist(), scale)


def prove(t, first, repeat, D, J, N, raw, certificate):
    cost, c, V, mass = raw
    C, H, active, scale = prices(first, repeat, D, J, N, V, certificate)
    n = len(c)
    # Add the joined gradient at nonroot sites and subtract the value
    # of the tangent linear term at its reference masses at the root.
    W = arb_mat(V.nrows()+1, V.ncols())
    W0 = arb_mat([mass[1:]])*V
    for j in range(V.ncols()):
        W[0, j] = -W0[0, j]
        for i in range(n):
            W[i+1, j] = V[i, j]
    for i in range(n+1):
        for j, v in zip(active, H[i], strict=True):
            W[i, j] += Q(v, scale)
    e = [sum(abs(v) for v in row) for row in W.tolist()]
    for i in range(1, n+1):
        price = arb(Q(int(C[i]), scale))+c[i-1]+e[i]+ERR/mass[i]
        check(price < t)
    for i in range(n+1, len(C)):
        check(Q(C[i]+sum(map(abs, H[i])), scale) < t)
    pay = sum(a*b for a, b in zip(c, mass[1:]))
    return (Q(C[0], scale)+(cost-pay+e[0]).upper().fmpq()
            +(2*n+2)*ERR)


def verify(row, start, end, first, changed, repeat, continuation):
    """Supply a function continuation(n) returning the next n letters."""
    a, b = row['a'], row['b']
    check(type(a) is int and type(b) is int and a <= start < end <= b)
    check((tuple(row['S']), tuple(row['U']), tuple(row['T'])) ==
          (first, changed, repeat))
    D, J, N = (row[k] for k in ('D', 'J', 'N'))
    check(all(type(row[k]) is int for k in ('D', 'J', 'N', 'lo', 'hi', 'n')))
    check(1 <= J <= D <= min(N, 14) and 0 < row['lo'] < row['hi'] and row['n'] > 0)
    word = (changed,)+tuple(continuation(row['n']))
    check(len(word) == row['n']+1)
    cells = row['cells']
    cover(cells)
    cache = {}
    margin = Q(1)
    for q, q1, u, U, index, trial, right, left in cells:
        box = [Q(x, BOX) for x in (q, q1, u, U)]
        box += [Q(row[k], 100)**2 for k in ('hi', 'lo')]
        if index not in cache:
            cache[index] = new_trial(word, row['trials'][index], 2*UNIT)
        value, total, S = cache[index]
        raw = tangent_data((first,)+(repeat,)*(J-1), trial, box, S, 2*UNIT)
        for price, x in ((b, right), (a, left)):
            t = Q(price, 10**8)
            slack = value-t*total-prove(t, first, repeat, D, J, N, raw, x)
            check(slack > 0)
            margin = min(margin, slack)
    print(a, b, first, changed, 'cells', len(cells),
          'slack in millionths', (margin*10**6).floor())


def periodic(H):
    return lambda n: islice(cycle(H), n)
