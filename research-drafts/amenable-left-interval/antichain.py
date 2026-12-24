"""Exact finite tests for antichain.tex (NumPy for discovery only)."""
from collections import Counter
from functools import lru_cache
from itertools import permutations, combinations, product
import numpy as np


def positive(a):
    """Sylvester via fraction-free leading minors of a symmetric integer array."""
    prev = 1
    while a:
        p = a[0][0]
        if p <= 0:
            return False
        a = [[(p*t - r[0]*s)//prev for s, t in zip(a[0][1:], r[1:])]
             for r in a[1:]]
        prev = p
    return True


def witness(matrix, x, y, u):
    """Certify gamma_2(matrix) > 3/sqrt(5) with Python integers."""
    d = 10**9
    a = [int(round(v*d)) for v in x]
    b = [int(round(v*d)) for v in y]
    w = [[int(round(v*d)) for v in row] for row in u]
    t = d + 100
    z = sum(a[i]*b[j]*w[i][j]*v
            for i, row in enumerate(matrix) for j, v in enumerate(row))
    gram = [[t*t*(i == j)-sum(p*q for p, q in zip(r, s))
             for j, s in enumerate(w)] for i, r in enumerate(w)]
    return (5*z*z > 9*t*t*sum(v*v for v in a)*sum(v*v for v in b)
            and positive(gram))


def strict(matrix):
    """Search. A positive result requires the integer checker."""
    m = np.array(matrix, dtype=float)
    x, y = (np.ones(k)/k**0.5 for k in m.shape)
    for _ in range(120):
        l, s, r = np.linalg.svd(x[:, None]*m*y, full_matrices=False)
        u = l @ r
        if s.sum() > 1.341641 and witness(matrix, x, y, u):
            return True
        x = (u*m) @ y
        x /= np.linalg.norm(x)
        y = x @ (u*m)
        y /= np.linalg.norm(y)
    return False


def matrix(k, cols):
    return [[1] + [(a >> i) & 1 for a in cols] for i in range(k)]


@lru_cache(None)
def relabel(k):
    return tuple(tuple(sum(1 << p[i] for i in range(k) if a >> i & 1)
                       for a in range(1 << k)) for p in permutations(range(k)))


def canonical(k, cols):
    return min(tuple(sorted(p[a] for a in cols)) for p in relabel(k))


def minimal_five():
    """All irredundant covers of directed pairs, up to permutations."""
    pairs = [(i, j) for i in range(5) for j in range(5) if i != j]
    cover = [sum(1 << t for t, (i, j) in enumerate(pairs)
                 if (a >> i & 1) > (a >> j & 1)) for a in range(31)]
    seen = set()

    def visit(cols, missing):
        key = canonical(5, cols)
        if key in seen:
            return
        seen.add(key)
        if not missing:
            yield key
            return
        for a in range(1, 31):
            if not cover[a] & (missing & -missing):
                continue
            new = cols + (a,)
            # Each selected column must have its own private pair.
            all_seen = once = 0
            for b in new:
                once = (once & ~cover[b]) | (cover[b] & ~all_seen)
                all_seen |= cover[b]
            if all(once & cover[b] for b in new):
                yield from visit(new, missing & ~cover[a])

    yield from visit((), (1 << len(pairs))-1)


def separated(k, cols):
    return all(any((a >> i & 1) > (a >> j & 1) for a in cols)
               for i in range(k) for j in range(k) if i != j)


def neighborhoods(k, l):
    """Nonempty traces about a vertex of degree k. Neighbors have degree l."""
    seen = set()

    def visit(cols, left, low):
        if any(left):
            for a in range(low, (1 << k)-1):
                rest = [d - (a >> i & 1) for i, d in enumerate(left)]
                if min(rest) >= 0:
                    yield from visit(cols + (a,), rest, a)
            return
        if not separated(k, cols):
            return
        key = canonical(k, cols)
        if key in seen:
            return
        seen.add(key)
        pair = Counter()
        for a in key:
            pair.update(combinations([i for i in range(k) if a >> i & 1], 2))
        if max(pair.values(), default=0) >= l-1:
            return
        squares = sum(pair.values())
        if 5*k*k*l >= 9*(k*(k+l-1)+2*squares):
            return
        own = Counter(a.bit_count() for a in key if a.bit_count() > 1)
        across = Counter(t+1 for t in pair.values())
        degree = Counter(sum(t for p, t in pair.items() if i in p) for i in range(k))
        yield key, own, across, degree

    yield from visit((), [l-1]*k, 1)


def match(k, l):
    a, b = list(neighborhoods(k, l)), list(neighborhoods(l, k))
    ans = set()
    seen = {}

    def excluded(d, cols):
        if (d, cols) not in seen:
            seen[d, cols] = strict(matrix(d, sorted(set(cols))))
        return seen[d, cols]

    for (u, own, across, deg), (v, own2, across2, deg2) in product(a, b):
        if any(l*deg[j] != k*deg2[j] for j in deg.keys() | deg2.keys()):
            continue
        if any(2*l*across[d] != d*k*own2[d] or 2*k*across2[d] != d*l*own[d]
               for d in range(2, max(k, l))):
            continue
        # Full column plus the three pairs is handled by the exact equality test.
        if k == 3 and {3, 5, 6} <= set(u) or l == 3 and {3, 5, 6} <= set(v):
            continue
        if excluded(k, u) or excluded(l, v):
            continue
        ans.add((u, v))
    print((k, l), len(a), len(b), len(ans))
    for u, v in sorted(ans):
        print(' ', u, v)
    return ans


def main():
    assert __debug__
    cols = list(minimal_five())
    assert len(cols) == 178
    for c in cols:
        if c != (1, 2, 4, 8, 16):
            assert strict(matrix(5, c)), c
    print('minimal systems:', len(cols))
    for i in range(1, 31):
        for j in range(1, i):
            if (min(i.bit_count(), j.bit_count()) >= 2
                    and max(i.bit_count(), j.bit_count()) <= 3 and i & j):
                assert strict(matrix(5, [1, 2, 4, 8, 16, i, j]))
    for k, l, expected in [
        (3, 3, [(1, 1, 2, 4, 6), (1, 2, 5, 6)]),
        (3, 4, []),
        (4, 4, [(1, 1, 1, 2, 4, 8, 14, 14), (1, 1, 2, 4, 9, 14, 14),
                (1, 2, 3, 4, 5, 8, 10, 12)])
    ]:
        assert match(k, l) == {(w, w) for w in expected}
    assert strict([[int(abs(i-j) <= 1) for i in range(6)] for j in range(6)])
    print('passed')


if __name__ == '__main__':
    main()
