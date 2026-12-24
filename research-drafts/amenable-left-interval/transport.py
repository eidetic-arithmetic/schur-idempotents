"""Local checks for transport.tex, using antichain.py in the same folder."""
from itertools import product
from antichain import canonical, matrix, separated, strict


def local(k, l):
    """Traces on k neighbors with l - 1 positions still to fill per neighbor."""
    seen = set()

    def visit(start, cols, left):
        if not any(left):
            if not separated(k, cols):
                return
            key = canonical(k, cols)
            if key in seen:
                return
            seen.add(key)
            if k == 3 and {3, 5, 6} <= set(cols):
                return
            if not strict(matrix(k, sorted(set(cols)))):
                yield key
            return
        for a in range(start, 2**k-1):
            rest = [x - (a >> i & 1) for i, x in enumerate(left)]
            if min(rest) >= 0:
                yield from visit(a, cols+(a,), rest)

    yield from visit(1, (), [l-1]*k)


def corner(k, cols, i, transpose):
    """Matrix on the other neighbors of the two ends of edge i."""
    ys = [j for j in range(k) if j != i]
    xs = [a for a in cols if a >> i & 1]
    f = [sum((a >> j & 1) << h for h, j in enumerate(ys)) for a in xs]
    if transpose:
        f = [sum((a >> j & 1) << h for h, a in enumerate(f)) for j in range(len(ys))]
    return canonical(len(xs) if transpose else k-1, f)


def lists(k, l):
    rows = list(local(k, l))
    cols = list(local(l, k))
    print('degrees', k, l, 'lists', len(rows), len(cols))
    for u, v in product(rows, cols):
        a = [corner(k, u, i, False) for i in range(k)]
        b = [corner(l, v, j, True) for j in range(l)]
        if set(a) == set(b) and any(len(set(e)-{0}) >= 2 for e in a):
            print('  ', u, v, a, b)
            yield u, v


def tree():
    """Biadjacency of the ball of radius four in the trivalent tree."""
    rows = [0]
    cols = [1, 2, 3]
    edges = {(0, j) for j in cols}
    level = cols[:]
    for radius in range(2, 5):
        following = []
        for i in level:
            for _ in range(2):
                j = len(rows) + len(cols)
                (cols if radius % 2 else rows).append(j)
                edges.add((i, j) if radius % 2 else (j, i))
                following.append(j)
        level = following
    return [[int((i, j) in edges) for j in cols] for i in rows]


def main():
    assert __debug__
    assert strict(tree())
    assert set(lists(3, 3)) == {((1, 2, 5, 6),)*2}
    assert set(lists(3, 4)) == {
        ((1, 1, 2, 2, 4, 5, 6), (1, 2, 5, 10, 12)),
        ((1, 1, 2, 5, 6, 6), (1, 2, 4, 9, 14))}
    assert set(lists(4, 4)) == {(a, a) for a in [
        (1, 1, 1, 2, 2, 4, 4, 8, 10, 12),
        (1, 1, 2, 2, 4, 5, 8, 10, 12),
        (1, 1, 2, 2, 4, 11, 12, 12),
        (1, 1, 2, 4, 9, 14, 14),
        (1, 2, 3, 4, 5, 8, 10, 12)]}
    print('passed')


if __name__ == '__main__':
    main()
