"""Exact high-girth interpolation bounds from decorated paths.

Python 3.10+ with NumPy. Floating point proposes SVD factors and brackets.
All acceptance tests are on integers and fractions. See decorated.tex.
"""
from fractions import Fraction as Q
from functools import lru_cache
import json
import os
from math import isqrt
from pathlib import Path

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np


S = 10**10                   # scale for rounded vectors and polar tests
B = 10**30                   # squared-overlap brackets
D = 10**16                   # scale for entrywise square roots


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def moments(a, b, n):
    """Moments of squared normalized singular value, on the b side."""
    v, ans = [1], [Q(1)]
    for j in range(2*n):
        u = [0]*(len(v)+1)
        for i, x in enumerate(v):
            if i:
                u[i-1] += x
            u[i+1] += x*((a if i % 2 else b)-int(i > 0))
        v = u
        if j % 2:
            ans.append(Q(v[0], (a*b)**(j//2 + 1)))
    return ans


def evaluate(p, t):
    v = 0
    for x in reversed(p):
        v = v*t+x
    return v


def lobatto_poly(m, n):
    # Monic polynomial of degree n-2 orthogonal for x(1-x) d mu.
    def inner(p, q):
        return sum(x*y*(m[i+j+1]-m[i+j+2])
                   for i, x in enumerate(p) for j, y in enumerate(q))
    history = []
    for i in range(n-1):
        p = [Q(0)]*i+[Q(1)]
        for q in history:
            h = inner(p, q)/inner(q, q)
            for j, c in enumerate(q):
                p[j] -= h*c
        history.append(p)
    return history[-1]


@lru_cache(None)
def quadrature(a, b, n):
    """Lower weights and node enclosures for n-point Gauss-Lobatto."""
    require(n >= 2, "node count")
    m = moments(a, b, 2*n)
    h = lobatto_poly(m, n)
    # The interior nodes are all simple. Isolate using exact sign changes.
    guesses = sorted(float(z.real) for z in np.roots(list(map(float, h[::-1]))))
    bounds = [(Q(0), Q(0))]
    for j, z in enumerate(guesses):
        l = Q(0) if not j else Q(round((z+guesses[j-1])*10**15), 2*10**15)
        u = Q(1) if j+1 == len(guesses) else Q(round((z+guesses[j+1])*10**15), 2*10**15)
        require(0 <= l < u <= 1 and evaluate(h, l)*evaluate(h, u) < 0, "node")
        sign = evaluate(h, l) > 0
        while u-l > Q(1, B):
            c = (u+l)/2
            y = evaluate(h, c)
            if not y:
                u = l = c
            elif (y > 0) == sign:
                l = c
            else:
                u = c
        bounds.append((l, u))
    bounds.append((Q(1), Q(1)))
    require(len(bounds) == n and all(x[1] < y[0] for x, y in zip(bounds, bounds[1:])),
            "overlapping nodes")
    # The nodal polynomial p(x)=x(x-1)h(x), and weights N(c)/p'(c).
    p = [Q(0)]*(n+1)
    for i, v in enumerate(h):
        p[i+2] += v
        p[i+1] -= v
    der = [i*p[i] for i in range(1, n+1)]
    num = [sum(p[i]*m[i-j-1] for i in range(j+1, n+1)) for j in range(n)]

    def slope(q):
        return sum(i*abs(t) for i, t in enumerate(q))
    out = []
    for l, u in bounds:
        x = max(0, abs(evaluate(num, l)) - slope(num)*(u-l))
        y = abs(evaluate(der, l)) + slope(der)*(u-l)
        out.append((l, u, Q(int(x*D/y), D)))
    require(1-Q(1, 10**9) < sum(t for l, u, t in out) <= 1, "weights")
    return out


def labels(trees):
    """Each tree uses local vertex 0 at the root and a list of parents."""
    offsets = [0]
    sides = []
    for j, tree in enumerate(trees):
        local = [j % 2]
        for x in tree:
            require(type(x) is int and 0 <= x < len(local), "parent")
            local.append(1-local[x])
        offsets.append(offsets[-1]+len(local))
        sides.extend(local)
    return offsets, sides


def matrix(order, sides, edges):
    rows = [i for i, x in enumerate(order) if sides[x] == 0]
    cols = [i for i, x in enumerate(order) if sides[x] == 1]
    row = {x: j for j, x in enumerate(rows)}
    col = {x: j for j, x in enumerate(cols)}
    sparse = {}
    for i, j, v in edges:
        if i not in row:
            i, j = j, i
        require(i in row and j in col and (row[i], col[j]) not in sparse, "edge")
        sparse[row[i], col[j]] = v
    return [order[i] for i in rows], [order[i] for i in cols], sparse


def local_matrix(a, b, trees, n, t):
    # Include the last root only. No last-level ornament edge is needed.
    k = len(trees)-1
    cells = trees+trees[-2:0:-1]
    offsets, sides = labels(cells)
    order, edges = [], []
    beta = Q(1)
    for j in range(n):
        h = (t+j+1) % (2*k)
        m = len(order)
        order.extend(range(offsets[h], offsets[h+1]))
        for i, x in enumerate(cells[h]):
            edges.append((m+x, m+i+1, beta))
        edges.append((m, len(order), beta))
        beta /= (a-1 if h == 0 else b-1 if h == k else 1)
    order.append(offsets[(t+n+1) % (2*k)])
    return matrix(order, sides, edges)


def integer_products(left, right):
    """Return left @ right.T exactly using two base-10^6 limbs.

    Check all limb products and every possible partial sum fit in int64.
    Combine the four products with unbounded Python integers.
    """
    base = 10**6
    lh, ll = np.divmod(left, base)
    rh, rl = np.divmod(right, base)
    bound = max(int(np.abs(x).max()) for x in (lh, ll, rh, rl))
    require(left.shape[1]*bound**2 < 2**63, "limb length")

    def dot(x, y):
        return (x @ np.ascontiguousarray(y.T)).astype(object)
    return ((dot(lh, rh)*base+dot(lh, rl)+dot(ll, rh))*base+dot(ll, rl))



def tree_bound(a, b, trees, n, weights):
    k = len(trees)-1
    require(n > 0 and n % (2*k) == 0, "centering depth")
    cells = trees+trees[-2:0:-1]
    size = sum(1+len(t) for t in cells)
    require(len(weights) == size and min(weights) > 0, "tree weights")
    tail = Q(1, ((a-1)*(b-1))**(n//(2*k)))
    cost = [Q(0)]*size
    for t, degree in [(0, a), (k, b)]:
        if degree == 2:
            continue
        rows, cols, sparse = local_matrix(a, b, trees, n, t)
        x = np.sqrt(np.array(weights, float)[rows])
        y = np.sqrt(np.array(weights, float)[cols])
        h = np.zeros((len(rows), len(cols)))
        for key, v in sparse.items():
            h[key] = float(v)
        u, s, vt = np.linalg.svd(x[:, None]*h*y, full_matrices=False)
        left = np.rint(S*(u*np.sqrt(s))/x[:, None]).astype(np.int64)
        right = np.rint(S*(vt.T*np.sqrt(s))/y[:, None]).astype(np.int64)
        # Exact integer dot products. Rounding the target toward zero
        # costs at most one more in units S^-2 on nonzero entries.
        residual = -integer_products(left, right)
        for key, v in sparse.items():
            residual[key] += int(v*S*S)
        residual = np.abs(residual)
        for key in sparse:
            residual[key] += 1
        coeff = Q(degree-2, (degree-1)*S*S)
        for roles, factors, err in ((rows, left, residual), (cols, right, residual.T)):
            factors = factors.astype(object)
            squares = (factors*factors).sum(axis=1) + err.sum(axis=1)
            for role, value in zip(roles, squares, strict=True):
                cost[role] += coeff*int(value)
    # Tail equalities at depth n, one coordinate family per incident slot.
    mx = 0
    for tree in cells:
        degrees = [2]+[1]*len(tree)
        for j in tree:
            degrees[j] += 1
        mx = max(mx, max(degrees))
    return max(cost) + mx*tail



def root(q):
    require(q >= 0, "negative square")
    return Q(isqrt(q.numerator*D*D//q.denominator), D)


def block_lower(a, b, trees, weights, kind, l=Q(0), u=Q(0)):
    """Twice the nuclear norm of one weighted rectangular block, bounded below."""
    k = len(trees)-1
    offsets, sides = labels(trees)
    idx = [(j, 0) for j in range(1, k)]
    if kind in ("A", "AB"):
        idx = [(0, 0)] + idx
    if kind == "AB":
        idx += [(j, 1) for j in range(1, k)] + [(k, 0)]
    pos, order, edges = {}, [], []
    for j, copy in idx:
        pos[j, copy] = len(order)
        order.extend(range(offsets[j], offsets[j+1]))

    def edge(i, j, scale, x=Q(1), y=Q(1)):
        # Entry is scale * sqrt(weights[i] weights[j] t) for t in [x,y].
        m = weights[order[i]]*weights[order[j]]*scale**2
        edges.append((i, j, (root(m*x), root(m*y)+Q(1, D))))

    for j, copy in idx:
        r = pos[j, copy]
        scale = a if j == 0 else b if j == k else 1
        for h, x in enumerate(trees[j]):
            edge(r+x, r+h+1, scale)
        if 1 <= j < k-1:
            edge(r, pos[j+1, copy], 1)
    if kind in ("A", "AB") and k > 1:
        edge(pos[0, 0], pos[1, 0], a)
    if kind == "AB":
        if k == 1:
            edge(pos[0, 0], pos[k, 0], a*b, l, u)
        else:
            edge(pos[k-1, 0], pos[k, 0], b, l, u)
            edge(pos[k-1, 1], pos[k, 0], b, 1-u, 1-l)
    rows, cols, sparse = matrix(order, sides, edges)
    if not sparse:
        return Q(0)
    h = np.zeros((len(rows), len(cols)))
    for key, (x, y) in sparse.items():
        h[key] = float((x+y)/2)
    left, _, vt = np.linalg.svd(h, full_matrices=False)
    p = np.rint((left @ vt)*S).astype(np.int64).astype(object)
    gram = p @ p.T if len(rows) <= len(cols) else p.T @ p
    bound = 1 + isqrt(int(np.abs(gram).sum(axis=1).max()))
    pairing = sum(min(x*int(p[key]), y*int(p[key])) for key, (x, y) in sparse.items())
    return max(Q(0), 2*pairing/bound)


def bulk_bound(a, b, trees, weights, n):
    require(len(weights) == sum(len(t)+1 for t in trees) and min(weights) >= 0
            and sum(weights) > 0, "bulk weights")
    # Normalize with one unit of total mass per edge of the base graph.
    weights = [Q(w, sum(weights)) for w in weights]
    A, B0 = Q(1, a), Q(1, b)
    free = block_lower(a, b, trees, weights, "free")
    extra = block_lower(a, b, trees, weights, "A")
    mixed = sum(w*block_lower(a, b, trees, weights, "AB", l, u)
                for l, u, w in quadrature(a, b, n))
    return (1-A-B0)*free+(A-B0)*extra+B0*mixed


def degree_bounds(a, b, trees):
    k = len(trees)-1
    bounds = [0, 0]
    for j, tree in enumerate(trees):
        levels = [j % 2]
        degrees = [a if j == 0 else b if j == k else 2]+[1]*len(tree)
        for x in tree:
            levels.append(1-levels[x])
            degrees[x] += 1
        for level, deg in zip(levels, degrees, strict=True):
            bounds[level] = max(bounds[level], deg)
    return tuple(sorted(bounds))


def verify(case):
    a, b, trees, depth, order, p, q = case
    require(2 <= a <= b and b >= 3 and len(trees) >= 2, "base")
    upper = tree_bound(a, b, trees, depth, p)
    lower = bulk_bound(a, b, trees, q, order)
    return upper, lower, degree_bounds(a, b, trees)



def certify(filename, start, goal, limits, first=1, stop=None):
    cases = json.loads(Path(__file__).with_name(filename).read_text())
    high = start
    gap = Q(1)
    for index, case in enumerate(cases[first-1:stop], first):
        u, l, degrees = verify(case)
        require(all(x <= y for x, y in zip(degrees, limits, strict=True)),
                f"degree bound at {index}")
        require(u < high < l, f"broken chain at {index}")
        gap = min(gap, l-high)
        high = u
        print(f"{index:3d}   {degrees}   {-((-u*10**9)//1)}   {(l*10**9)//1}")
    require(high < goal, "lower endpoint")
    print(f"{filename} verifies [{goal}, {start}] with degrees at most {limits}.")
    print("Smallest overlap in units of 10^-9 exceeds", int(gap*10**9)-1)


if __name__ == "__main__":
    certify("decorated.json", Q(137786, 100000), Q(1327974, 1000000), (2, 10))

    certify("decorated.json", Q(134282, 100000), Q(1327974, 1000000), (2, 5), first=28)
    certify("row-two.json", Q(1327974, 1000000), Q(1309539, 1000000), (2, 5))
    certify("row-three.json", Q(1309539, 1000000), Q(1303639, 1000000), (3, 4))
    certify("sparse.json", Q(1303639, 1000000), Q(1290464, 1000000), (3, 3))
