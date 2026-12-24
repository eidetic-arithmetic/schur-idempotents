"""Exact search for the beginning of the cubic arc-transitive spectrum.

Requires Python 3.11+, python-flint 0.9, NumPy and a C++17 compiler.
Run python3 foster.py with assertions enabled. The script builds
foster.cpp in a temporary directory. No graph database is needed.
"""

import ctypes as C
import subprocess
import tempfile
from collections import Counter, deque
from functools import lru_cache
from itertools import permutations, product
from pathlib import Path

import numpy as np
from flint import ctx, fmpq_poly, fmpz_mat, fmpz_poly
from flint import fmpq as Q

ctx.prec = 140
CUT = Q(133742, 100000)


# Vertex stabilizer H, with its Sylow 2-subgroup K in positions 0,...,m-1.
def table(s):
    n, c = [0, 3, 3, 3, 4, 4][s], int(s in [3, 5])
    p = list(permutations(range(n)))
    if s == 1:
        p = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
    a = (1, 2, 0) + tuple(range(3, n))

    def ok(x):
        return x == (0, 1, 2) if s == 1 else (x[0] == 0 if n == 3 else x[0] // 2 == x[1] // 2)

    h = sorted(product(p, range(1 + c)), key=lambda x: not ok(x[0]))
    m = len(h) // 3
    mul = tuple(tuple(h.index((tuple(u[i] for i in v), z ^ y)) for v, y in h) for u, z in h)
    iv = [r.index(0) for r in mul]
    return mul, iv, m, h.index((a, 0))


# Enumerate automorphisms preserving the given coloring by extending
# a list of generators. The queue closes each partial map under products.
def auts(mul, m, colors):
    def chains(F, dom, cod):
        if len(F) == m:
            yield tuple(F[x] for x in range(m))
            return
        x = next(i for i in range(m) if i not in F)
        for y in range(m):
            if y in F.values() or colors[x] != colors[y]:
                continue
            d = dom + [x]
            c = cod + [y]
            G = F.copy()
            G[x] = y
            q = deque(G)
            while q:
                k = q.popleft()
                for i, j in zip(d, c):
                    v, w = mul[k][i], mul[G[k]][j]
                    if v not in G:
                        if w in G.values() or colors[v] != colors[w]:
                            break
                        G[v] = w
                        q.append(v)
                    elif G[v] != w:
                        break
                else:
                    continue
                break
            else:
                yield from chains(G, d, c)

    yield from chains({0: 0}, [], [])


class Am:
    def __init__(self, s):
        self.s = s
        h, iv, m, a = table(s)
        self.h = h
        self.iv = iv
        self.m = m
        self.a = a
        K = range(m)
        self.K = K
        conj = [[h[iv[i]][h[j][i]] for j in K] for i in range(len(h))]
        self.conj = conj

    def alltypes(self):
        h, m, K = self.h, self.m, self.K
        salts = {tuple(v[:m]) for v in auts(h, 3 * m, [x // m == 0 for x in range(3 * m)])}
        groups = set()
        for f in auts(h, m, [0] * m):
            # no nontrivial normal intersection in H and J
            dset = set(K)
            while True:
                hi = {
                    i for i in dset if f[i] in dset and all(x[i] in dset for x in self.conj)
                }
                if hi == dset:
                    break
                dset = hi
            if len(dset) > 1:
                continue
            for k in K:
                if f[k] != k or any(f[f[i]] != self.conj[k][i] for i in K):
                    continue
                allrep = []
                for l in K:
                    # t'=tl
                    f1 = tuple(self.conj[l][f[i]] for i in K)
                    k1 = h[k][h[f[l]][l]]
                    for u in salts:
                        v = [None] * m
                        for i in K:
                            v[u[i]] = u[f1[i]]
                        allrep.append((u[k1], tuple(v)))
                groups.add(min(allrep))
        return sorted(groups)


I = C.c_int
Pi = C.POINTER(I)
emit = C.CFUNCTYPE(None, I, Pi)


def ints(A):
    return (I * len(A))(*A)


class Model:
    def __init__(self, a, k, f, lib):
        self.m = a.m
        self.H = a.h
        self.inv = a.iv
        self.a = [0, a.a, a.iv[a.a]]
        self.f = f
        self.split = [None] * len(a.h)
        for i, b in enumerate(self.a):
            for l in a.K:
                self.split[a.h[b][l]] = i, l
        self.data = ints([x for row in self.H for x in row] + a.iv + list(f) + [k, a.a])
        self.initial = [(3, 0), (6, 0), (9, 0)]
        for i in range(3):
            self.initial.extend([(i, a.iv[k]), None, None])
        self.lib = lib

    def phase(self, E, even):
        ans = []

        def add(n, p):
            L = p[: 2 * n]
            ans.append([(x, y) if x >= 0 else None for x, y in zip(L[::2], L[1::2])])

        edges = ints([i for e in E for i in (e or (-1, 0))])
        num = self.lib.layer(even, self.m, self.data, len(E), edges, emit(add))
        assert len(ans) == num
        return ans


# Test the images of the generators on a completed graph. The equations
# on all slots are necessary. The resulting permutations witness sufficiency.
def perms(b, E):
    h, iv, f, d = b.H, b.inv, b.f, b.a
    assert None not in E
    n = len(E) // 3

    def step(u, l):
        i, z = b.split[l]
        q, y = E[3 * u + i]
        return q // 3, h[h[d[q % 3]][iv[y]]][f[z]]

    arr = []
    for g in [(0, b.a[1]), step(0, 0)] + [(0, x) for x in range(1, b.m)]:
        T = [g]
        for v in range(1, n):
            p = E[3 * v][0]
            u, l = T[p // 3]
            T.append(step(u, h[l][d[p % 3]]))
        pr = [u for u, l in T]
        if len(set(pr)) != n:
            return
        for p, (q, y) in enumerate(E):
            u, l = T[p // 3]
            w, r = T[q // 3]
            x, z = step(u, h[l][d[p % 3]])
            if x != w or h[z][y] != h[r][d[q % 3]]:
                return
        arr.append(pr)
    return arr


def valid(b, E):
    gs = perms(b, E)
    if not gs:
        return False
    A = [sorted(E[3 * j + i][0] // 3 for i in range(3)) for j in range(len(E) // 3)]
    if any(len(set(v)) != 3 or j in v for j, v in enumerate(A)):
        return False
    assert all(A[p[j]] == sorted(p[i] for i in v) for p in gs for j, v in enumerate(A))
    assert len({gs[0][i] for i in A[0] if gs[0][i] != i}) == 3 and gs[1][0] in A[0]
    return True


def moments(E, k, shift):
    n = len(E) // 3
    v = [1] + [0] * (n - 1)
    out = [1]
    pairs = [(i // 3, e[0] // 3) for i, e in enumerate(E) if e is not None]
    for j in range(k):
        w = [shift * x for x in v]
        for i, l in pairs:
            w[i] += v[l]
        v = w
        out.append(v[0])
    return tuple(out)


def guess(E, r):
    # Untrusted guesses for the double interpolation nodes. Append a Jacobi
    # row and column so that both -3 and +3 are eigenvalues.
    n = len(E) // 3
    i, j = zip(*((l // 3, e[0] // 3) for l, e in enumerate(E) if e is not None))
    i, j = np.array(i), np.array(j)
    v = np.zeros(n)
    v[0] = 1
    prev = 0 * v
    d, c = [], []
    for l in range(r + 1):
        g = np.bincount(i, weights=v[j], minlength=n) - prev
        u = g @ v
        g = g - u * v
        t = np.linalg.norm(g)
        d.append(u)
        if l == r:
            break
        if t < 1e-9:
            return
        c.append(t)
        prev, v = t * v, g / t

    def last(x):
        z = x - d[0]
        for j in range(r):
            if abs(z) < 1e-10:
                return 0.0
            z = x - d[j + 1] - c[j] ** 2 / z
        return z

    x, y = last(-3), last(3)
    if x >= -1e-10 or y <= 1e-10:
        return
    a = 6 * x * y / (x - y)
    d.append(3 - a / y)
    c.append(np.sqrt(a))
    vals = np.linalg.eigvalsh(np.diag(d) + np.diag(c, 1) + np.diag(c, -1))
    D = 100000
    points = tuple(
        round(float(u) * D) for u in np.sqrt(np.maximum(0, 2 + vals[1:-1] * 2 / 3))
    )
    if min(points) <= 0 or max(points) >= 2 * D or len(set(points)) != r:
        return
    return tuple(Q(x, D) for x in points)


@lru_cache(None)
def hermite(nodes):
    # P approximates sqrt(y) on [0,4]. Integer walk moments below concern
    # 3I+A, so substitute y=2z/3 in the returned polynomial.
    a = [Q(0)] + [x for t in nodes for x in (t, t)] + [Q(2)]
    b = [t * t for t in a]
    f = a.copy()
    P = fmpq_poly()
    F = fmpq_poly([1])
    for s in range(len(b)):
        P += F * f[0]
        F *= fmpq_poly([-b[s], 1])
        g = []
        for i in range(len(f) - 1):
            if b[i] == b[i + s + 1]:
                assert s == 0 and a[i] > 0
                g.append(1 / (2 * a[i]))
            else:
                g.append((f[i + 1] - f[i]) / (b[i + s + 1] - b[i]))
        f = g
    assert P.degree() == len(b) - 1 and P[P.degree()] > 0
    return tuple(c * Q(2, 3) ** i for i, c in enumerate(P.coeffs()))


def exclude(E, k):
    if k < 8:
        return False
    pts = guess(E, k // 2)
    if pts is None:
        return False
    coeff = hermite(pts)
    walks = moments(E, k | 1, 3)
    return sum(x * y for x, y in zip(coeff, walks, strict=True)) > CUT


def eigen_cost(E):
    # Enclose each distinct eigenvalue using only sign changes of the
    # squarefree factors at rational endpoints. Arb suggests centers.
    n = len(E) // 3
    A = fmpz_mat(n, n)
    for j, (q, x) in enumerate(E):
        A[j // 3, q // 3] = 1
    cp = A.charpoly()
    lc, factors = cp.factor_squarefree()
    assert lc == 1
    z = fmpz_poly([1])
    lo = hi = Q(0)
    D = 10**19
    for p, m in factors:
        z *= p**m
        if p(-3) == 0:
            p, rem = divmod(p, fmpz_poly([3, 1]))
            assert not rem
        last = Q(-3)
        guesses = (
            sorted(round(float(x.real) * 1e8) for x, _ in p.complex_roots())
            if p.degree()
            else []
        )
        assert len(guesses) == p.degree()
        for a in guesses:
            left, right = Q(a - 1, 10**8), Q(a + 1, 10**8)
            assert last <= left and p(left) * p(right) < 0
            last = right
            l, u = 0, 2 * D + 1
            while l + 1 < u:
                q = (l + u) // 2
                x = Q(3 * q * q, 2 * D * D) - 3
                if x <= left or (x < right and p(x) * p(left) > 0):
                    l = q
                else:
                    u = q
            lo += Q(m * l, n * D)
            hi += Q(m * u, n * D)
    assert z == cp
    return lo, hi, tuple(map(int, cp.coeffs()))


def canonical(E):
    # Root an arc and individualize a tied color when refinement stalls.
    n = len(E) // 3
    nb = [[E[3 * u + i][0] // 3 for i in range(3)] for u in range(n)]

    def go(a):
        while True:
            w = [(a[u], tuple(sorted(a[v] for v in nb[u]))) for u in range(n)]
            labels = {v: i for i, v in enumerate(sorted(set(w)))}
            b = [labels[x] for x in w]
            if b == a:
                break
            a = b
        if len(labels) == n:
            return tuple(x for _, x in sorted(w))
        _, j = min((y, x) for x, y in Counter(a).items() if y > 1)
        return min(go(a[:u] + [len(labels)] + a[u + 1 :]) for u in range(n) if a[u] == j)

    assert nb[0][0] == 1
    return go([0, 1] + [2] * (n - 2))


def nonbacktracking(E, k=18):
    n = len(E) // 3
    v = [1] + [0] * (n - 1)
    p = [0] * n
    r = []
    for j in range(k):
        w = [0] * n
        for i, (q, x) in enumerate(E):
            w[i // 3] += v[q // 3]
        p, v = v, [x - y * (3 if j == 1 else 2) for x, y in zip(w, p)]
        assert v[0] % 3 == 0
        r.append(v[0] // 3)
    return tuple(r)


def compare(distinct):
    import eisenstein as e

    pi = e.pi_bounds()

    def asQ(t):
        return Q(t.numerator, t.denominator)

    small = [e.cycle(m, pi) for m in range(3, 16, 2)]
    small.extend((e.root(2) + e.cycle(m, pi)) / 2 for m in (4, 6, 8))
    small.extend([(1 + 4 * e.root(1 + e.root(e.Q(15, 16)))) / 5, (1 + 4 * e.root(2)) / 5])
    fano = (1 + 6 * e.root(1 + e.root(e.Q(7, 8)))) / 7
    small.append(fano)
    assert all(v.hi < fano.lo or v.lo > fano.hi for v in small[:-1])
    assert e.cycle(15, pi).hi < e.Q(1276142, 10**6)
    ideals = []
    for n, y, x in sorted(
        (a * a + a * b + b * b, b, a)
        for a in range(17)
        for b in range(a + 1)
        if 3 <= a * a + a * b + b * b <= 256
    ):
        lo, hi = e.honey(x, y, n, e.cosine(n, pi))
        ideals.append((asQ(lo), asQ(hi), n))

    def rank(L, U):
        assert all(hi < L or lo > U for lo, hi, n in ideals)
        assert U < ideals[-1][0]
        return sum(hi < L for lo, hi, n in ideals)

    print("Fano complement", rank(asQ(fano.lo), asQ(fano.hi)))
    positions = []
    for i, (L, U, rows) in enumerate(distinct):
        assert all(asQ(v.hi) < L or U < asQ(v.lo) for v in small)
        if i < 11:
            n = len(rows[0][2]) // 6
            if n in (3, 4, 7, 9):
                assert any(hi >= L and lo <= U and n == j for lo, hi, j in ideals)
            else:
                positions.append(rank(L, U))
            assert U < Q(133553, 100000)
        else:
            assert L > Q(133554, 100000)
    print("additional cubics below the honeycomb", positions)


def search(name, b):
    count = Counter()
    rows = []

    def visit(E, k, path):
        count[k] += 1
        # One hexagon per wedge is handled geometrically.
        if k == 6 and moments(E, 6, 0) == (1, 0, 3, 0, 15, 0, 93):
            return
        if exclude(E, k):
            return
        if None not in E:
            if valid(b, E):
                L, U, cp = eigen_cost(E)
                assert L > CUT or U < CUT
                if U < CUT:
                    rows.append((L, U, cp, E, name, path))
            return
        assert k < 46 and E.count(None) < 1200
        for i, F in enumerate(b.phase(E, k % 2 == 1)):
            visit(F, k + 1, path + (i,))

    visit(b.initial, 2, ())
    print(name, sum(count.values()), max(count), len(rows), flush=True)
    return rows


def run(lib):
    lib.layer.argtypes = [I, I, Pi, I, Pi, emit]
    lib.layer.restype = I
    rows = []
    for s in range(1, 6):
        a = Am(s)
        cases = a.alltypes()
        assert len(cases) == [1, 2, 1, 2, 1][s - 1]
        for t, (k, f) in enumerate(cases):
            b = Model(a, k, f, lib)
            rows.extend(search(str(s) + "ab"[t], b))
    groups = {}
    for L, U, cp, E, name, path in rows:
        assert len(cp) % 2 and not any(cp[1::2])  # bipartite
        groups.setdefault(cp, []).append((L, U, E, name, path))
    distinct = sorted((v[0][0], v[0][1], v) for v in groups.values())
    last = Q(0)
    keys = set()
    assert len(distinct) == 56
    for index, (L, U, V) in enumerate(distinct, start=1):
        assert last < L
        last = U
        _, _, E, name, path = V[0]
        assert len({canonical(link) for _, _, link, _, _ in V}) == 1
        r = nonbacktracking(E)
        g = next(j + 1 for j, x in enumerate(r) if x)
        key = (len(E) // 3, g, *r[g - 1 : g + 4 : 2])
        assert key not in keys
        keys.add(key)
        digits = 10**16
        z = (L * digits).floor()
        assert z == (U * digits).floor()
        print(index, *key, z, name, *path)
    compare(distinct)
    print("retained", len(rows), len(distinct))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    with tempfile.TemporaryDirectory() as tmp:
        dll = Path(tmp) / "foster.so"
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-fPIC",
                "-shared",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(dll),
            ],
            check=True,
        )
        run(C.CDLL(str(dll)))
