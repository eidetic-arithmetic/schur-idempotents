"""Extend the cubic classification through 1.33753. See decagon.tex."""

import ctypes as C
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

from flint import fmpq as Q

from foster import (
    Am,
    I,
    Model,
    Pi,
    canonical,
    eigen_cost,
    emit,
    guess,
    hermite,
    moments,
    nonbacktracking,
    valid,
)
from magnetic import finite, limits, pi_bounds

CUT = Q(133753, 100000)


def turns(b, E, bits):
    # Read product t a^(+/-1) from the identity frame.
    h, iv = b.H, b.inv
    u = x = 0
    for sign in bits:
        i, z = b.split[x]
        e = E[3 * u + i]
        if e is None:
            return False
        q, y = e
        u = q // 3
        x = h[h[h[b.a[q % 3]][iv[y]]][b.f[z]]][b.a[1 + sign]]
    return u == 0 and x == 0


def search(b, name):
    count = Counter()
    free = Counter()
    rows = []

    def visit(E, k, path):
        count[k] += 1
        if k == 6 and moments(E, 6, 0) == (1, 0, 3, 0, 15, 0, 93):
            return
        if (
            k == 10
            and name in ("1a", "2a")
            and moments(E, 9, 0) == (1, 0, 3, 0, 15, 0, 87, 0, 543, 0)
        ):
            for j in range(2):
                if turns(b, E, [int(x) ^ (i % 2 * j) for i, x in enumerate("0000100001")]):
                    free[j] += 1
                    return
        if k >= 8:
            pts = guess(E, k // 2)
            if pts is not None:
                coeff = hermite(pts)
                if sum(x * y for x, y in zip(coeff, moments(E, k | 1, 3), strict=True)) > CUT:
                    return
        if None not in E:
            if valid(b, E):
                L, U, cp = eigen_cost(E)
                assert U < CUT or L > CUT
                if U < CUT:
                    rows.append((L, U, cp, E, name, path))
            return
        assert k < 46 and E.count(None) < 1250
        for j, F in enumerate(b.phase(E, k % 2 == 1)):
            visit(F, k + 1, path + (j,))

    visit(b.initial, 2, ())
    print("group", name, sum(count.values()), max(count), len(rows), free, flush=True)
    return rows


def verify(lib):
    lib.layer.argtypes = [I, I, Pi, I, Pi, emit]
    lib.layer.restype = I
    rows = []
    for s in range(1, 6):
        a = Am(s)
        for t, (k, f) in enumerate(a.alltypes()):
            b = Model(a, k, f, lib)
            name = str(s) + "ab"[t]
            if name in ("1a", "2a"):
                assert k == 0
            rows.extend(search(b, name))
    groups = {}
    for L, U, cp, E, name, path in rows:
        assert len(cp) % 2 and not any(cp[1::2])
        groups.setdefault(cp, []).append((E, name, path, L, U))
    distinct = sorted((v[0][3], v[0][4], v) for v in groups.values())
    assert len(distinct) == 53
    last = Q(0)
    for i, (L, U, V) in enumerate(distinct, 1):
        assert last < L
        last = U
        E, name, path, _, _ = V[0]
        r = nonbacktracking(E, 22)
        g = next(j + 1 for j, x in enumerate(r) if x)
        assert len({canonical(link) for link, *_ in V}) == 1
        assert (L * 10**16).floor() == (U * 10**16).floor()
        print(
            i,
            len(E) // 3,
            g,
            *r[g - 1 : g + 10 : 2],
            (L * 10**16).floor(),
            name,
            *path,
            flush=True,
        )
    print("total", len(rows), len(distinct))
    pi = pi_bounds()
    Y0, Y1 = limits(pi)
    d = finite(pi)

    def q(x):
        return Q(x.numerator, x.denominator)

    assert distinct[44][1] < Q(133742, 100000) < distinct[45][0]
    assert q(d[13][3]) < Q(133742, 100000) < q(d[14][2])
    assert all(q(Y0) > u or q(Y1) < l for l, u, v in distinct)
    for i, (l, u, v) in enumerate(distinct[45:], 46):
        assert l > q(Y1) or u < q(d[-1][2])
        assert all(q(y) < l or u < q(x) for a, b, x, y in d)
        if q(Y1) < l:
            print(i, "above limit")
        else:
            j = sum(q(y) < l for a, b, x, y in d)
            print(i, j, d[j - 1][:2], d[j][:2])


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
                str(Path(__file__).with_name("foster.cpp")),
                "-o",
                str(dll),
            ],
            check=True,
        )
        verify(C.CDLL(str(dll)))
