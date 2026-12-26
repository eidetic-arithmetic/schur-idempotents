"""Check the 1,047 grounded forks and a monotone upper comparison."""
from ctypes import c_int, c_void_p, c_double, CDLL
from pathlib import Path
from collections import Counter
import sys
import lzma
import numpy as np

if not __debug__ or np.finfo(np.longdouble).nmant < 63:
    raise RuntimeError("Use assertions and extended precision")
K, L, N = 132, 224, 190
B, T = K + 2 * L, K + L
lib = CDLL(str(Path(sys.argv[1]).resolve()))
value = lib.evalfork
value.argtypes = [c_int] * 3 + [c_void_p] * 4
value.restype = None
product = lib.product
product.argtypes = [c_int, c_void_p, c_void_p]
product.restype = c_double


def marks(s):
    return [-i - 1 if i < 2 else i - 1 for i, a in enumerate(s) if a == "1"]


def geometry(x, active):
    h = 5 + len(active)
    assert len(x) == h + 2*K
    assert 1.27514 < x[0] < 1.2768289
    assert all(.16 < a < .6 for a in x[1:5])
    assert all(4e-6 < a < .35 for a in x[5:h])
    assert all(.77 < a < 1.12 for a in x[h::2])
    assert all(.68 < a < 1.25 for a in x[h+1::2])
    assert max(x[h+61::2]) < .769
    p = {0: 1., -1: x[1], -2: x[3]}
    w = {-1: x[2], -2: x[4]}
    for i in range(1, K+1):
        w[i] = p[i-1] * x[h+2*i-2]
        p[i] = p[i-1] * x[h+2*i-1]
    assert max(p.values()) < 3 and min(p[i] for i in range(-2, 31)) > .00001
    assert all(-2 <= i <= 30 for i in active)
    z = {i: p[i] * x[5+j] for j, i in enumerate(active)}

    def path(i, j):
        if i == j:
            return 0.
        if i < 0:
            return 1/w[i] + path(0, j)
        if j < 0:
            return 1/w[j] + path(i, 0)
        return sum(1/w[t] for t in range(min(i,j)+1, max(i,j)+1))

    a = {j: p[j]*min(path(i,j) + 1/z[i] for i in active) for j in p}
    assert max(a.values()) < 49 and sum(a[j] for j in active) < 109
    assert a[K] < 8


def test(prefix, s, x):
    active = marks(s)
    geometry(x, active)
    m = len(active)
    h = 5 + m
    mi = np.array(active, dtype=np.int32)
    xx = np.ascontiguousarray(x + x[-2:] * (B-K), dtype=np.float64)
    y = np.empty(h + 2*T + B+3, dtype=np.longdouble)
    J = np.empty((h+2*T, h+2*B), dtype=np.float64)
    value(B, T, m, mi.ctypes.data, xx.ctypes.data, y.ctypes.data, J.ctypes.data)
    a = max(abs(y[:h+2*T]))
    assert np.isfinite(y).all() and a < 1e-15
    costs = y[h+2*T:]
    slack = -max(costs[len(s)-1:T+1])
    for i in range(2):
        if prefix[i] != "0" and s[i] != "1":
            slack = min(slack, -costs[B+1+i])
    assert slack > 1e-6
    n = h+2*N
    v = np.ascontiguousarray(np.linalg.inv(J[:n, :n]))
    b = product(h, J.ctypes.data, v.ctypes.data)
    assert b < .01
    return float(a), b, float(-slack)


def main():
    words = set()
    count = Counter()
    prices = {}
    representatives = {}
    worst = np.array([0., 0., -1.])
    with lzma.open(Path(__file__).with_suffix(".txt.xz"), "rt") as f:
        for i, line in enumerate(f, 1):
            pat, s, *data = line.split()
            bound = pat.startswith("+")
            prefix = pat.lstrip("+")
            x = list(map(float.fromhex, data))
            assert set(s) <= set("01") and len(prefix) == len(s) <= 32
            assert s[2:] == prefix[2:] and s[:2] in ("00", "10", "11")
            assert prefix[:2] in ("00", "10", "11", "**")
            assert s[:2] == "00" or s[:2] == prefix[:2]
            if bound:
                assert i == 1048 and prefix == s == "0"*13 + "1"*11
                assert 1.2751590667 < x[0] < 1.2751590669
            else:
                assert i <= 1047 and len(prefix) <= 25
                representatives[s.rstrip("0")] = x[0]
                choices = ("00", "10", "11") if prefix[:2] == "**" else (prefix[:2],)
                for tips in choices:
                    word = tips + prefix[2:]
                    assert word not in words and word[2:4] == "00"
                    words.add(word)
                    prices[word] = x[0]
                count[prefix[:2]] += 1
            worst = np.maximum(worst, test(prefix, s, x))
            if i % 100 == 0:
                print(i, worst, flush=True)
    assert i == 1048
    seen = set()

    def check(s):
        if s in words:
            seen.add(s)
            return
        assert any(k.startswith(s) for k in words), s
        check(s+"0")
        check(s+"1")
    for j in range(3, 12):
        check("0"*(j+1)+"1")
    check("1000")
    check("1100")
    assert seen == words
    word = "0"*12+"1"+"0"*11
    assert prices[word+"1"] > prices[word+"0"] + 2e-9
    vals = sorted(representatives.values())
    assert all(b-a > 2.05e-14 for a, b in zip(vals, vals[1:]))
    assert all(t < 1.2751590666 or t > 1.275159067 for t in vals)
    print("distinct, above M", len(vals), sum(t > 1.275159067 for t in vals))
    print("passed", count, len(words), worst)
    print("late split", prices[word+"0"], prices[word+"1"])


if __name__ == "__main__":
    main()
