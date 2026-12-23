"""Convolution certificates for seven-step combs. See greedy.tex."""
from fractions import Fraction as F
import json
from math import isqrt
from pathlib import Path

from rays import matrix_product, require
import numpy as np

SCALE = 10**13


def blocks(q, k):
    # k=0 means the full spacing-q comb. Otherwise one extra gap of q+2.
    sites = [0] if not k else [(q+1)//2+i*q for i in range(k)]
    m = q if not k else k*q+2
    return cell(m, sites)


def cell(m, sites):
    n = m+len(sites)
    a = np.zeros((3, n, n), dtype=np.int64)
    for j in range(m-1):
        a[0, j, j+1] = a[0, j+1, j] = 1
    for i, j in enumerate(sites):
        a[0, j, m+i] = a[0, m+i, j] = 1
    a[1, 0, m-1] = a[-1, m-1, 0] = 1
    return a


def trial(a, weights, width, nfft=64):
    x = np.asarray(weights, dtype=float)
    x /= np.linalg.norm(x)
    phase = np.exp((2j*np.pi/nfft)*np.arange(nfft))[:, None, None]
    z = a[0]+phase*a[1]+phase.conj()*a[-1]
    e, u = np.linalg.eigh(x[:, None]*z*x)

    def rounded(s, factor=False):
        g = (u*s[:, None, :])@u.conj().transpose(0, 2, 1)
        v = np.fft.fft(g, axis=0).real[np.arange(-width, width+1)]/nfft
        if factor:
            v /= x[None, :, None]
        require(np.isfinite(v).all() and abs(v).max() < 2, "valid trial")
        return np.rint(v*SCALE).astype(np.int64)

    r = np.sqrt(abs(e))
    return rounded(r, True), rounded(np.sign(e)*r, True), rounded(np.sign(e))


def product(x, y):
    b, n, _ = x.shape
    c = np.zeros((2*b-1, n, n), dtype=object)
    for i in range(b):
        for j in range(b):
            c[i-j] += matrix_product(x[i], y[j])
    return c


def estimates(a, weights, w, lower=False):
    require(len(weights) == len(a[0]) and min(weights) > 0, "site weights")
    x, y, u = trial(a, weights, w)
    r = -product(x, y)
    for j in (-1, 0, 1):
        r[j] += a[j].astype(object)*SCALE**2
    loss = abs(r).sum(0)
    row = (x.astype(object)**2).sum((0, 2))+loss.sum(1)
    col = (y.astype(object)**2).sum((0, 2))+loss.sum(0)
    hi = F(max(row.max(), col.max()), SCALE**2)
    lo = F(0)
    if lower:
        gram = product(u, u)
        b = isqrt(int(abs(gram).sum((0, 2)).max()))+1
        v = np.array(weights, dtype=object)
        lo = F(sum(v@(a[j]*u[w+j]).astype(object)@v for j in (-1, 0, 1)),
               b*(v@v))
    return lo, hi


def verify(q, k, weights):
    w = max(3, 18//max(1, k))
    lo, hi = estimates(blocks(q, k), weights, w, not k)
    if not k:
        require(F("1.28407572") < lo <= hi < F("1.28407574"), "full comb")
        print("1.28407572 < T_7 < 1.28407574")
    else:
        require(hi < F("1.283761"), "interruptions")
        print(k, "mark(s) per period, norm below", (hi*10**7).__ceil__(), "/ 10^7")


def check():
    data = json.loads(Path(__file__).with_suffix(".json").read_text())
    require(len(data) == 9, "number of tests")
    for k, weights in enumerate(data):
        require(all(type(v) is int for v in weights), "integer weights")
        verify(7, k, weights)


if __name__ == "__main__":
    check()
