"""Verify the first accumulation price above t_* and a singleton contact at 154."""

import json
import lzma
from ctypes import CDLL, c_void_p, c_int, c_double
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import subprocess
import tempfile

import numpy as np


def check(a):
    if not np.all(a):
        raise ArithmeticError("failed contact certificate")


here = Path(__file__).resolve().parent
k, length, n = 272, 336, 334
b, t = k + 2 * length, k + length
prefix = "0000000000000111111110010110110001110110110000011001010010001"


def exclude():
    source = run_path(str(here / "fork-prices.py"))
    data = json.loads(lzma.decompress((here / "fork-prices.json.xz").read_bytes()))
    mask, lower = source["mask"], source["lower_value"]

    def bound(case, marks, tip=False):
        return lower(mask(case["radius"], marks, tip=tip), case["trial"])

    others = [bound(data["marked_tip"], [], True)]
    others += [bound(data["first_marks"][str(i)], [i]) for i in range(1, 12)]
    check(data["cylinders"][prefix]["side"] == "lower")
    for w, test in data["cylinders"].items():
        if w != prefix and test["side"] == "lower":
            others.append(bound(test, [i + 1 for i, x in enumerate(w) if x == "1"]))
    check(len(others) == 377)
    check(min(others) > Fraction("1.27507412558577642672"))
    print("other lower tests", len(others), flush=True)


def read():
    path = here / "fork-contact.txt"
    records = path.read_text().splitlines()
    A = list(map(int, records[0].split()))
    check(A == [j + 1 for j, d in enumerate(prefix) if d == "1"])
    m = len(A)
    h = 5 + m
    cols = [[float.fromhex(x) for x in line.split()] for line in records[1:]]
    check(np.shape(cols) == (h + 2 * k, 2))
    hi, lo = map(np.ascontiguousarray, np.array(cols).T)
    check(np.isfinite(hi))
    check(abs(lo) <= 2e-16)
    check(
        abs(
            Fraction(float(hi[0]))
            + Fraction(float(lo[0]))
            - Fraction("1.2750741255857764259958618947")
        )
        < Fraction(1, 10**28)
    )
    geometry(A, hi)
    return np.array(A, np.int32), hi, lo


def geometry(A, x):
    h = 5 + len(A)
    check((x[1:5] > 0.16) & (x[1:5] < 0.59))
    e = x[5:h]
    check((e > 2.1e-6) & (e < 0.099))
    d, q = x[h::2], x[h + 1 :: 2]
    check((d > 0.85) & (d < 1.11))
    check((q > 0.75) & (q < 1.27))
    check(q[61:] < 0.769)
    p = np.r_[1.0, q.cumprod()]
    w = d * p[:-1]
    check(p.max() < 4 and min(p[:62]) > 1.0e-5)
    z = e * p[A]
    r = np.array(
        [
            p[j]
            * min(
                1 / z[i] + sum(1 / w[l] for l in range(min(a, j), max(a, j)))
                for i, a in enumerate(A)
            )
            for j in range(k + 1)
        ]
    )
    check(max(r) < 17 and sum(r[A]) < 198 and r[k] < 7)
    for i in (1, 3):
        check(x[i] * (1 / x[i + 1] + r[0]) < 17)


def trial(lib):
    call = lib.contact
    call.argtypes = 3 * [c_int] + 5 * [c_void_p]
    call.restype = None
    prod = lib.product
    prod.argtypes = [c_int] + 2 * [c_void_p]
    prod.restype = c_double
    A, hi, lo = read()
    m = len(A)
    h = 5 + m
    hi, lo = (np.r_[a, np.tile(a[-2:], b - k)] for a in (hi, lo))
    out = np.empty(h + 2 * t + b + 3)
    J = np.empty((h + 2 * t, h + 2 * b))
    call(b, t, m, *(a.ctypes.data for a in [A, hi, lo, out, J]))
    check(np.isfinite(J))
    check(np.isfinite(out))
    f, prices = out[: h + 2 * t], out[h + 2 * t :]
    residual = max(abs(f))
    check(residual < 1e-30)
    check(max(abs(prices[62 : t + 1])) < .004)
    check(min(prices[62:154]) > 7.55e-18)
    check(2.60e-18 < prices[154] < 2.61e-18)
    check(max(prices[155 : t + 1]) < -1.24e-18)
    size = h + 2 * n
    V = np.ascontiguousarray(np.linalg.inv(J[:size, :size]))
    check(np.isfinite(V))
    err = prod(h, J.ctypes.data, V.ctypes.data)
    check(err < 0.01)
    print("measured residuals", residual, err)
    print("singleton tests 153 to 155", prices[153:156])


def main():
    check(np.finfo(float).eps == 2.0**-52)
    exclude()
    with tempfile.TemporaryDirectory() as tmp:
        name = str(Path(tmp) / "prices.so")
        subprocess.run(
            [
                "g++",
                "-O3",
                "-std=gnu++17",
                "-fPIC",
                "-shared",
                "-fno-fast-math",
                "-ffp-contract=off",
                str(here / "fork-contact.cpp"),
                "-o",
                name,
            ],
            check=True,
        )
        trial(CDLL(name))


if __name__ == "__main__":
    main()
