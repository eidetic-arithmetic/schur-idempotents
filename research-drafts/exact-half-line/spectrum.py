"""Check the joins in spectrum.tex. Run in this directory with Python 3.

This deliberately reads the exact binary64 prices, without using the
display rounding of the C++ verifier. The link tests themselves are
in paving.cpp, compiled with the flags in the three cited notes.
"""
from fractions import Fraction as F
import lzma
from pathlib import Path
import sys


def check(value):
    if not value:
        raise ValueError("price partition mismatch")


def batch(files, scaled):
    last, top, count = None, None, 0
    menu = set()
    for path in files:
        data = lzma.decompress(Path(path + ".dat.xz").read_bytes()).decode()
        rows = [line.split() for line in data.splitlines() if line.strip()]
        pos = 0
        while pos < len(rows):
            head = rows[pos]
            check(len(head) == 9+int(scaled))
            low, high = [F(float(x)) for x in head[:2]]
            check(low < high)
            if last is None:
                top = high
            else:
                check(last == high)
            last = low
            check(int(head[4]) == (-512 if scaled else 64))
            labels, seeds, arrows = map(int, rows[pos+1])
            check(min(labels, seeds, arrows) > 0)
            pos += 2
            for _ in range(labels):
                check(len(rows[pos]) == 2 and len(rows[pos+1]) == 4)
                left, right = map(int, rows[pos+1][-2:])
                pos += 2 + left + right
            for _ in range(seeds):
                check(len(rows[pos]) == 2)
                menu.add(int(rows[pos][1]))
                pos += 1
            for _ in range(arrows):
                check(len(rows[pos]) == 6)
                menu.add(int(rows[pos][2]))
                pos += 1
            count += 1
        check(pos == len(rows))
    check(all(d % 2 for d in menu))
    print(files[0], "through", files[-1], "ranges", count,
          "gaps", min(menu), max(menu), "endpoints", float(last), float(top))
    return last, top, count


def main():
    check(sys.float_info.radix == 2 and sys.float_info.mant_dig == 53)
    lo, hi, n = batch(["scales-a", "scales-b", "fine"], True)
    start, finish, m = batch(["paving"] + ["paving-%d" % i
                             for i in range(15, 61, 2)], False)
    check(n == 45 and m == 213)
    # Lower bound from precision.tex and the width from doublet.tex.
    left = F("1.274705123672569848") + F("1e-12")
    # Upper bound on T_13 from bands.tex.
    right = F("1.2790084")
    check(lo < F("1.274705123673335") < left)
    check(start < F("1.274925581") < F("1.274937642416162") < hi)
    check(finish > right)
    check(left-lo > F("2e-13") and hi-start > F("1.2e-5")
          and finish-right > F("9e-8"))
    print("Strict overlaps exceed 2e-13, 1.2e-5, 9e-8")
    print("All joins passed.", n+m, "finite ranges,", 512*n+64*m, "pieces.")


if __name__ == "__main__":
    main()
