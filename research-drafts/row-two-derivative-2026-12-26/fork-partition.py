"""Independent integer replay of the two nested prefix partitions. No numerical tests."""
import hashlib
import json
import lzma
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIGEST = "ea69f2f080510af1d415f4995508c13e9a2673b99204919185b3187e13d58add"


def require(test, message):
    if not test:
        raise ValueError(message)


def interval(word):
    require(0 < len(word) <= 70 and set(word) <= {"0", "1"}, word)
    a = int(word, 2)
    shift = 70 - len(word)
    return a << shift, (a + 1) << shift


def fills(words, parent):
    next_value, end = interval(parent)
    for lo, hi in sorted(map(interval, words)):
        require(lo == next_value, f"gap or overlap under {parent} at {lo}")
        next_value = hi
    require(next_value == end, f"wrong endpoint under {parent}")


def main():
    with lzma.open(HERE / "fork-prices.json.xz", "rt") as source:
        cases = json.load(source)["cylinders"]
    require(all(c["side"] in ("lower", "upper") for c in cases.values()), "side")
    roots = sorted((k for k in cases if cases[k]["side"] == "lower"),
                   key=lambda k: (len(k), k))
    upper = [k for k in cases if cases[k]["side"] == "upper"]
    require((len(roots), len(upper)) == (366, 244), "threshold counts")
    raw = lzma.decompress((HERE / "fork-cover.txt.xz").read_bytes())
    groups = [[] for _ in roots]
    for line in raw.decode("ascii").splitlines():
        index, word, length = line.split()
        require(0 <= int(index) < len(roots) and 12 <= int(length) <= 42, line)
        groups[int(index)].append(word)
    for parent, words in zip(roots, groups):
        fills(words, parent)

    lower = [word for group in groups for word in group]
    parents = tuple("0" * i + "1" for i in (11, 12, 13))
    require(all(w.startswith(parents) for w in cases), "unknown first mark")
    for parent in parents:
        small = [w for w in lower if w.startswith(parent)]
        large = [w for w in upper if w.startswith(parent)]
        fills(small + large, parent)
        print("first mark", len(parent), "lower records", len(small), "upper tests", len(large))
    require((len(lower), max(map(len, lower))) == (34343, 61), "record bounds")
    require(hashlib.sha256(raw).hexdigest() == DIGEST, "manifest changed")
    print("PASS: 366 lower trees and all three first-mark intervals")


if __name__ == "__main__":
    main()
