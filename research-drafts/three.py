"""Rational bounds in three.tex. Run with Python 3.8+ in ordinary mode."""
from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

lo, hi, w = Q(88883, 100000), Q(88884, 100000), Q(1007, 1000)
p = Q(79, 100)
assert p < lo**2
assert lo / w > Q(8825, 10000)

# z endpoints in thousandths, forbidden words, allowed blocks, initial bound.
bands = [
    (882, 902, ["00", "01", "020", "021"], ["1", "2", "022"], None),
    (902, 925, ["00", "01"], ["1", "2", "02"], 800),
    (925, 938, ["00", "010", "011"], ["1", "2", "02", "012"], 800),
    (938, 955, ["00", "010"], ["1", "2", "02", "011", "012"], 834),
    (955, 980, ["00"], ["1", "2", "01", "02"], 871),
    (980, 1001, ["000"], ["1", "2", "01", "02", "001", "002"], 864),
]


def upper_tail(z):
    """Upper bound for (z - sqrt(z^2 - (omega*r^2)^2))/2."""
    s = z*z - (w*hi**2)**2
    assert s > 0
    return (z - Q(isqrt(int(s*10**20)), 10**10))/2


def lower_tail(z, word):
    """Lower bound for the join benefit of word followed by twelve 2s."""
    b = Q(0)
    for letter in reversed(word + "2"*12):
        assert b < z
        b = lo**(2*int(letter)) / (4*w*w*(z-b))
        b = Q(int(b*10**12), 10**12)
    return b


def check_gain():
    worst = Q(1)
    for low, high, forbidden, blocks, _ in bands:
        # Check that these two lists partition by first completed word.
        words = set(forbidden + blocks)
        assert sum(Q(1, 3**len(word)) for word in words) == 1
        assert all(not a.startswith(b) for a in words for b in words if a != b)
        for j in range(4*low, 4*high):
            x, y = Q(j, 4000), Q(j+1, 4000)
            u = upper_tail(x)
            assert u < y
            for word in forbidden:
                gain = lower_tail(y, word) - (1-p)*y - p*u
                worst = min(worst, gain)
    assert worst > Q(1, 2000)
    print("All replacement gains exceed 1/2000 before division by rho.")


def through(theta, word, lam):
    for letter in word:
        assert theta < lam
        theta = hi**(2*int(letter))/(lam-theta)
    return theta


def check_windows():
    # At the lowest band reflect two pieces. Exterior digits are 1 and 3.
    lam = 2*Q(8825, 10000)/w
    for word in ("02", "0212"):
        assert through(hi, word, lam) + hi**3 < lam
    # At higher bands bound all complete blocks and all rejected endings.
    for low, _, _, blocks, initial in bands[1:]:
        lam = 2*(Q(low, 1000)-Q(1, 10000))/w
        b = Q(initial, 1000)
        end = Q(13, 10)
        assert b < end < lam
        assert through(end, "2", lam) <= end
        for word in blocks:
            assert through(b, word, lam) <= b
            for j, letter in enumerate(word):
                if letter != "0":
                    trial = word[:j] + str(int(letter)-1)
                    assert through(b, trial, lam) <= end
    print("Both reflections and all higher-band window bounds passed.")


if __name__ == "__main__":
    check_gain()
    check_windows()
