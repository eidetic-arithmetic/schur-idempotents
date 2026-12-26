"""Integer certificate for the universal two-tip increase in ray-terminal.tex."""

from fractions import Fraction as F
from math import factorial

D = 3 * 10**34
K = 40
N = 36
d = 10**8


def check(b):
    if not b:
        raise ArithmeticError("terminal test failed")


def up(n, m):
    return (n + m - 1) // m


def reduced(n, m):
    # lower bound for log(n/m) on [1,2], in units of 1/D
    check(m <= n <= 2 * m)
    a = (n - m) * D // (n + m)
    b = a * a // D
    x = a
    s = 0
    for i in range(1, 40, 2):
        s += x // i
        x = x * b // D
    return 2 * s


L2 = reduced(2, 1)
ERR = D // 10**19


def loglow(n, m):
    k = max(0, n.bit_length() - m.bit_length())
    if n < (m << k):
        k -= 1
    return k * L2 + reduced(n, m << k)


def loghigh(n, m):
    return loglow(n, m) + (n.bit_length() - m.bit_length() + 1) * ERR


def mesh():
    out = []
    for j in range(-K, K + 1):
        n, m = (3**j, 2**j) if j >= 0 else (2**-j, 3**-j)
        out.append((n, m, n * n, m * m))
    return out


grid = mesh()
A = D * 5 // 8
B = D // 4
P = D * 4 // 3
M = P + 2 * (A + B)
A1 = D // 3
B1 = D // 10
P1 = 9 * D // 10
M1 = D + P1 + 2 * (A1 + B1)


def bound(l, h):
    # Enclose R(s) by unrolling the recursion for N adjacent columns.
    L = (D + l) // 2
    H = up(D + h, 2)
    upper = up(H * D, D - h)
    wlo = whi = D
    weights = []
    for _ in range(N):
        wlo = wlo * l * l // (D * D)
        whi = up(whi * h * h, D * D)
        weights.append((wlo, whi))
    weights.reverse()
    el = el1 = eh = 0
    dl = 2 * l * D // (D + l)
    dh = up(2 * h * D, D + h)
    for n, m, y, z in grid:
        a, b = L, upper
        for x, u in weights:
            a, b = (
                L + l * D // (up(D * D, a) + up(u * y, z)),
                H + up(h * D, D * D // b + x * y // z),
            )
        jl = D * D // b
        jh = up(D * D, a)
        # Upper sum for pivot. Lower sum for terminal root and its two arms.
        eh += up(n * loghigh(y * D + z * (jh + dh), y * D), m)
        w = D * D * y
        f = w + z * A * B
        el += (
            n
            * (loglow(f, w) + loglow((w + z * P * jl) * f + 2 * P * A * z * w, w * w))
            // m
        )
        f = w + z * A1 * B1
        g = w + z * D * jl
        el1 += (
            n
            * (loglow(f, w) + loglow((g + z * D * P1) * f + 2 * z * P1 * A1 * g, w * w))
            // m
        )
    H0 = reduced(3, 2)
    tips = 2 * H0 * el * 10**5 * d // (314160 * D * (d + 1))
    pivot = up(2 * (H0 + ERR) * eh * 10**5 * d, 314159 * D * (d - 1)) + 4 * D // 10**6
    tips1 = 2 * H0 * el1 * 10**5 * d // (314160 * D * (d + 1))

    def gap(tips, mass, gain):
        c = (D + dl) * D - (D - l) * mass
        check(c > 0 and tips > gain)
        return (D - h) * (tips - gain) - pivot * D + 1275 * c // 1000

    return min(gap(tips, M, 3 * D // 100), gap(tips1, M1, D // 100))


def cover(l, h, depth):
    if bound(l, h) > 0:
        return 1, depth
    check(depth < 18)
    m = (l + h) // 2
    a, b = cover(l, m, depth + 1)
    c, e = cover(m, h, depth + 1)
    return a + c, max(b, e)


def threshold():
    def data(q):
        n = 40
        a = sum(
            q**j * (1 + q ** (2 * j + 1)) / (1 - q ** (2 * j + 1)) ** 2
            for j in range(n)
        )
        upper = a + 2 * q**n / (1 - q) ** 3
        b = 2 * (1 + q) / (1 - q) ** 2
        return b / upper, b / a

    check(data(F(54, 100))[0] > F(1282407, 10**6) ** 2)
    check(data(F(769, 1000))[1] < F(127507, 10**5) ** 2)
    r = F(2, 3)
    tail = r ** (K + 1) * (
        (F(41, 100) * (K + 1) + 1) / (1 - r) + F(41, 100) * r / (1 - r) ** 2
    )
    # Below 1: log(1+3/s^2) <= 2+2|log s|. Above: <=3/s^2.
    check(
        (2 * tail + 3 * r ** (K + 1) / (1 - r)) * F(41, 100) * F(2, 3)
        < F(4, 10**6) * F(d - 1, d)
    )
    check(4 * 10**8 + 1 < sum(F(24**k, 1) / factorial(k) for k in range(40)))


if __name__ == "__main__":
    threshold()
    print("cells and maximum depth", cover(54 * D // 100, 769 * D // 1000, 0))
