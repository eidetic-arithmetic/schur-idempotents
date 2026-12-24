"""Rational checks for imbalance.tex. Standard library, run without -O."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb, isqrt


def integral(heights):
    """Integral of the product of 1/(1+4^j x^2), dx/pi, x>0."""
    counts = Counter(heights)
    ans = Q(0)
    for j, m in counts.items():
        # Partial fractions at y=1+4^j x^2=0. Multiply by y^m first.
        coeff = [Q(1)] + [Q(0)] * (m-1)
        for k in heights:
            if k == j:
                continue
            b = Q(4**k, 4**j)
            for i in range(m):
                coeff[i] = (coeff[i] - (b*coeff[i-1] if i else 0))/(1-b)
        for i, c in enumerate(coeff):
            u = m - i - 1
            ans += c * comb(2*u, u) / (2**(j+1)*4**u)
    return ans


def coefficient(m):
    s = Q(0)
    for up in combinations(range(2*m), m):
        h = 0
        positions = []
        for step in range(2*m):
            positions.append(h)
            h += 1 if step in up else -1
        s += integral([x-min(positions) for x in positions])
    return s/(2*m)


def trace_bound(L, N=44, den=10**17):
    """Sturm bisection of square roots of the eigenvalues."""
    b = den**2
    c = b**2

    def count(a):
        # Number of eigenvalues strictly above (a/den)^2.
        prev, cur, changes, positive = 0, 1, 0, True
        t = a*a
        for _ in range(N):
            t *= 4
            prev, cur = cur, L*(t-b)*cur - c*prev
            if cur:
                if (cur > 0) != positive:
                    changes += 1
                positive = cur > 0
        return changes

    assert count(0) == N and count(den) == 0
    total = 0
    for i in range(N):
        lo, hi = 0, den
        while hi-lo > 1:
            mid = (lo+hi)//2
            if count(mid) > i:
                lo = mid
            else:
                hi = mid
        total += lo
    return Q(total, den), Q(total+N, den) + Q(1, 2**N)


class Box:
    def __init__(self, a, b=None):
        if isinstance(a, Box):
            self.lo, self.hi = a.lo, a.hi
        else:
            self.lo, self.hi = Q(a), Q(a if b is None else b)
        assert self.lo <= self.hi

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, other):
        b = Box(other)
        return Box(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-Box(other))

    def __rsub__(self, other):
        return Box(other) + (-self)

    def __mul__(self, other):
        b = Box(other)
        v = [p*q for p in (self.lo, self.hi) for q in (b.lo, b.hi)]
        return Box(min(v), max(v))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = Box(other)
        assert b.lo*b.hi > 0
        return self * Box(1/b.hi, 1/b.lo)

    def __rtruediv__(self, other):
        return Box(other) / self


def root(v):
    b = Box(v)
    scale = 10**24
    return Box(Q(isqrt(int(b.lo*scale**2)), scale),
               Q(1+isqrt(int(b.hi*scale**2)), scale))


def quad(L, nodes):
    """Weights from the first moments 1,3,15 by Lagrange interpolation."""
    ans = Box(0)
    for i, u in enumerate(nodes):
        v = nodes[(i+1) % len(nodes)]
        if len(nodes) == 2:
            w = (3-v)/(u-v)
        else:
            t = nodes[(i+2) % len(nodes)]
            w = (15-3*(v+t)+v*t)/((u-v)*(u-t))
        assert w.lo >= 0
        ans += w * root((1+root(1-4*u/(9*L*L)))/2)
    return ans


def main():
    assert __debug__
    c = [coefficient(i) for i in (1, 2, 3)]
    print("Coefficients", *c)
    assert c[:2] == [Q(1, 6), Q(127, 1080)] and c[2] > Q(16, 100)
    for L in (3, 4, 5):
        T = Box(*trace_bound(L))
        print("L", L, "T times 10^12 between",
              int(T.lo*10**12), int(T.hi*10**12)+1)
        if L == 3:
            assert (T*root(3)).hi**2 < Q(26, 9)
            assert (T*root(3)).lo > Q(169697019855, 10**11)
            assert (T*root(3)).hi < Q(169697019856, 10**11)
        tests = []
        if L == 3:
            tests += [([Box(0), Box(4), Box(9)], 1),
                      ([(11-root(109))/6, (11+root(109))/6, Box(9)], 1),
                      ([(9-root(33))/2, (9+root(33))/2], -1)]
        elif L == 4:
            tests += [([Box(0), Box(3), Box(9)], 1),
                      ([5-root(10), 5+root(10)], -1)]
        else:
            tests += [([Box(2), Box(9)], 1)]
        for nodes, sign in tests:
            gap = sign*(quad(L, nodes)-T)
            assert gap.lo > Q(3, 10**8)
            print("gap times 10^9 above", int(gap.lo*10**9))
        z = Q(1, L)
        assert 1-3*z*z/18-21*5*z**4/648 < T.lo
        assert root((1+root(1-4*z*z/3))/2).lo > T.hi
        if L == 3:
            g = lambda x: root(1+2*z*x)
            u, v, h = g(-1), g(Q(1, 4)), g(1)
            A = (u+4*v)/5
            K = (h-v-Q(3, 4)*z/v-Q(9, 25)*(u-v+Q(5, 4)*z/v))*Q(8, 9)
            assert A.hi < T.lo and (A+K/32).lo > Q(98, 100) and T.hi < Q(98, 100)
            assert ((5*u+24*g(Q(5, 24)))/29).lo > Q(98, 100)
    print("passed")


if __name__ == "__main__":
    main()
