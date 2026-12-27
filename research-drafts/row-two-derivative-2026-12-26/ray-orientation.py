"""Integer enclosures for the triangular-factor certificate, Python 3."""

from fractions import Fraction as R
from math import isqrt

N = 48
s = 10**14


class I:
    def __init__(self, x=0, y=None):
        self.lo = (x * s) // 1
        self.hi = -(-((x if y is None else y) * s) // 1)

    @classmethod
    def pair(cls, a, b):
        r = cls()
        r.lo, r.hi = a, b
        return r

    def __neg__(self):
        return I.pair(-self.hi, -self.lo)

    def __add__(self, b):
        b = enclose(b)
        return I.pair(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        b = enclose(b)
        m = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return I.pair(min(m)//s, -(-max(m)//s))

    __rmul__ = __mul__

    def __truediv__(self, b):
        b = enclose(b)
        assert b.lo > 0
        return self * I.pair(s*s//b.hi, -(-s*s//b.lo))

    def sqrt(self):
        return I.pair(isqrt(self.lo*s), isqrt(self.hi*s)+1)


def enclose(x):
    return x if isinstance(x, I) else I(x)


def check(q):
    p = [I(1)]
    for _ in range(2*N+2):
        p.append(p[-1]*q)
    f2 = (I(2)/(1+q)).sqrt()
    f = f2.sqrt()
    b = [I(), I(1)/(1+q)]
    for n in range(1, N):
        b.append(b[-1]*q*(1-p[2*n-1])/(1-p[2*n+2]))

    zero = I()
    c = [zero]*(N+1)
    ell = [zero]*(N+1)
    for n in range(N, 0, -1):
        # Each omitted sum without its denominator is in [0, tail].
        tail = (2*I(R(5, 2))*I(R(57, 100))*b[n]*p[2*(N-n)+1]/(1-p[2]))
        t = I.pair(0, tail.hi)
        a = sum(b[k]*(p[k]+p[n])*c[n+k] for k in range(1, N-n+1))
        c[n] = (b[n]*(I(1)/f2+f2*p[2*n])+a+t)/(1+p[n])
        d = sum(b[k]*(1-p[k])*c[n+k] for k in range(1, N-n+1))
        ell[n] = (b[n]*(I(1)/f2-f2*p[n])-d-t)/(f*(1+p[n]))
        if n <= 5:
            assert ell[n].lo > 0

    assert c[1].hi * 10 < 8*s
    tail2 = I(R(57, 100))*I(R(57, 100))*p[2*N]/(1-p[2])
    el = f*(sum(v*v for v in ell)+tail2).sqrt()
    # Frobenius bound on the cube, computed as tr H^6 via H^3.
    h = [I(R(3, 10))]+[-v for v in c[1:]]
    h2 = [[sum(h[i+k]*h[j+k] for k in range(N-max(i, j)+1))
           for j in range(N+1)] for i in range(N+1)]
    f6 = I()
    for i in range(N+1):
        for j in range(i+1):
            a = sum(h2[i][k]*h[k+j] for k in range(N-j+1))
            f6 += (1 if i == j else 2)*a*a
    tailh = (I(R(25, 4))*tail2*(N+2+p[2]/(1-p[2]))).sqrt()
    assert f6.hi * 100**6 < s * 84**6
    assert tailh.hi * 1000 < s
    assert el.hi * 100 < 5*s
    return el.hi/s, f6.hi/s, tailh.hi/s


if __name__ == "__main__":
    results = [check(I(R(i, 1000), R(i+1, 1000))) for i in range(763, 769)]
    print("Checked", len(results), "intervals, maxima",
          *(round(max(c), 7) for c in zip(*results)))
