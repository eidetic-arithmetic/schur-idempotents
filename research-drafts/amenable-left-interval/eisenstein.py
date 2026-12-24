"""Reproducible integer and rational checks for eisenstein.tex."""
from collections import defaultdict
from fractions import Fraction as Q
from math import comb, factorial, gcd, isqrt, prod
from imbalance import Box, root

S = 10**48


def binomial(a, n):
    return prod(a-i for i in range(n))*Q(1, factorial(n))


def times(a, b, n):
    result = defaultdict(Q)
    for (j, k), x in a.items():
        for (l, s), y in b.items():
            if j+l <= n:
                result[j+l, k+s] += x*y
    return result


def expansion(n):
    # Keys give the powers of r^2 and exp(6 i theta).
    delta = {}
    for j in range(1, n+1):
        m = 2*j+2
        for k in range(-(m//6), m//6+1):
            delta[j, k] = Q((-1)**j*4*comb(m, m//2+3*k), 2**m*factorial(m))
    c = defaultdict(Q)
    power = {(0, 0): Q(1)}
    for l in range(n+1):
        for (j, k), x in power.items():
            if k < 0:
                continue
            for i in range(n+1-j):
                c[j+i, k] += (x*binomial(Q(1, 2), 2*i+1)
                              * binomial(Q(1, 2)+i, l)/6**i)
        power = times(power, delta, n)
    ans = {}
    for (j, k), v in sorted(c.items()):
        if v:
            a = prod(6*k+h for h in range(-2*j-1, 2*j+2, 2))
            ans[j, k] = -v*(-1)**k*(1+(k > 0))*a
    return ans


def analytic():
    c = expansion(9)
    assert (c[0, 0], c[1, 0], c[2, 0], c[2, 1]) == (
        Q(1, 2), Q(3, 64), Q(-25, 4096), Q(231, 512))
    assert 16*sum(abs(x)*Q(1, 80)**(2*j-2)
                  for (j, k), x in c.items() if j > 0) < Q(4, 5)
    assert 16*sum(k*k*abs(x)*Q(1, 80)**(2*j-4)
                  for (j, k), x in c.items() if j > 2) < Q(1, 100)
    a = Q(4, 5)
    factor = 1/(1-a*a) + sum(a**(2*j-20) for j in range(10))
    assert factor < 250 and Q(2, 5)/6*factor*factorial(22)*Q(10, 9)**23 < 5*10**23
    assert 2*80**22*Q(10, 27)**63 < 5*10**23
    assert 3*10**26 < 80**14
    print('analytic bounds passed')


def arctan(q):
    t = sum(Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(52))
    return Box(t, t+Q(1, 105*q**105))


def pi_bounds():
    p = 16*arctan(5)-4*arctan(239)
    a = int(p.lo*S*10**6)
    assert p.hi*S*10**6 < a+1
    return Box(Q(a, S*10**6), Q(a+1, S*10**6))


def cosine(n, pi):
    """Table in units 1/S. Error <= 10 n^2 units per entry."""
    x = 2*pi.lo/n
    # Taylor through degree 60, rounded down. Error below two units.
    term = Q(1)
    s = term
    for i in range(1, 31):
        term *= -x*x/(2*i*(2*i-1))
        s += term
    q = int(s*S)
    a = [S, q]
    for _ in range(2, n):
        a.append(2*q*a[-1]//S - a[-2])
    assert max(map(abs, a)) < 2*S
    return a


def honey(a, b, n, c):
    g = gcd(a, b)
    lo = hi = 0
    d = 60*n*n
    for j in range(g):
        x, y = -b*j, a*j
        for _ in range(n//g):
            r = 6*S - 2*(c[x % n]+c[y % n]+c[(x-y) % n])
            lo += isqrt(S*(S+isqrt(S*max(0, r-d)//9)))
            hi += isqrt(S*(S+isqrt(S*(r+d)//9)+1)) + 1
            x += a+b
            y += b
    return Q(lo, n*S), Q(hi, n*S)


def cycle(m, pi):
    x = pi.lo/(2*m)
    cos = sum((-1)**j*x**(2*j)/factorial(2*j) for j in range(10))
    sin = sum((-1)**j*x**(2*j+1)/factorial(2*j+1) for j in range(10))
    err = Box(-Q(1, 10**20), Q(1, 10**20))
    return (1 if m % 2 else cos+err)*2/(m*(sin+err))


def prefix():
    pi = pi_bounds()
    assert Q(21, 10)**61/factorial(61) < Q(1, S)
    labels = sorted((a*a+a*b+b*b, b, a)
                    for a in range(1, 81) for b in range(a+1)
                    if 3 <= a*a+a*b+b*b <= 80**2)
    old = 0
    data = []
    least = Q(1)
    for n, b, a in labels:
        if n != old:
            c = cosine(n, pi)
            old = n
        lo, hi = honey(a, b, n, c)
        if data:
            least = min(least, lo-data[-1][3])
        data.append((a, b, lo, hi))
    assert least > 0
    for a, b, p in [(7, 0, 133463322), (5, 3, 133463352)]:
        low, high = next((u, v) for i, j, u, v in data if (i, j) == (a, b))
        assert Q(p-1, 10**8) < low <= high < Q(p+1, 10**8)
    assert least > Q(159, 10**17)
    print('prefix', len(data), 'evaluations', sum(n for n, b, a in labels))
    print('minimum certified gap above', int(least*10**22), 'x 10^-22')
    checks = [('C'+str(m), cycle(m, pi)) for m in range(3, 16, 2)]
    checks += [('B'+str(m), (root(2)+cycle(m, pi))/2) for m in (4, 6, 8)]
    checks += [('crown', (1+4*root(1+root(Q(15, 16))))/5),
               ('K55', (1+4*root(2))/5)]
    expected = dict(zip([name for name, _ in checks],
                        [11, 1, 1, 1, 1, 1, 0, 2, 6, 246, 3, 7], strict=True))
    for name, v in checks:
        assert all(hi < v.lo or lo > v.hi for _, _, lo, hi in data)
        i = sum(hi < v.lo for _, _, lo, hi in data)
        assert i == expected[name] and i < len(data)
        print(name, i, data[i-1][:2] if i else '-', data[i][:2])
    assert all(a[1].hi < b[1].lo or b[1].hi < a[1].lo
               for i, a in enumerate(checks) for b in checks[:i])


if __name__ == '__main__':
    assert __debug__
    analytic()
    prefix()
