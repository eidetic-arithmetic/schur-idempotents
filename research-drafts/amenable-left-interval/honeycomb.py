"""Rational bounds for honeycomb.tex, using the checker of imbalance.tex."""
from fractions import Fraction as Q
from imbalance import Box, root, trace_bound


def honeycomb(N=100000):
    """All dynamic quantities in units of one divided by d."""
    d = 10**32
    # r is the ratio of consecutive normalized moments. u is the moment.
    r0, r1 = d//3, d//3 + 1
    u0, u1 = r0, r1
    # c is the absolute value of binom(1/2,2n).
    c0 = c1 = d//8
    s0 = u0*c0
    s1 = u1*c1
    for n in range(2, N+1):
        a = 10*n*(n-1)+3
        b = (n-1)**2
        e = 9*n*n
        assert 0 < r0 <= r1
        r0 = (a*d*r0-b*d*d)//(e*r0)
        r1 = (a*d*r1-b*d*d)//(e*r1) + 1
        assert 0 < r0 <= r1
        u0 = u0*r0//d
        u1 = u1*r1//d + 1
        k = (4*n-5)*(4*n-3)
        l = (4*n-2)*(4*n)
        c0 = c0*k//l
        c1 = c1*k//l + 1
        s0 += u0*c0
        s1 += u1*c1
    err = 2/(9*root(6*N)*N)
    return root(2)*(1-Box(Q(s0, d*d), Q(s1, d*d))-Box(0, err.hi))


def minorant(d, m):
    """Even lower bound given an upper bound m for Tr(A^4)/|V|."""
    t = Q(d**3-m, d*d-d)
    p = (d-t)/(d*d-t)
    return p + (1-p)*root(1+root(1-t/(d*d)))


def range_test(x, a, b, z):
    assert Q(a, z) < x.lo <= x.hi < Q(b, z)
    print(' ', a, '<', z, '* value <', b)


def main():
    assert __debug__
    H = honeycomb()
    P = root(2)*Box(*trace_bound(2, N=55, den=10**21))
    C = (1+4*root(1+root(Q(3, 4)))+3*root(2))/8
    range_test(H, 133553954, 133553956, 10**8)
    range_test(P, 1337120394314411, 1337120394314412, 10**15)
    range_test(C, 13383427877821299, 13383427877821300, 10**16)
    D = Q(133553, 100000)
    E = Q(1338343, 1000000)
    assert D < H.lo and C.hi < E
    assert minorant(4, 36).lo > E and minorant(5, 105).lo > E
    assert (root(2)-(root(2)-1)/6).lo > E
    assert ((root(2)*4+1)/5).hi < D
    assert minorant(4, 52).hi < D and minorant(4, 40).hi < D
    # Blow-ups by two of cycles of orders 8 and 10, and the limit.
    g8 = root(2)/2 + (1+root(2)+root(4+2*root(2)))/8
    g10 = root(2)/2 + (root(5+2*root(5))+root(6+2*root(5)))/10
    assert g8.hi < D and g10.lo > E
    assert (root(2)/2+Q(7, 11)).lo > E
    # p,q >= 2, p != q, moment bound for the directed orbital test.
    a, b = Q(5, 24), Q(5, 32)
    t = (a-b)/(1-a)
    p = (a-t)/(1-t)
    assert (p+(1-p)*root(1+root(1-t))).lo > E
    # Dual trace bound for the first four rows with ratio three.
    W = [[762, 641, -94, 22, -6], [-364, 546, 742, -132, 36],
         [248, -256, 459, 797, -165], [-161, 162, -172, 383, 878]]
    assert max(sum(abs(sum(a*b for a, b in zip(r, s))) for s in W)
               for r in W) <= 1003**2
    assert sum(Q(2*(r[i]+r[i+1]), 3**(i+1)*1003)
               for i, r in enumerate(W)) > E
    print('passed')


if __name__ == '__main__':
    main()
