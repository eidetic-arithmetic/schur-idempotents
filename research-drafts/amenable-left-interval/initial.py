"""Small comparisons in initial.tex. Standard library."""
from fractions import Fraction as Q
from imbalance import root, Box
from honeycomb import minorant


def main():
    assert __debug__
    s = 3/root(5)
    # Unequal directional degrees 2 <= p < q.
    a, b = Q(5, 24), Q(7, 48)
    t = (a-b)/(1-a)
    w = (a-t)/(1-t)
    assert (w+(1-w)*root(1+root(1-t))).lo > s.hi
    # Four-row trace dual used in honeycomb.py.
    r = [(762, 641), (546, 742), (459, 797), (383, 878)]
    assert sum(Q(2*(i+j), 1003*3**(h+1)) for h, (i, j) in enumerate(r)) > s.hi
    # Lower cutoffs in degrees four to six.
    assert minorant(4, 32).lo > s.hi and minorant(5, 95).lo > s.hi
    assert (root(2)-(root(2)-1)/6).lo > s.hi
    pi = Box(Q(314159, 100000), Q(314160, 100000))
    for m in (14, 16):
        x = pi/(2*m)
        y = x*x
        cos = 1-y/2+y*y/24 - Box(0, (y*y*y/720).hi)
        sin = x*(1-y/6+y*y/120 - Box(0, (y*y*y/5040).hi))
        cost = root(2)/2+cos/(m*sin)
        assert (cost.hi < s.lo if m == 14 else cost.lo > s.hi)
    print('passed')


if __name__ == '__main__':
    main()
