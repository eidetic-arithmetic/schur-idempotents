"""Signed rank-one trial for the endpoint compression bound."""
from fractions import Fraction as Q

p_digits = (131,538,1149,2002,3160,4712,6772,9479,12978,17395,22746,
            28749,34380,36793,28355,10328,7651,5709,4246,3136,2292,
            1650,1163,796,521,319,174,76,17)
w_digits = (301,804,1524,2511,3843,5618,7961,11015,14918,19746,25391,
            31255,35549,33458,11051,8604,6497,4866,3615,2660,1931,
            1377,957,641,406,235,116,39)
p = [Q(x,10000) for x in p_digits]
w = [Q(x,10000) for x in w_digits]
q = Q(769,1000)
t = Q(127516,100000)
g = [q**k for k in range(14,-1,-1)] + [Q(0)]*14

def count(x):
    pivot, u, last = Q(1), Q(0), Q(1)
    neg = 0
    for i,wi in enumerate(w):
        u = g[i]-g[i+1]+p[i]*u/pivot
        pivot = p[i]+p[i+1]-x*x/wi - (p[i]**2/pivot if i else 0)
        assert pivot
        neg += pivot < 0
        last -= u*u/pivot
    assert last
    return neg + (last < 0)

digits = (18,72,158,242,333,514,675,845,1180,1398,1778,2273,2613,
          3407,3865,4898,5679,6985,8211,10045,11752,14793,16929,
          22046,29207,38337,49776,64026)
assert len(p) == len(g) == len(w)+1 == len(digits)+1
assert sum(gi*gi/pi for gi,pi in zip(g,p)) < 1
for k,r in enumerate(digits):
    assert count(Q(r,10000)) == k
upper = t*(sum(w)+sum(p)+q**30/(1-q*q)) - 2*Q(sum(digits),10000)
lower = (1-q)/(1+q)/t/(1-Q(458,1000)*q)
assert upper < Q(1347,1000)
assert lower > Q(158,1000)
print("checked 28 eigenvalue bounds and compression constants")
