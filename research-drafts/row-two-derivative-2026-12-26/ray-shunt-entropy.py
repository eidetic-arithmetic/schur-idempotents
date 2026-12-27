"""Check only the bare coefficient bounds in ray-shunt-entropy.md."""
from fractions import Fraction as F
from math import ceil, cos, floor, pi

S = 10**15
P = 128
rho = F(9, 10)
rmin = F(873, 1000)
rmax = F(877, 1000)
cut = 120
tmin, tmax = F(1275, 1000), F(127516, 100000)
params = [(F(8, 100), F(123, 100)), (F(1, 10), F(5, 4)),
          (F(12, 100), F(133, 100))]
assert rmin**2 < F(763, 1000) < F(769, 1000) < rmax**2
assert rmax**3 < F(68, 100) and tmax / rmin**2 < 2
assert 4*F(68, 100)**cut/(1-F(68, 100)) < F(1, S)
assert 4*(F(68, 100)/rho)**cut/(1-F(68, 100)/rho) < F(1, 10**11)
assert sum(F(1, 4)**i / [1, 1, 2, 6, 24][i] for i in range(5)) + F(1, 4)**5/100 < F(1000, 778)


def envelope(lo, hi):
    """Upper bounds for -V_n and lower bounds for (sym G_0)_n."""
    a = [0]
    b = [0]*cut
    total = 0
    for n in reversed(range(cut)):
        total += floor(S*lo**(2*n)*(1-lo**2)/(1-lo**(4*n+2)))
        b[n] = F(floor(tmin*total*(hi**n+hi**(-n))/4), S)
    for n in range(1, cut):
        coeff = tmax*(1-hi**2)**2*hi**(3*n-2)*(1+hi**(2*n))
        a.append(ceil(S*coeff/(2*(1-hi**(4*n-2))*(1-hi**(4*n+2)))))
    return a, b


def inverse_bound(a, alpha):
    """The floating guess has to pass an integer supersolution test."""
    diag = int((tmin+alpha)*S)
    assert F(diag, S) == tmin+alpha
    assert diag-sum(c*(rho**n+rho**(-n)) for n, c in enumerate(a)) > S//20
    row = [0]*P
    for n, c in enumerate(a):
        row[n % P] += c
        row[-n % P] += c
    assert diag-sum(row) > S//20
    trig = [cos(2*pi*j/P) for j in range(P)]
    guess = [S*S/(diag-sum(c*trig[j*n % P] for n, c in enumerate(row)))
             for j in range(P)]
    u = [ceil(sum(c*trig[j*n % P] for j, c in enumerate(guess))/P)+10000
         for n in range(P)]
    assert min(u) > 0
    for j in range(P):
        cost = sum(c*u[(j-n) % P] for n, c in enumerate(row))
        assert diag*u[j] >= (j == 0)*S*S + cost + max(u)
    return [F(c, S) for c in u]


def margin(lo, hi, a, b, alpha, ell, reserve):
    om = (1+lo**2)/(2*(1-lo**2))
    upper = (1+hi**2)/(2*(1-hi**2))
    assert 0 <= reserve < (1-1/om)**2
    v = alpha*((1-reserve)*om-1/om)/2
    assert v > 0
    u = inverse_bound(a, alpha)
    assert u[0] < 2 and ell**2*2 + alpha*upper < 5
    # N_n <= 5 rho^n at and beyond P/2.
    loss = 25*rho**P/(2*v*(1-rho**2))
    for j in range(P//2):
        N = ell**2*u[j] - (2*ell-1)*b[j] + alpha*upper*hi**j
        if j == 0:
            loss += N
        else:
            r = max(F(778, 1000)**j, min(1, N/(2*v)))
            loss += 2*max(0, r*(N-v*r))
    return v-loss


def check():
    worst = [1]*len(params)
    extra = [1]*len(params)
    reserves = [F(3, 100), F(6, 100), F(1, 10)]
    for i in range(40):
        lo = rmin+F(i, 10000)
        hi = lo+F(1, 10000)
        a, b = envelope(lo, hi)
        for j, pair in enumerate(params):
            worst[j] = min(worst[j], margin(lo, hi, a, b, *pair, 0))
            extra[j] = min(extra[j], margin(lo, hi, a, b, *pair, reserves[j]))
    assert hi == rmax
    print("Lower bounds in millionths", [floor(gap*10**6) for gap in worst])
    assert all(gap > F(k, 1000) for gap, k in zip(worst, (13, 31, 43)))
    print("With entropy reserve", [floor(gap*10**6) for gap in extra])
    assert min(extra) > 0


if __name__ == "__main__":
    check()
