"""Rational profile enclosure at the Schur tripod. Python 3 standard library."""
from fractions import Fraction as F
from pathlib import Path
import json
from geometric import sums, check
from ratios import Q, side, contribution

RATIOS = json.loads(Path(__file__).with_suffix(".json").read_text())
check(len(RATIOS) == 80 and all(type(x) is int for x in RATIOS), "ratio table")
T = F("1.2902427485634")
TL, TH = T-F("0.0000000000005"), T+F("0.0000000000005")
R = F("0.6688735609383")
RL, RH = R-F("0.000000000006"), R+F("0.000000000006")
EPS = F("0.000001")


def omega(r):
    return (r+1/r)/2


def factor(r):
    w = omega(r)
    return 4*r*(2+w)*(1+2*w)/(9*(1-r*r)**2)


def target(j, r=R):
    if j < len(RATIOS):
        return F(RATIOS[j], 10**13)
    w = omega(r)
    return r*(1+2*w)/(2+w) if j % 2 else r*(2+w)/(1+2*w)


def parameters():
    _, p, d = sums(RL, 100)
    q, u, _ = sums(RH, 100)
    check(factor(RL) > TH**2*p and factor(RH) < TL**2*q, "root")
    w = omega(RL)
    check(1+4*RH**2/(1-RH**2)-(1/RH-RH)/2*(1/(2+w)+2/(1+2*w)) < d/u,
          "negative derivative")
    p, q, _ = sums(R, 100)
    check((T-F("1e-13"))**2*q < factor(R) < (T+F("1e-13"))**2*p, "profile")
    for j in range(82):
        x = target(j)
        check(F("0.60") < x*(1-2*EPS) and x*(1+2*EPS) < F("0.72"),
              "ratios")
        if j >= 80:
            a, b = ((1, 2) if j % 2 else (2, 1))
            lo = RL*(a+b*omega(RH))/(b+a*omega(RL))
            hi = RH*(a+b*omega(RL))/(b+a*omega(RH))
            check(x*(1-F("2e-11")) < lo <= hi < x*(1+F("2e-11")), "variation")
    check(30*F("0.53")**88 < F("1e-20"), "left history")
    check(F("0.47")+F("0.72")**2 < 1, "ratios")
    print("Scalar equation and ratio bounds verified")


def box(n, start, pivot):
    low, high = [0]*n, [0]*n
    low[pivot] = high[pivot] = Q
    limits = []
    for j in range(n-1):
        v = [target(i) for i in range(20+j % 2, 82, 2)] if start else [target(j)]
        limits.append((min(v)*(1-2*EPS), max(v)*(1+2*EPS)))
    for j in range(pivot, n-1):
        a, b = limits[j]
        low[j+1] = (low[j]*a).__floor__()
        high[j+1] = (high[j]*b).__ceil__()
    for j in range(pivot-1, -1, -1):
        a, b = limits[j]
        low[j] = (low[j+1]/b).__floor__()
        high[j] = (high[j+1]/a).__ceil__()
    check(min(low) > 0, "positive masses")
    return low, high


def integral(n, start, pivot, cuts, floor, step):
    low, high = box(n, start, pivot)
    c = [3 if i+start == 0 else 1 for i in range(n)]
    check(min(low[i] for i in cuts) >= floor*10000, "low tail")
    check(high[-1]*5 < floor, "right cutoff")
    check(max(high[i] for i in cuts) <= Q*2, "high tail")
    ans = [0]*n
    cost = [0]*n
    b = floor
    while b < 512*Q:
        s = b
        b += b//step
        x = [s*Q//q for q in high]
        y = [-((-b*Q)//q) for q in low]
        check(min(x) > 0, "positive frequencies")
        right = [None]*n
        state = (0, -((-Q**2)//x[-1]), -Q, Q, 2*Q, 0)
        right[-1] = state
        for i in range(n-2, cuts[0], -1):
            state = side(x[i], y[i], c[i], *state[:5], 1)
            right[i] = state
        for first, mult in [(0, 1), (1, 2)]:
            state = (0, 0, 0, 0, 0, 0)
            for i in range(first, cuts[-1]+1):
                if i == first and start:
                    # Start on the same parity as the initial site of this path.
                    state = (Q**2*47//(100*y[i]), -((-Q**2)//x[i]), -Q, Q, 5*Q, 0)
                else:
                    state = side(x[i], y[i], c[i-1], *state[:5], 1, True, (24, 25))
                if i >= cuts[0]:
                    g, z = contribution(state, right[i+1], c[i], 1)
                    ans[i] += mult*(b-s)*g
                    cost[i] += mult*(b-s)*z
    margins = [F(ans[i], Q*high[i])*F("0.63661") for i in cuts]
    bounds = [F(cost[i], Q*low[i])*F("0.63663") for i in cuts]
    print("First cut", start+cuts[0], "margin in thousandths >", int(min(margins)*1000),
          "absolute bound <", int(max(bounds))+1)
    check(min(margins) > F("0.11") and max(bounds) < F("3"), "Hessian")


def samples():
    scale = 10**100
    n, m = 430, 260
    pl, ph = [scale]*n, [scale]*n
    for i in range(n-1):
        r = target(i)
        pl[i+1] = (pl[i]*r).__floor__()
        ph[i+1] = (ph[i]*r).__ceil__()
    check(min(pl) > 0, "sample range")
    c = [3]+[1]*(n-1)
    lower, upper = [0]*m, [0]*m
    base = F(6, 5)
    for k in range(-1000, 216):
        t = base**k*scale
        a, b = t.__floor__(), t.__ceil__()
        x = [a*scale//q for q in ph]
        y = [-((-b*scale)//q) for q in pl]
        lo, hi = [0]*n, [0]*n
        hi[-1] = -((-scale**2)//x[-1])
        for i in range(n-2, -1, -1):
            lo[i] = scale**2//(y[i]+c[i]*hi[i+1])
            hi[i] = -((-scale**2)//(x[i]+c[i]*lo[i+1]))
        for first, mult in [(0, 1), (1, 2)]:
            l, h = 0, 0
            for i in range(first, m):
                u, v = l+c[i]*lo[i+1], h+c[i]*hi[i+1]
                lower[i] += mult*(x[i]*u//(x[i]+u))
                upper[i] -= mult*((-y[i]*v)//(y[i]+v))
                l, h = c[i]*scale**2//(y[i]+h), -((-c[i]*scale**2)//(x[i]+l))

    def series(x, n, sign=-1):
        return sum(x*(sign*x*x)**k/(2*k+1) for k in range(n))
    pi_lo = 16*series(F(1, 5), 24)-4*series(F(1, 239), 25)
    pi_hi = 16*series(F(1, 5), 25)-4*series(F(1, 239), 24)
    check(F("0.63661") < 2/pi_hi < 2/pi_lo < F("0.63663"), "pi")
    x = F(1, 11)
    l = 2*series(x, 15, 1)
    h = l+2*x**31/(1-x*x)
    check(2*pi_lo/h > 34, "frequency error")
    a, b = 2*l/pi_hi, 2*h/pi_lo
    check(base**(-1000)*scale/min(pl[:m]) < F("1e-18"), "low sample tail")
    check(12*base**(-215) < F("1e-15"), "high sample tail")
    worst = F(0)
    for i, (l, h) in enumerate(zip(lower, upper)):
        d = 3 if i else 1
        worst = max(worst, T-a*l/(scale*d), b*h/(scale*d)-T)
    print("Sample error before tails <", (worst*10**15).__ceil__(), "/ 10^15")
    check(worst < F("3e-13"), "prices")


if __name__ == "__main__":
    parameters()
    integral(175, 0, 0, range(60), Q//10**17, 40)
    integral(128, 20, 40, range(40, 42), Q//10**5, 40)
    samples()
    print("Tripod estimates verified")
