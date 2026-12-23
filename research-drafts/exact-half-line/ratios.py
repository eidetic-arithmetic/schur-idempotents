"""Integer enclosures for the one-leaf optimizer. See ratios.tex."""
from fractions import Fraction as F
import json
from pathlib import Path
from geometric import LO, HI, check, check_path, factor, sums

Q = 10**38
RATIOS = json.loads(Path(__file__).with_suffix(".json").read_text())
check(len(RATIOS) == 161 and all(type(x) is int for x in RATIOS), "ratio table")
R = F("0.8888315313")
EPS = F(1, 10**6)


def down(p, q):
    return p*q//Q


def up(p, q):
    return -((-p*q)//Q)


def target(j, r=R):
    if j < len(RATIOS):
        return F(RATIOS[j], 10**13)
    if j % 2:
        return 2*r*r/(1+r*r)
    return (1+r*r)/2


def parameters():
    check_path()
    for i in range(163):
        a, b = target(i, LO), target(i, HI)
        check(target(i)*(1-F(9, 10**10)) <= a <= b <= target(i)*(1+F(9, 10**10)),
              "nominal ratios")
        z = target(i)
        l, h = (F("0.16"), F("0.17")) if i == 0 else (F("0.85"), F("0.91"))
        check(l < z*(1-3*EPS) and z*(1+3*EPS) < h, "ratio bounds")
    p, q, _ = sums(R)
    check(q*F("1.27470512365")**2 < factor(R) < p*F("1.27470512370")**2,
          "rational profile")
    check(20*F("0.92")**318 < F(1, 10**10), "history")


def coefficients(n, low=0):
    """Squared edge coefficient a_i on the edge from vertex i to i+1."""
    return [2 if i+low == 1 else 1 for i in range(n)]


def mass_box(n, start=0, pivot=1):
    """Outward bounds with the specified vertex normalized to mass one."""
    lo, hi = [0]*n, [0]*n
    lo[pivot] = hi[pivot] = Q

    def limits(i):
        if start == 0:
            a = b = target(i)
        else:
            # All these indices stand for matching parity indices >= 24.
            s = [target(h) for h in range(24+i % 2, 164, 2)]
            a, b = min(s), max(s)
        err = EPS*(3 if i == 0 else 2)
        return a*(1-err), b*(1+err)

    for i in range(pivot, n-1):
        a, b = limits(i+start)
        lo[i+1], hi[i+1] = (lo[i]*a).__floor__(), (hi[i]*b).__ceil__()
    for i in range(pivot-1, -1, -1):
        a, b = limits(i+start)
        if not i+start:
            lo[i], hi[i] = (lo[i+1]*a).__floor__(), (hi[i+1]*b).__ceil__()
        else:
            lo[i], hi[i] = (lo[i+1]/b).__floor__(), (hi[i+1]/a).__ceil__()
    check(min(lo) > 0, "positive masses")
    return lo, hi


def side(x, y, a, l, h, v, w, total, weight, left=False, decay=(200, 201)):
    """One step inward from message [l,h] with logarithmic derivative [v,w]."""
    l, h = a*l, a*h
    m, n = Q**2//(y+h), -((-Q**2)//(x+l))
    k, j = Q*l//(y+l), -((-Q*h)//(x+h))
    u, z = Q-up(j, Q+w), Q-down(k, Q+v)
    loss = up(j, total)
    if left:
        loss = -((-decay[1]*loss)//decay[0])
    return m, n, u, z, loss+weight*max(abs(u), abs(z)), loss


def contribution(left, right, a, weight):
    """Return a lower bound for the signed margin and upper for the absolute sum."""
    l, h, u, v, _, b = left
    m, n, w, z, _, d = right
    p, q = down(a*l, m), up(a*h, n)
    # max/min of x/(1+x)^2, endpoints and the possible maximum at 1
    x = p*Q**2//(Q+p)**2
    y = q*Q**2//(Q+q)**2
    gl = min(x, y)
    gh = Q//4 if p <= Q <= q else max(x, y)+1
    val = min(u*w, u*z, v*w, v*z)//Q
    first = down(val, gl if val >= 0 else gh)
    loss = up(gh, up(max(abs(w), abs(z)), b)+up(max(abs(u), abs(v)), d))
    return weight*first-loss, weight*gh+loss


def integrate(n, start, pivot, cuts, floor, step, decay=(200, 201),
              history=32, box=mass_box):
    low, high = box(n, start, pivot)
    c = coefficients(n, start)
    check(min(low[i] for i in cuts) >= floor*10000, "low tail")
    check(high[-1]*5 < floor, "right cutoff")
    check(max(high[i] for i in cuts) <= Q*2, "high tail")
    ans = [0]*n
    cost = [0]*n
    b = floor
    while b < 512*Q:
        s = b
        b += b//step
        xs = [s*Q//q for q in high]
        ys = [-((-b*Q)//p) for p in low]
        check(min(xs) > 0, "positive frequencies")
        right = [None]*n
        state = (0, -((-Q**2)//xs[-1]), -Q, Q, 2*Q, 0)
        right[-1] = state
        for i in range(n-2, cuts[0], -1):
            state = side(xs[i], ys[i], c[i], *state[:5], 1)
            right[i] = state
        for first in ([0, 2] if start == 0 else [0, 0]):
            state = (0, 0, 0, 0, 0, 0)
            for i in range(first, cuts[-1]+1):
                weight = 2 if i+start == 0 else 1
                if i == 0 and start:
                    # Prior history is arbitrary. Start at an even vertex.
                    state = (Q**2*2//(25*ys[0]), -((-Q**2)//xs[0]), -Q, Q, history*Q, 0)
                else:
                    state = side(xs[i], ys[i], c[i-1], *state[:5], weight, True, decay)
                if i >= cuts[0]:
                    g, z = contribution(state, right[i+1], c[i], weight)
                    ans[i] += down(b-s, g)
                    cost[i] += up(b-s, z)
    return [(F(ans[i], high[i])*F("0.63661"), F(cost[i], low[i])*F("0.63663"))
            for i in cuts]


def test_hessian(step=40):
    for n, start, pivot, cuts, tiny in [
            (308, 0, 1, range(102), Q//10**10),
            (240, 24, 78, range(78, 80), Q//10**5)]:
        vals = integrate(n, start, pivot, cuts, tiny, step)
        check(min(x for x, _ in vals) > F("0.18"), "finite integral margin")
        check(max(y for _, y in vals) < F("2.4"), "absolute integral")
        print(f"Integral estimates at start {start}, margin > 0.18 and absolute sum < 2.4")


def sample_constant():
    # atan(x) for x=1/5, 1/239 by the alternating series
    def series(x, n, alternating=True):
        sign = -1 if alternating else 1
        return sum(x*(sign*x*x)**k/(2*k+1) for k in range(n))

    a, b = F(1, 5), F(1, 239)
    pl = 16*series(a, 24)-4*series(b, 25)
    ph = 16*series(a, 25)-4*series(b, 24)
    check(F("0.63661") < 2/ph < 2/pl < F("0.63663"), "pi")
    x = F(1, 9)
    l = 2*series(x, 14, False)  # log(5/4)
    h = l+2*x**29/(1-x*x)
    check(2*pl/h > 28, "frequency error")
    return 2*l/ph, 2*h/pl


def samples():
    """Bound the trace derivatives for the rational reference profile."""
    scale = 10**120
    n, m = 1200, 800
    pl = [scale]*n
    ph = [scale]*n
    pl[0], ph[0] = (scale*target(0)).__floor__(), (scale*target(0)).__ceil__()
    for i in range(1, n-1):
        r = target(i)
        pl[i+1] = (pl[i]*r).__floor__()
        ph[i+1] = (ph[i]*r).__ceil__()
    check(min(pl) > 0, "sample range")
    c = coefficients(n)
    lower = [0]*m
    upper = [0]*m
    base = F(5, 4)
    for k in range(-620, 141):
        t = base**k*scale
        a, b = t.__floor__(), t.__ceil__()
        # x[i]/scale <= base**k / p_i <= y[i]/scale
        x = [a*scale//q for q in ph]
        y = [-((-b*scale)//q) for q in pl]
        lo, hi = [0]*n, [0]*n
        hi[-1] = -((-scale**2)//x[-1])
        for i in range(n-2, -1, -1):
            lo[i] = scale**2//(y[i]+c[i]*hi[i+1])
            hi[i] = -((-scale**2)//(x[i]+c[i]*lo[i+1]))
        for start in (0, 2):
            l, h = 0, 0
            for i in range(start, m):
                u = l+c[i]*lo[i+1]
                v = h+c[i]*hi[i+1]
                # x z/(x+z) increases in both arguments
                lower[i] += x[i]*u//(x[i]+u)
                upper[i] -= (-y[i]*v)//(y[i]+v)
                l, h = c[i]*scale**2//(y[i]+h), -((-c[i]*scale**2)//(x[i]+l))
    a, b = sample_constant()
    check(base**(-620)*scale/min(pl[:m]) < F(1, 10**15), "low sample tail")
    check(10*base**(-140) < F(1, 10**12), "high sample tail")
    worst = F(0)
    for i, (l, h) in enumerate(zip(lower, upper)):
        d = 1 if i < 2 else 2
        u, v = a*l/scale, b*h/scale
        worst = max(worst, d*F("1.27470512368")-u, v-d*F("1.27470512367"))
    print("sample error before tails <", (worst*10**13).__ceil__(), "/ 10^13")
    check(worst < F(9, 10**10), "trace derivatives")


if __name__ == "__main__":
    parameters()
    test_hessian()
    samples()
    print("Ratio estimates verified")
