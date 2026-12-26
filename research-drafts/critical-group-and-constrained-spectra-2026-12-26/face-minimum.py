"""Exact moment comparison for the face minima. See face-minimum.tex."""
from flint import ctx, arb
from sys import stdin
ctx.prec = 256

# Double Hermite nodes in units of 10^-9. Simple nodes added below.
NODES = {
    13: [116232730, 1005957007, 2581580452, 4482146721, 6272258987,
         7541824103],
    19: [48417373, 425306905, 1195291078, 2176870382, 3374840901,
         4653446264, 5813631199, 6859656438, 7618579856, 8114094020],
    20: [195757334, 795606893, 1679897315, 2825101848, 4061598069,
         5379461355, 6490219170, 7393590496, 7968904216],
}


def poly(n):
    # Explicitly use the same ball twice for all repeated nodes.
    xs = [] if n%2 else [arb(0)]
    for h in NODES[n]:
        assert 0 < h < 9*10**9
        xs += [arb(h)/10**9]*2
    if n != 19:
        xs.append(arb(9))
    vals = [(1+(1-x/9).sqrt()).sqrt() for x in xs]
    newton = [vals[0]]
    for k in range(1, len(xs)):
        ys = []
        for i in range(len(xs)-k):
            x, y = xs[i], xs[i+k]
            if x is y:
                assert k == 1
                ys.append(-1/(36*vals[i]*(1-x/9).sqrt()))
            else:
                assert y > x
                ys.append((vals[i+1]-vals[i])/(y-x))
        vals = ys
        newton.append(vals[0])

    # Multiply by z in the basis B_{2j}(sqrt(z)).
    # z B_0=B_2+3 B_0, z B_2=B_4+4 B_2+6 B_0,
    # z B_{2j}=B_{2j+2}+4 B_{2j}+4 B_{2j-2} thereafter.
    p = [newton[-1]]
    for k in range(len(xs)-2, -1, -1):
        q = [newton[k]]+[arb(0)]*len(p)
        for j, a in enumerate(p):
            q[j+1] += a
            q[j] += (4-(j == 0)-xs[k])*a
            if j:
                q[j-1] += (4+2*(j == 1))*a
        p = q
    assert all(a < 0 for a in p[1:])
    return p


def bound(p, counts):
    assert len(p) == 1+len(counts)
    return p[0]+sum(a*b for a, b in zip(p[1:], counts))

if __name__ == "__main__":
    lower, upper, odd = map(poly, (20, 19, 13))
    data = {}
    for line in stdin:
        k, *w = map(int, line.split())
        assert all(0 <= a <= 3 * 2**(2*j+1) for j, a in enumerate(w))
        assert k not in data
        data[k] = w
    assert set(data) == set(range(-1, 16)) - {1}
    assert data[-1] == 8*[0]+[24, 24, 180, 708]
    assert bound(odd, data[-1]) > arb('1.33800217')
    for k, w in sorted(data.items()):
        if k < 0:
            continue
        lo, hi = bound(lower, w), bound(upper, w)
        print(k, lo.str(13), hi.str(13))
        assert w[:8] == [0]*5+[6, 6, 12]
        if k == 3:
            assert w[8] == 42
            assert lo > arb('1.33800037') and hi < arb('1.33800054')
        else:
            assert w[8] == 24 and lo > arb('1.33800060')
            if k == 0:
                assert lo > arb('1.33800069') and hi < arb('1.33800081')
    print('Verified both face minima.')
