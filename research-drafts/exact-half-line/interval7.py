"""Exact certificate checks for an interval of Schur norms. See interval7.tex."""
import json
import lzma
import os
from pathlib import Path

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

from flint import fmpz_mat as Mat, fmpz_poly as Poly
import numpy as np


S = 10**12
G = 10**10
J = 10**14
LOW = 1284075500000
HIGH = 1284075740000


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def mask(last, marks, scale=1):
    """Even spine sites are rows, ordered from the root, then the pendants."""
    r = list(range(0, last+1, 2))+[-1-j for j in marks if j % 2]
    c = list(range(1, last+1, 2))+[-1-j for j in marks if not j % 2]
    d = np.zeros((len(r), len(c)), dtype=np.int64)
    for j in range(last):
        d[(j+1)//2, j//2] = scale
    for j in marks:
        if j % 2:
            d[r.index(-1-j), c.index(j)] = scale
        else:
            d[r.index(j), c.index(-1-j)] = scale
    return d


A = mask(55, [3], G)
for j in range(3, 55):
    A[(j+1)//2, j//2] = G*1000064//1000000
B = mask(58, [5+7*j for j in range(8)])
check((G*1000064) % 1000000 == 0, "exact edge scale")


def rounded(x, scale):
    y = np.rint(x*scale)
    check(np.isfinite(y).all() and abs(y).max() < 2**62, "integer trial")
    return y.astype(np.int64)


def diag(d):
    a = Mat(len(d), len(d))
    for i, x in enumerate(d):
        a[i, i] = int(x)
    return a


def positive(H, scale):
    """An integer congruence to a strictly diagonally dominant matrix."""
    n = H.nrows()
    check(H == H.transpose(), "symmetric")
    t = np.array(H.tolist(), dtype=float)/float(scale)
    k = Mat(rounded(np.linalg.inv(np.linalg.cholesky(t)), 10**11).tolist())
    z = (k*H*k.transpose()).tolist()
    check(all(2*row[i] > sum(map(abs, row)) for i, row in enumerate(z)),
          "strict positivity")


def upper(x, data, limit, mask=None, level=None):
    """Apply the positive block tests of ports.tex, Lemma 3.1."""
    bmask = B if mask is None else mask
    level = HIGH if level is None else level
    m, n = bmask.shape
    check(len(x) == 5 and min(x) >= 0 and sum(x[:3]) == S, "point")
    check(len(data) == m+n+3*m and min(data[:m+n]) > 0, "upper data")
    r, c = data[:m], data[m:m+n]
    w = x[:3]
    v = Mat(m, 3, data[m+n:])
    check(v.tolist()[0] == [S]*3, "port coefficients")
    d = diag(r)*S**2
    positive(d-v*diag(w)*v.transpose(), S**3)
    # Round w_i(1-z_i) UP at the same scale. This decreases W.
    e = [w[0]]
    for a, b in zip(w[1:], x[3:]):
        e.append(-((-a*a)//(a+b)) if a+b else 0)
    W = d-v*diag(e)*v.transpose()
    b = Mat(bmask.tolist())
    H = b.transpose()*W*b
    # A trial for the free off-diagonal block. Only integers are tested.
    t = np.array(H.tolist(), dtype=float)/float(S**3)
    t -= (bmask.T@bmask)*2e-8
    s = np.sqrt(np.array(c, dtype=float)/S)
    lam, U = np.linalg.eigh(s[:, None]*t*s)
    p = rounded(((U*np.sqrt(abs(lam)))@U.T)*s/s[:, None], S)
    P = Mat(p.tolist())
    h1 = H.tolist()
    h2 = (P*S**2).tolist()
    h3 = (P.transpose()*S**2).tolist()
    h4 = (diag(c)*S**2).tolist()
    positive(Mat([a+b for a, b in zip(h1+h3, h2+h4)]), S**3)
    check(level*sum(data[:m+n])-2*S*sum(P[i,i] for i in range(n)) <= limit*S, "upper value")


# The rational function basis in y is 1, u, u^2, v, v^2 where
# u=45y/(100+45y) and v=y/(100+y).
I = Poly([0, 1])
D1 = 100+45*I
D2 = 100+I
DEN = D1**2*D2**2
BASIS = [DEN, 45*I*D1*D2**2, (45*I*D2)**2, I*D1**2*D2, (I*D1)**2]


def nonnegative(p, depth=0):
    """Prove nonnegativity on the nonnegative half-line by subdivision."""
    if not p:
        return
    a = p.coeffs()
    if min(a) >= 0:
        return
    check(depth < 80 and a[0] >= 0 and a[-1] >= 0, "polynomial bound")
    if not a[0]:
        nonnegative(Poly(a[1:]), depth)
        return
    # Rescale a split about the geometric mean of root moduli.
    n = len(a)-1
    shift = (int(a[0]).bit_length()-int(a[-1]).bit_length())//n
    if shift:
        a = [c << (i*shift-min(0, n*shift)) for i, c in enumerate(a)]
    # Test p(1+y) and reversed p at 1+y, covering both sides of 1.
    nonnegative(Poly(a)(1+I), depth+1)
    nonnegative(Poly(a[::-1])(1+I), depth+1)


def symmetric(data, n, level=LOW):
    check(len(data) == n*(n-1)//2, "triangular data")
    z = np.zeros((n, n), dtype=np.int64)
    z[np.triu_indices(n, 1)] = data
    z = z+z.T
    check((level*G) % S == 0, "exact diagonal")
    np.fill_diagonal(z, level*G//S)
    return z


def lower(Xdata, Ydata, coeff, forms, level=LOW, mask=None):
    """Verify a Gram, a rational minorant and all listed linear forms."""
    amask = A if mask is None else mask
    m, n = amask.shape
    check(m == n+1 and len(coeff) == 5, "lower data")
    X, Y = symmetric(Xdata, m, level), symmetric(Ydata, n, level)
    # Simultaneously reduce the non-root blocks nearly to diagonal form.
    q = np.linalg.inv(np.linalg.cholesky(X[1:, 1:]/G)).T
    r = np.linalg.inv(np.linalg.cholesky(Y/G)).T
    u, _, vt = np.linalg.svd(q.T@(amask[1:]/G)@r)
    Q = Mat(rounded(q@u, J).tolist())
    R = Mat(rounded(r@vt.T, J).tolist())
    D = (Q.transpose()*Mat(X[1:, 1:].tolist())*Q).tolist()
    E = (R.transpose()*Mat(Y.tolist())*R).tolist()
    W = (Q.transpose()*Mat(amask[1:].tolist())*R).tolist()
    WT = list(zip(*W))
    a = (Mat(X[:1, 1:].tolist())*Q*J).tolist()[0]
    b = (Mat(amask[:1].tolist())*R*J).tolist()[0]
    # The congruence uses J on the root. Pay for off-diagonal entries
    # at full size, including when the cross block is multiplied by sqrt(z).
    def reduced(row, cross, i):
        return 2*row[i]-sum(map(abs, row))-sum(map(abs, cross))+abs(cross[i])

    num = Poly([int(X[0, 0])*J**2])
    den = Poly([1])
    for i in range(n):
        d, e, h = reduced(D[i], W[i], i), reduced(E[i], WT[i], i), W[i][i]
        check(d > 0 and e > 0 and d*e > h*h, "positive diagonal pair")
        l, r1 = a[i], b[i]
        div = Poly([d*e, d*e-h*h])
        term = Poly([e*l*l, e*l*l+d*r1*r1-2*l*r1*h])
        num, den = num*div-term*den, den*div
    check(num.degree() == n and num[n] > 0, "positive root at z=1")
    f = sum(c*g for c, g in zip(coeff, BASIS))
    nonnegative(num*DEN*S-den*f*(G*J**2))
    for h in forms:
        check(len(h) == 5 and h[0] <= coeff[0], "form at zero")
        for i in (1, 2):
            nonnegative(f-DEN*Poly([h[i], h[i+2]]))


def swap(x):
    return [x[i] for i in (0, 2, 1, 4, 3)]


def bounds(uppers):
    """Add the free coordinate rays and interchangeable atoms."""
    x0, _, b0 = uppers[0]
    check(x0 == [S, 0, 0, 0, 0], "initial point")
    pts = [[S*int(i == j) for j in range(5)] for i in range(5)]
    costs = [b0, b0, b0, 0, 0]
    for x, _, b in uppers[1:]:
        pts.extend([x, swap(x)])
        costs.extend([b, b])
    return pts, costs


def lower_forms(lowers):
    """For a lower form one can also interchange the two atoms."""
    return [a for _, _, _, forms in lowers for h in forms for a in (h, swap(h))]


def parity(pts, cells, dim):
    """Check the cover recursively, restricting to the last coordinate face."""
    if dim == 1:
        check(len(cells) % 2 == 1, "odd multiplicity")
        return
    odd = set()
    for cell in cells:
        for i in range(dim):
            key = cell[:i]+cell[i+1:]
            if key in odd:
                odd.remove(key)
            else:
                odd.add(key)
    boundary = []
    for facet in odd:
        if all(pts[j][dim-1] == 0 for j in facet):
            boundary.append(facet)
        else:
            check(any(all(pts[j][k] == 0 for j in facet) for k in range(dim-1)),
                  "unmatched interior facet")
    parity(pts, boundary, dim-1)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cover(pts, costs, forms, rows):
    cells = []
    for row in rows:
        check(len(row) >= 7 and len(row) % 2, "cell data")
        cell = tuple(row[:5])
        check(0 <= cell[0] and cell[-1] < len(pts) and tuple(sorted(cell)) == cell,
              "vertex indices")
        check(Mat([pts[j] for j in cell]).det() != 0, "independent rays")
        coeff = [0]*5
        mass = 0
        for j, w in zip(row[5::2], row[6::2]):
            check(0 <= j < len(forms) and w > 0, "combination")
            mass += w
            coeff = [a+w*b for a, b in zip(coeff, forms[j])]
        for j in cell:
            check(dot(pts[j], coeff) >= S*mass*costs[j], "cone inequality")
        cells.append(cell)
    parity(pts, cells, 5)


def read(file):
    def reject(_):
        raise ValueError("non-integer")

    with lzma.open(file, "rt") as stream:
        data = json.load(stream, parse_float=reject, parse_constant=reject)

    def integral(a):
        return type(a) is int or (type(a) is list and all(map(integral, a)))

    check(integral(data), "integer data")
    return data


def verify(file, mask_a=A, mask_b=B, low=LOW, high=HIGH):
    uppers, lowers, rows = read(file)
    print(f"Checking {len(uppers)} upper bounds")
    for data in uppers:
        upper(*data, mask=mask_b, level=high)
    print(f"Checking {len(lowers)} lower Grams")
    for data in lowers:
        lower(*data, mask=mask_a, level=low)
    pts, costs = bounds(uppers)
    forms = lower_forms(lowers)
    print(f"Checking {len(rows)} cones with {len(forms)} available forms")
    cover(pts, costs, forms, rows)
    print("Verified all cone inequalities and coverage")


if __name__ == "__main__":
    verify(Path(__file__).with_suffix(".json.xz"))
