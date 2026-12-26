"""Scalar bounds and the upper certificate for lambda in sided-high.tex.

Run with NumPy, SciPy and python-flint. Numerical optimization only
produces the vectors for the integer residual test.
"""
from flint import arb, ctx
import numpy as np
from scipy.linalg.lapack import dgejsv
from scipy.optimize import root


def check(value, name):
    if not value:
        raise ArithmeticError(name)


def price(n):
    q = (arb(n)/1000)**2
    total = sum(q**k*(1+q**(2*k+1))/(1-q**(2*k+1))**2 for k in range(100))
    total += arb(0, 2*q**100/(1-q))
    return (2*(1+q)/(1-q)**2/total).sqrt()


def scalars():
    t = arb(1278215)/10**6
    h = arb(1275)/1000
    check(price(740) > arb(1282407)/10**6, "lower r cutoff")
    check(price(804) < t, "upper r cutoff")
    check((-(t/h).acosh()*4).exp() < arb(753)/1000, "decay rate")
    for j, c in enumerate([340, 327, 315, 302, 288]):
        check(1-(-(price(748+8*j)/h).acosh()*4).exp() > arb(c)/1000,
              "cut on strip "+str(j))

    # Means of (2+A+2 cos x)^a for a = +/- 1/2.
    A = arb(88)/10000
    m = 2+A

    def mean(a):
        acc = arb(0)
        term = arb(1)
        for j in range(4000):
            acc += term
            term *= (a-2*j)*(a-2*j-1) / ((j+1)**2*m**2)
        acc += arb(0, (4/m**2)**4000/(1-4/m**2))
        return acc*m**a

    Y = mean(arb(1)/2)
    G = mean(-arb(1)/2)
    scale = (1-A*G/Y).sqrt()
    H = scale*Y
    B = G/scale
    c = arb(275)/1000
    for k in range(7250, 7530):
        u = arb(2*k+1, 1)/20000
        f = (u.log()/4).cosh()
        check(t > H*f and B/f > t, "signs")
        gain = (t-H*f)*(1+1/u.sqrt())
        penalty = (B/f-t)*c*(u-1+c)/((1-c)*u)
        check(gain-penalty > arb(3)/10000, "tilted Gram inequality")
    print("Checked price endpoints, cut constants and Fourier bounds.")


def arm_bound():
    # The column graph has a path of length 66 and one extra leaf.
    # Multiply the last 15 edges on either arm by 1.002.
    n, length = 33, 15
    mask = np.zeros((2*n+1, 2*n+2), dtype=int)
    for i in range(2*n):
        mask[i, i:i+2] = 1000+2*int(abs(2*i+1-2*n) > 2*(n-length))
    mask[-1, [n, -1]] = 1000

    def trial(x, get_vectors=False):
        z = np.exp(x)
        p = np.r_[z[2*n-1::-2], 1., z[1:2*n:2], z[-1]]
        w = np.r_[z[2*n-2::-2], z[:2*n:2], z[-2]]
        weighted = np.sqrt(p[:, None]*w)*mask.T/1000
        m = len(w)
        s, u, v, _, _, info = dgejsv(weighted, joba=0, jobr=0,
                                       lwork=2*len(p)+6*m+2*m**2)
        check(info == 0, "SVD proposal")
        columns = u*np.sqrt(s/p[:, None])
        rows = v*np.sqrt(s/w[:, None])
        if get_vectors:
            return rows, columns
        g = np.einsum('ij,ij->i', columns, columns)
        f = np.einsum('ij,ij->i', rows, rows)
        return np.r_[g[n+1:], f[n:]]-g[n]

    x0 = np.r_[np.log(.75)*np.arange(1., 2*n+1.), -.8, -1.5]
    r, c = trial(root(trial, x0).x, True)
    unit = 10**12
    rows = [[round(float(z)*unit) for z in row] for row in r]
    columns = [[round(float(z)*unit) for z in col] for col in c]
    row_cost = [sum(z*z for z in row) for row in rows]
    col_cost = [sum(z*z for z in col) for col in columns]
    for i, row in enumerate(rows):
        for j, col in enumerate(columns):
            target = int(mask[i, j])*(unit**2//1000)
            error = abs(target-sum(x*y for x, y in zip(row, col)))
            row_cost[i] += error
            col_cost[j] += error
    check(max(row_cost+col_cost)*10**6 < 1282407*unit**2, "arm cost")
    check(1002*(arb.pi()/60).cos() > 1000, "angular overlap")
    check(1002*4/arb.pi() < arb(1282407)/1000, "outer arms")
    print("Checked lambda < 1.282407 by integer residuals and angular overlap.")


if __name__ == "__main__":
    ctx.prec = 128
    scalars()
    arm_bound()
