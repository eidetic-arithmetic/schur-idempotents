"""Enclose the inverse of the three price derivatives on the geometric line.
Run with NumPy and python-flint. See ray-linear.md for all error bounds.
"""
from flint import arb, arb_poly, ctx
import numpy as np

ctx.prec = 224
N, M, B = 192, 420, 157
beta = arb(23)/20


def check(condition):
    if not condition:
        raise ArithmeticError("linear response certificate")


def critical():
    def F(x):
        return ((1-x)*sum(x**j/(1-x**(2*j+1)) for j in range(500))
                + arb(0, 2*x**500))/2
    a = arb("0.76806244862598497233994275942600164688342424468611")
    b = a + arb("1e-50")
    check(F(a) < 1 and F(b) > 1)
    return a.union(b)


def jacobian():
    q = critical()
    d = 2*q/(1+q)
    p = [q**i for i in range(M+1)] + [q**i for i in range(-M, 0)]
    iv = [1/(x*x) for x in p]
    d1 = 1/d
    h = arb(1)/16
    coef = 2*h/arb.pi()
    a = [[[arb(0)]*(2*N+1) for _ in range(3)] for _ in range(3)]
    for j in range(-1280, 1281):
        s = (h*j).exp()
        s2 = s*s
        freq = [s2*u for u in iv]

        # Enclose the omitted left and right inputs by monotonicity.
        l, u = d*(1-q)/q, d/q
        for i in range(-M, -N):
            l = 1/(q*(d1+1/(freq[i]+l)))
            u = 1/(q*(d1+1/(freq[i]+u)))
        left = l.union(u)
        l, u = arb(0), d
        for i in range(M, N+1, -1):
            l = 1/(d1+1/(q*(freq[i]+l)))
            u = 1/(d1+1/(q*(freq[i]+u)))
        right = l.union(u)
        backward = []
        for i in range(-N, 1):
            backward.append(d/(d+freq[i]+left))
            left = 1/(q*(d1+1/(freq[i]+left)))
            if i == -1:
                left0 = left
        forward = []
        for i in range(N+1, 0, -1):
            forward.append(d/(d+q*(freq[i]+right)))
            if i == 1:
                right1 = right
            right = 1/(d1+1/(q*(freq[i]+right)))
        g0 = 1/(left0+s2+right)
        g1 = 1/(q*(left+freq[1]+right1))
        # The two regressions must give the same off-diagonal entry.
        check((g0*forward[-1]).overlaps(g1*backward[-1]))
        for is_edge in (False, True):
            g = [None]*(2*N+2)
            g[0] = g0*(1-forward[-1]) if is_edge else g0
            g[1] = -g1*(1-backward[-1]) if is_edge else g0*forward[-1]
            for i in range(1, N+1):
                g[-i] = g[1-i]*backward[-1-i]
                g[i+1] = g[i]*forward[-1-i]
            for i in range(-N, N+1):
                x, z = g[i]-g[i+1], g[i]
                weight = coef*s*p[i]
                term_d, term_e = x*x*weight, z*z*weight
                term_scale = d*term_d-freq[i]*term_e if i else arb(0)
                for k, increment in enumerate((term_scale, term_d, term_e)):
                    if is_edge:
                        a[1][k][i] += increment
                    else:
                        a[0][k][i] += s2*increment
                        a[2][k][i] += increment
    for row in a:
        for col in row:
            for i in range(-N, N+1):
                col[i] += arb(0, arb("1e-28"))
        col = row[0]
        for i in range(-1, -N-1, -1):
            col[i] = -sum(col[k] for k in range(-N, i+1))
        for i in range(N+1):
            col[i] = sum(col[k] for k in range(i+1, N+1))
    return [[arb_poly(c[-N:]+c[:N+1]) for c in row] for row in a]


def inverse_trial(J):
    # The trial itself need not be accurate. Its residual is checked with balls.
    b = 1.069
    count = 1024
    a = np.zeros((count, 3, 3))
    for i in range(3):
        for j in range(3):
            for k in range(-N, N+1):
                a[k,i,j] = float(J[i][j][N+k].mid())*b**k
    u = np.fft.ifft(np.linalg.inv(np.fft.fft(a,axis=0)),axis=0).real
    return [[arb_poly([arb(float(u[k,i,j]/b**k)) for k in range(-B, B+1)])
             for j in range(3)] for i in range(3)]


def norm(f, shift):
    return sum(abs(f[k])*beta**max(0,k-shift) for k in range(len(f)))


def verify(J):
    U = inverse_trial(J)
    unit = arb_poly([0]*(B+N)+[1])
    u = arb(0)
    for row in U:
        u = u.max(sum(norm(v,B) for v in row))
    err = arb(0)
    for i in range(3):
        e = sum(norm(sum(U[i][k]*J[k][j] for k in range(3))
                     - (unit if i == j else 0),B+N) for j in range(3))
        err = err.max(e)
    err += u*arb("1e-9")
    check(err < arb("0.0005"))
    h = U[2][2]
    z = max(norm(U[i][2],B).upper() for i in range(3))
    delta = z*err/(1-err)
    diag = h[B]
    off = norm(h,B)-abs(diag)
    pos = sum(h[k].max(0) for k in range(2*B+1) if k != B)
    print('inverse norm, residual, last column error', u, err, delta)
    print('last diagonal, weighted off-diagonal, positive off-diagonal',diag, off, pos)
    check(u/(1-err) < 4000)
    check(diag-delta > 5 and diag+delta < 6)
    check(off+delta < 4 and pos+delta < arb("0.05"))
    print("PASS")


if __name__ == "__main__":
    verify(jacobian())
