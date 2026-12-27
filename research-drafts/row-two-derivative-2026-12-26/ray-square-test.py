"""Price-only tangent test. Run with Python 3 and python-flint."""
from flint import arb, ctx

ctx.prec = 180
N = 20
r = arb(3) / 2
zero = arb(0)
q = arb('0.768062448625985 +/- 1e-15')


def coefficients(x):
    end = 500
    b = [zero] * (end + 1)
    b[end] = arb("0 +/- 1e-54")
    for k in reversed(range(end)):
        b[k] = b[k+1] + (1-x)*x**k / (2*(1-x**(2*k+1)))
    return b


assert coefficients(arb("0.768062448625984"))[0] < 1
assert coefficients(arb("0.768062448625986"))[0] > 1
b = coefficients(q)
indices = range(1, N+1)
c = [zero] + [q**n / (1-q**(2*n)) for n in indices]


def convolution(x, n):
    value = sum(x**k * b[abs(k)] * b[abs(k+n)] for k in range(-440,441))
    return value + arb("0 +/- 1e-19")


def impose(f, u, v):
    a = -sum(f[n]*u[n] for n in range(3,N+1))
    d = -sum(f[n]*v[n] for n in range(3,N+1))
    det = u[1]*v[2]-u[2]*v[1]
    assert abs(det) > arb(".001")
    f[1] = (a*v[2]-d*u[2])/det
    f[2] = (d*u[1]-a*v[1])/det


e = [zero]*3 + [arb(k)/100000 for k in (
    11119, 9754, 5751, 2227, -75, -1265, -1695, -1696, -1498,
    -1236, -979, -756, -575, -434, -329, -253, -207, -220)]
assert len(e) == N+1
impose(e, [n*c[n] for n in range(N+1)],
       [zero]+[convolution(arb(1),n) for n in indices])
g = [zero]+[sum((b[abs(n-m)]+b[n+m])*e[m] for m in indices)
            for n in indices]
u = [zero]+[(1-r**(-n))*c[n] for n in indices]
v = [zero]+[convolution(r,n) for n in indices]
for method in ("symmetric", "left", "right"):
    f = [zero]
    for n in indices:
        tail = sum(c[m]*e[m] for m in range(n+1,N+1))/c[n]
        if method == "symmetric":
            f.append((1+r**n)*e[n]/2)
        elif method == "left":
            f.append(e[n]+(1-1/r)*tail)
        else:
            f.append(r**(n-1)*(e[n]-(r-1)*tail))
    impose(f,u,v)
    result = 2*sum((1+r**(-n))*f[n]*g[n] for n in indices)
    print(method, result)
    if method == "symmetric":
        assert arb("-.106") < result < arb("-.105")
    elif method == "left":
        assert arb(".310") < result < arb(".311")
    else:
        assert arb("1.009") < result < arb("1.010")
