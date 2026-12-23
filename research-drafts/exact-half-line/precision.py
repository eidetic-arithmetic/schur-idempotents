"""The enclosures in precision.tex. Requires Python 3.10+ and python-flint.

The file precision.json contains decimal integers for the trial masses
and the two centres of the enclosures. Only this verification is needed.
"""
from pathlib import Path
from flint import arb, ctx
import json

ROOT = Path(__file__).parent
DATA = json.loads((ROOT / "precision.json").read_text())
N, M = 2850, 2600
FIRST, LAST = -19150, 9600


def check(test, name):
    if not test:
        raise ArithmeticError(name)


def constants():
    t, r = DATA[:2]
    check(type(t) is int and type(r) is int, "centre types")
    return arb(t) / (10**126), arb(r) / (10**124)


def price(r):
    """Squared price on the pure geometric path."""
    z = r*r
    y, term = z, arb(1)
    total = arb(0)
    for _ in range(1420):
        total += term*(1+y)/(1-y)**2
        y *= z*z
        term *= z
    check(term*(1+y)/(1-y)**2/(1-z) < arb("1e-142"), "series tail")
    return 2*(1+z)/((1-z)**2 * (total + arb(0, "1e-142")))


def endpoints():
    """Use the uniqueness in geometric.tex on the larger interval."""
    t, r = constants()
    a, b = arb("1e-123"), arb("1e-121")
    check(1 < t-a and t+a < 2, "price range")
    check(arb("0.8888315309") < r-b and r+b < arb("0.8888315316"),
          "parameter range")
    check(price(r-b) > (t+a)**2 and price(r+b) < (t-a)**2, "endpoints")
    print("Enclosed r conditional on the bound on sigma")


def tail():
    """Upper bound on the unknown optimiser, normalized at the mark."""
    ratios = json.loads((ROOT / "ratios.json").read_text())
    check(len(ratios) == 161 and all(type(x) is int for x in ratios), "ratios")
    h = arb("0.889")
    r = arb("0.8888315316")
    error = arb("1.000002")
    mass = arb(1)
    for j in range(1, 161):
        mass *= error * ratios[j] / (10**13)
    check(mass < 5*h**161 and r*error < h, "decay from site 161")
    check(arb("0.91") < 2*h, "unpaired ratio")
    check(200*h**M < arb("2e-126"), "omitted mass")
    print("Verified the tail bound for the optimizer")


def masses():
    codes = DATA[2]
    check(len(codes) == N and all(type(v) is int and v > 0 for v in codes),
          "integer masses")
    scale = 10**302
    check(codes[1] == scale, "normalization")
    p = [arb(v)/scale for v in codes]
    check(arb("0.16") < p[0] and p[0] < arb("0.17"), "leaf")
    for i in range(1, N-1):
        check(arb("0.85")*p[i] < p[i+1] and p[i+1] < arb("0.91")*p[i],
              "ratio")
    check(2*sum(p[M:]) < arb("2e-126"), "trial tail")
    return p


def quadrature(p):
    """Marginal trace of one path is at most four at all trial sites."""
    b = arb(32)/31
    h = b.log()
    check(4/((arb.pi()**2 / h).exp()-1) < arb("1e-130"), "sampling error")
    check(b**FIRST < min(p[:M])*arb("1e-128"), "low frequencies")
    check(b**(-LAST) < arb("2e-130"), "high frequencies")
    return b, 2*h/arb.pi()


def integrate(p, first=FIRST, last=LAST):
    b, coefficient = quadrature(p)
    z, one = arb(0), arb(1)
    inv = [one/a for a in p]
    g = [z]*M
    R = [z]*(N+1)
    for k in range(first, last+1):
        t = b**k
        x = [a*t for a in inv]
        for i in range(N-1, 1, -1):
            R[i] = one/(x[i]+R[i+1])
        R[2] *= 2
        R[1] = one/(x[1]+R[2])
        for start in (0, 2):
            left = z
            for i in range(start, M):
                incoming = left+R[i+1]
                g[i] += x[i]*incoming/(x[i]+incoming)
                left = one/(x[i]+left)
                if i == 1:
                    left *= 2
    return [a*coefficient/(1 if i < 2 else 2) for i, a in enumerate(g)]


def main():
    ctx.prec = 544
    endpoints()
    tail()
    p = masses()
    t, _ = constants()
    g = integrate(p)
    check(all(abs(a-t) < arb("1e-125") for a in g), "marginal prices")
    print(f"Verified {M} marginal prices using {LAST-FIRST+1} frequencies")
    print("sigma is within 1e-123 of", t.str(127, radius=False))
    print("r is within 1e-121 of", constants()[1].str(125, radius=False))


if __name__ == "__main__":
    main()
