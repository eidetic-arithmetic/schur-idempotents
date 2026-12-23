"""Integer bounds for the geometric path in geometric.tex."""
from fractions import Fraction as F


LO = F("0.8888315309")
HI = F("0.8888315316")
DEN = 10**22


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def sums(r, n=160):
    """Lower and upper bounds for P and a lower bound for r P'."""
    total = deriv = 0
    for j in range(n):
        t = r**(4*j+2)
        a = (1+t)/(1-t)**2
        b = t*(3+t)/(1-t)**3
        w = DEN*r**(2*j)
        total += int(w*a)
        deriv += int(w*(2*j*a+(4*j+2)*b))
    t = r**(4*n+2)
    tail = (1+t)*r**(2*n)/((1-t)**2*(1-r*r))
    return F(total, DEN), F(total+n, DEN)+tail, F(deriv, DEN)


def factor(r):
    return 2*(1+r*r)/(1-r*r)**2


def check_path():
    _, p, d = sums(LO)
    q, upper, _ = sums(HI)
    check(factor(LO) > F("1.27470512368")**2*p, "left endpoint")
    check(factor(HI) < F("1.27470512367")**2*q, "right endpoint")
    # Every positive term of r P'(r) increases in r.
    z = HI**2
    check(2*z/(1+z)+4*z/(1-z) < d/upper, "negative derivative")
    print("Unique solution on [0.8888315309, 0.8888315316]")


if __name__ == "__main__":
    check_path()
