"""Integer upper bounds for the moving cuts in ray-envelope.md."""
from fractions import Fraction as Q


def check(ok):
    if not ok:
        raise ArithmeticError("failed comparison")


def up(n, d):
    return -(-n // d)


def prove():
    a, rho = Q(".778"), Q(".84")
    den = (Q(".00055"), Q(".000065"), Q(".0001824"))
    rows = (80, 28, Q("542.5"))
    K = 3570000
    for t, p, w in zip((Q(".000491"), Q(".000056")), den, rows):
        check(t + Q("1.2") * 12 * w * a**71 < p)
    check(all(Q("1.2") * w < K * p for w, p in zip(rows, den)))
    check(12 * a**99 + Q(".08") / (1 - a) < Q(".37"))
    check(Q("1.14") * Q(".0002") > den[2])

    D = 10**32
    powers = [D]
    R, E = [D], [37 * D // 100]
    nonlinear, boundary = [], []
    for i in range(1, 643):
        powers.append(up(778 * powers[-1], 1000))
        r, e = R[-1], E[-1]
        nonlinear.append(up((55630 * r + 291 * D) * r, 100000 * D))
        boundary.append(up(K * (100 * e + 37 * r), 100))
        E.append(up(778 * e + 80 * r, 1000))
        R.append(min([r] + [nonlinear[k] + up(boundary[k] * powers[i-k-28], D)
                             for k in range(i - 88)]))
    print("scaled R, E at 642", R[-1], E[-1], "scale", D)
    r, e = Q("1.43e-8"), Q(".86e-8")
    check(R[-1] < D * r and E[-1] < D * e)
    check(r <= Q("1.5e-8") and a < rho)
    check(K * (e + Q(".37") * r) * a**65 < Q(".30") * r)
    check(Q(".95") * den[2] * r * rho**85 < Q("1.14e-18"))
    print("PASS: first free column at most word length +", 48 + 71 + 642 + 93 + 85)


if __name__ == "__main__":
    prove()
