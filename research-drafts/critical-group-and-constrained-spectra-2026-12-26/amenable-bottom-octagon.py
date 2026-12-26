"""Rational return and minorant checks for amenable-bottom-octagon.tex."""

from fractions import Fraction as Q


def upper():
    # Reduced returns in the (2,3,8) quotient, including conjugating tails.
    nmax = 180
    count = [0] * (nmax + 1)
    count[0] = 1
    for length, mult in [(8, 6), (14, 42), (16, 6)]:
        count[length] += mult
        for k in range(1, (nmax - length) // 2 + 1):
            count[length + 2 * k] += mult * 2 ** (k - 1)
    # Number of ordinary tree walks to one fixed vertex at each distance.
    row = [1] + [0] * (nmax + 1)
    total = Q(1)
    tree = Q(1)
    fees = {r: Q(0) for r in (4, 6, 8, 10, 12, 14)}
    weight = Q(1)
    for n in range(1, nmax + 1):
        weight *= Q(abs(3 - 2 * n), 6 * n)
        row = [3 * row[1]] + [
            row[j - 1] + 2 * row[j + 1] for j in range(1, nmax + 1)
        ] + [0]
        if n % 2 == 0:
            total -= weight * sum(a * b for a, b in zip(count, row))
            tree -= weight * row[0]
            for r in fees:
                fees[r] += 3 * weight * (
                    row[r] + sum(row[r + 2 * k] * 2 ** (k - 1) for k in range(1, (n - r) // 2 + 1))
                )
    assert 0 < total and 2 * total**2 < Q(1337728, 10**6) ** 2
    assert 2 * tree**2 < Q(133801, 10**5) ** 2
    for r, bound in zip(fees, (68000, 8630, 1351, 236, 44, 8)):
        assert 2 * fees[r]**2 > Q(bound, 10**7) ** 2


def minorant(nodes):
    # Solve for the coefficients in the nonbacktracking basis in adjacency x.
    def rows(x):
        v, d = [1, x, x * x - 3], [0, 1, 2 * x]
        for j in range(3, 2 * len(nodes) + 2):
            d.append(v[-1] + x * d[-1] - 2 * d[-2])
            v.append(x * v[-1] - 2 * v[-2])
        return v, d

    matrix = [rows(Q(-3))[0] + [0], rows(Q(3))[0] + [2]]
    assert sorted(set(nodes)) == nodes and 0 < nodes[0] < nodes[-1] < 2_000_000
    for num in nodes:
        y = Q(num, 10**6)
        v, d = rows(3 * y * y / 2 - 3)
        matrix.extend([v + [y], d + [1 / (3 * y)]])
    for i in range(len(matrix)):
        j = next(j for j in range(i, len(matrix)) if matrix[j][i])
        matrix[i], matrix[j] = matrix[j], matrix[i]
        matrix[i] = [Q(x) / matrix[i][i] for x in matrix[i]]
        for j in range(len(matrix)):
            if j != i:
                a = matrix[j][i]
                matrix[j] = [x - a * y for x, y in zip(matrix[j], matrix[i])]
    return [r[-1] for r in matrix]


def lower():
    c = minorant([507854, 816497, 1130666, 1414214, 1649726, 1825742, 1934447])
    assert c[0] > Q(1337745, 10**6)
    assert c[14] < 0 and c[0] + 12 * c[14] > Q(133773, 10**5)
    c = minorant([477597, 745341, 1028198, 1293277, 1525593, 1715462, 1855928, 1942138])
    assert c[0] > Q(1337887, 10**6)
    assert c[0] + 6 * c[12] + 6 * c[14] + 12 * c[16] > Q(1337862, 10**6)
    assert all(c[j] < 0 for j in (8, 10, 12, 14, 16))
    for j, bound in zip((8, 10, 12, 14, 16), (1268, 283, 81, 27, 9)):
        assert -3 * 10**7 * c[j] < bound


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    upper()
    lower()
    print("Octagon upper bound and both lower minorants verified.")
