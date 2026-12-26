"""Verify the finite shape and cycle exclusions in fork-finite.tex.

Run with NumPy, SciPy and python-flint. The rounded factorizations and
contractions are checked independently of floating point accuracy.
"""
import argparse
from fractions import Fraction
import importlib.util
import json
import lzma
from pathlib import Path

from flint import arb, ctx
import numpy as np
from scipy.linalg import eigh, solve

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location('fork_prices', HERE/'fork-prices.py')
cert = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(cert)

LEFT = Fraction('1.27507412558577642580')
RIGHT = Fraction('1.27507412558577642586')
ARM_TESTS = {
    (2, 4, 10): Fraction('1.27547628'),
    (2, 3, 30): Fraction('1.27509638'),
    (1, 2, 2, 8): Fraction('1.27621331'),
    (2, 2, 2, 4): Fraction('1.28038068'),
}
CYCLE_ORDERS = (17, 19, 21, 23)
CYCLE_LEFT = Fraction('1.27507412549')
CYCLE_RIGHT = Fraction('1.27507412561')
TREE_DIAMETERS = range(9, 24)


def incidence(edges, marks=()):
    columns = 1+max(max(edge) for edge in edges)
    rows = [*edges, *((j,) for j in marks)]
    mask = np.zeros((len(rows), columns), dtype=np.int64)
    for i, support in enumerate(rows):
        mask[i, list(support)] = cert.MASK_SCALE
    return mask


def tripod(lengths):
    edges, marks = [], []
    last = 0
    for length in lengths:
        column = 0
        for _ in range(length//2):
            last += 1
            edges.append((column, last))
            column = last
        if length % 2:
            marks.append(column)
    return incidence(edges, marks)


def cycle(n, marks=()):
    return incidence([(j, (j+1) % n) for j in range(n)], marks)


def fork_tree(n, marks, double):
    edges = [(j, j+1) for j in range(n)]
    edges.extend(((0, n+1), (0, n+2)))
    if double:
        edges.extend(((n, n+3), (n, n+4)))
    return incidence(edges, marks)


def unmarked_upper(A, mass):
    """Use thin factors for the unmarked incidence matrix of a tree."""
    m, n = A.shape
    r, c = np.sqrt(mass[:m]), np.sqrt(mass[m:])
    left, singular, right = np.linalg.svd(r[:, None]*(A/cert.MASK_SCALE)*c,
                                         full_matrices=False)
    rows = cert.rounded_factors(left*np.sqrt(singular)/r[:, None])
    cols = cert.rounded_factors(right.T*np.sqrt(singular)/c[:, None])
    scale = cert.FACTOR_SCALE**2
    residual = cert.fmpz_mat(A.tolist())*(scale//cert.MASK_SCALE)-rows*cols.transpose()
    row_budget = max(sum(rows[i, k]**2 for k in range(rows.ncols()))
                     +sum(abs(residual[i, j]) for j in range(n)) for i in range(m))
    col_budget = max(sum(cols[j, k]**2 for k in range(cols.ncols()))
                     +sum(abs(residual[i, j]) for i in range(m)) for j in range(n))
    return Fraction(int(max(row_budget, col_budget)), scale)


def verify_mark_coverage(full, lower, upper, subject):
    pending = [(0, full)]
    while pending:
        must, may = pending.pop()
        if any(must & s == s for s in lower) or any(may & s == may for s in upper):
            continue
        unknown = may ^ must
        cert.require(unknown != 0, ('uncovered mark set', subject, must))
        bit = unknown & -unknown
        pending.extend(((must | bit, may), (must, may ^ bit)))


def check_mark_trial(A, marks, direction, trial, polish, subject):
    if direction == 1:
        value = cert.lower_value(A, trial)
        cert.require(value > RIGHT, ('lower comparison', subject, marks))
        return
    cert.require(direction == -1, 'mark comparison direction')
    if polish:
        value = cert.polished_upper(A, trial, LEFT, stop=LEFT)
    elif marks:
        value = cert.upper_value(A, trial)
    else:
        value = unmarked_upper(A, np.array(trial))
    cert.require(value < LEFT, ('upper comparison', subject, marks))


def verify_tree_family(diameter, double, cases):
    radius = diameter-1-double
    allowed = list(range(1, radius+(not double)))
    if diameter < 16:
        allowed.extend(range(radius+1, radius+3+2*double))
    full = sum(1 << j for j in allowed)
    lower, upper = set(), set()
    for marks, direction, trial, polish in cases:
        cert.require(marks == sorted(set(marks)) and set(marks) <= set(allowed),
                     ('tree mark set', diameter, double, marks))
        A = fork_tree(radius, marks, double)
        check_mark_trial(A, marks, direction, trial, polish, (diameter, double))
        group = lower if direction == 1 else upper
        group.add(sum(1 << j for j in marks))
        if double:
            group.add(sum(1 << (radius-j if j <= radius else
                                j+2 if j <= radius+2 else j-2) for j in marks))
    verify_mark_coverage(full, lower, upper, (diameter, double))


def verify_small_graphs(data):
    from collections import defaultdict
    import networkx as nx

    spec = importlib.util.spec_from_file_location('short_graphs', HERE/'fork-finite-small.py')
    enumeration = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(enumeration)
    for lengths, bound in {**ARM_TESTS, (4, 4, 6): Fraction('1.27911069'),
                           (2, 6, 6): Fraction('1.27510420')}.items():
        word = ','.join(map(str, lengths))
        value = cert.lower_value(tripod(lengths), data['arms'][word])
        cert.require(value > bound > RIGHT, ('arm comparison', lengths))
        print('Arms', lengths, str(bound), flush=True)
    square_tail = [(j, (j+1) % 4) for j in range(4)]+[(0, 4), (4, 5), (5, 6), (6, 7)]
    value = cert.lower_value(incidence(square_tail), data['square_tail'])
    cert.require(value > Fraction('1.27551402') > RIGHT, 'four-edge tail on a square')
    proven = defaultdict(list)
    for i, (edges, cases) in enumerate(data['small_graphs']):
        graph = nx.Graph(edges)
        size = 1+max(graph.nodes)
        cert.require(nx.is_connected(graph) and graph.number_of_nodes() == size,
                     ('small topology', i))
        lower, upper = set(), set()
        for marks, direction, trial, polish in cases:
            cert.require(marks == sorted(set(marks)) and all(0 <= j < size for j in marks),
                         ('short graph mark set', i, marks))
            check_mark_trial(incidence(edges, marks), marks, direction, trial, polish, i)
            (lower if direction == 1 else upper).add(sum(1 << j for j in marks))
        verify_mark_coverage((1 << size)-1, lower, upper, i)
        proven[enumeration.graph_key(graph)].append(graph)
    for generator in (enumeration.tree_candidates, enumeration.cycle_candidates):
        total = 0
        for edges in generator():
            graph = nx.Graph(edges)
            bucket = proven[enumeration.graph_key(graph)]
            cert.require(any(nx.is_isomorphic(graph, old) for old in bucket),
                         ('uncovered short graph', edges))
            total += 1
        print('Small graph topologies', generator.__name__, total, flush=True)


def circle_orbits(n):
    masks = np.arange(1 << n, dtype=np.int32)
    end = (1 << n)-1
    reverse = np.zeros_like(masks)
    size = np.zeros(len(masks), dtype=np.int8)
    for j in range(n):
        bit = (masks >> j) & 1
        reverse |= bit << (n-j-1)
        size += bit.astype(np.int8)
    representative = np.minimum(masks, reverse)
    for j in range(1, n):
        for oriented in (masks, reverse):
            rotated = ((oriented << j) & end) | (oriented >> (n-j))
            np.minimum(representative, rotated, out=representative)
    canonical = masks[masks == representative]
    layers = [canonical[size[canonical] == j] for j in range(n+1)]
    return representative, layers


def verify_cycle_coverage(n, cases):
    representative, layers = circle_orbits(n)
    directions = np.zeros(1 << n, dtype=np.int8)
    for mask, direction in cases:
        cert.require(0 <= mask < 1 << n and mask == representative[mask],
                     ('cycle representative', n, mask))
        cert.require(direction in (-1, 1) and directions[mask] == 0,
                     ('cycle comparison direction', n, mask))
        directions[mask] = direction
    for direction, levels in ((1, layers), (-1, reversed(layers))):
        for layer in levels:
            selected = layer[directions[layer] == direction]
            for j in range(n):
                bit = 1 << j
                step = selected[((selected & bit) == 0) == (direction > 0)]
                targets = representative[step ^ bit]
                cert.require(np.all(directions[targets] != -direction),
                             ('consistent cycle comparisons', n))
                directions[targets] = direction
    cert.require(all(np.all(directions[layer] != 0) for layer in layers),
                 ('cycle coverage', n))


def cycle_trial(A):
    """Propose masses by equalizing prices with a fixed column mass."""
    rows, n = A.shape
    B = A/cert.MASK_SCALE
    mass = np.r_[np.full(n, .98), np.full(rows-n, .02), np.ones(n)]
    singleton = np.r_[np.zeros(n, dtype=bool), np.ones(rows-n, dtype=bool),
                      np.zeros(n, dtype=bool)]
    signs = np.r_[np.ones(rows), -np.ones(n)]
    for iteration in range(23):
        root = np.sqrt(mass[rows:])
        weighted = B*root
        square, vectors = eigh(weighted.T@(mass[:rows, None]*weighted),
                               check_finite=False, driver='evd')
        singular = np.sqrt(square)
        row_factors = (B@(vectors*root[:, None]))/np.sqrt(singular)
        column_factors = vectors*np.sqrt(singular)/root[:, None]
        factors = np.r_[row_factors, column_factors]
        prices = (factors*factors).sum(axis=1)
        error = prices-(prices@mass)/mass.sum()
        error[rows] = 0
        free = ~singleton | (mass > 1e-10) | (error > 0)
        free[rows] = False
        if max(abs(error[free])) <= 2e-13 or iteration == 22:
            return mass
        products = factors[:, :, None]*factors[:, None, :]
        products /= np.sqrt(singular[:, None]+singular)
        products = products.reshape(len(mass), -1)*signs[:, None]
        hessian = products@products.T
        for _ in range(26):
            change = np.zeros(len(mass))
            change[~free & singleton] = -mass[~free & singleton]
            rhs = error-hessian@change
            change[free] = solve(hessian[np.ix_(free, free)], rhs[free],
                                 assume_a='pos', check_finite=False)
            exclude = free & singleton & (mass+change < 0)
            if exclude.any():
                free[exclude] = False
                continue
            include = ~free & singleton & (error-hessian@change > 1e-10)
            if include.any():
                free[include] = True
                continue
            break
        relative_loss = -np.min((change/mass.clip(min=1e-10))[~singleton])
        mass = np.maximum(0, mass+min(1., .6/max(.6, relative_loss))*change)


def numerical_cycle_tests(n, cases):
    values = {1: [], -1: []}
    for mask, direction in cases:
        marks = [j for j in range(n) if mask & (1 << j)]
        A = cycle(n, marks)
        mass = cycle_trial(A)
        if direction == 1:
            trial = [round(x*10**15) for x in np.sqrt(mass/max(mass))]
            value = cert.lower_value(A, trial)
            cert.require(value > CYCLE_RIGHT, ('cycle lower comparison', n, mask))
        else:
            value = cert.upper_value(A, mass)
            cert.require(value < CYCLE_LEFT, ('cycle upper comparison', n, mask))
        values[direction].append(value)
    print('Cycle', n, len(values[-1]), len(values[1]),
          'bounds', str(float(max(values[-1]))), str(float(min(values[1]))), flush=True)


def restricted_lower(case, marks, radius, tip):
    original = case['radius']
    require = cert.require
    require(1 <= radius <= original, ('restricted radius', radius, original))
    row_count = original+2+len(marks)+tip
    vertices = [*range(radius), original, original+1]
    vertices += [original+2+k for k,j in enumerate(marks) if j <= radius]
    if tip:
        vertices.append(row_count-1)
    vertices += [*range(row_count, row_count+radius+1),
                 row_count+original+1, row_count+original+2]
    retained = [j for j in marks if j <= radius]
    trial = [case['trial'][i] for i in vertices]
    return cert.lower_value(cert.mask(radius, retained, tip=tip), trial)


def verify_lower_radii(radii):
    with lzma.open(HERE/'fork-prices.json.xz', 'rt') as source:
        original = json.load(source)
    cases = {word: (case, [j for j, bit in enumerate(word, 1) if bit == '1'], False)
             for word, case in original['cylinders'].items() if case['side'] == 'lower'}
    cases.update({'early'+k: (case, [int(k)], False)
                  for k, case in original['first_marks'].items()})
    cases['tip'] = (original['marked_tip'], [], True)
    cert.require(cases.keys() == radii.keys(), 'shortened lower trials cover all lower cylinders')
    for label, (case, marks, tip) in cases.items():
        radius = radii[label]
        cert.require(type(radius) is int and radius <= 168, ('shortened lower radius', label))
        cert.require(restricted_lower(case, marks, radius, tip) > RIGHT,
                     ('shortened lower comparison', label, radius))
    print('Shortened lower radii', len(radii), max(radii.values()), flush=True)


def verify_isolated_values(cases):
    last = LEFT
    counts = [0, 0]
    for case in sorted(cases, key=lambda case: Fraction(case['lower'])):
        marks = case['marks']
        A = cert.mask(case['radius'], marks)
        mass = np.array(case['mass'])
        trial = [round(x*10**17) for x in np.sqrt(mass/max(mass))]
        low, high = Fraction(case['lower']), Fraction(case['upper'])
        cert.require(last < low < high < RIGHT, ('distinct spectral witnesses', marks))
        cert.require(cert.lower_value(A, trial) > low, ('isolated witness lower bound', marks))
        price = cert.polished_upper(A, mass, Fraction(case['target']), stop=high)
        cert.require(price < high, ('isolated witness upper bound', marks))
        if high < cert.T_LOWER:
            counts[0] += 1
        elif low > cert.T_UPPER:
            counts[1] += 1
        else:
            raise ArithmeticError(('witness must be separated from t_*', marks))
        last = high
        print('Isolated value', case['radius'], case['lower'], case['upper'], flush=True)
    cert.require(counts == [3, 2], 'three witnesses below the threshold and two above')


def analytic_tests():
    ctx.prec = 140
    lower = arb(CYCLE_LEFT.numerator)/CYCLE_LEFT.denominator
    upper = arb(CYCLE_RIGHT.numerator)/CYCLE_RIGHT.denominator
    for n in range(3, 17, 2):
        bare = 2/(n*(arb(1)/(2*n)).sin_pi())
        cert.require(bare > upper, ('bare odd cycle', n, bare))
    optimized = {25: '0.02104575969', 27: '0.02149762911',
                 29: '0.02180693546', 31: '0.02202090488'}
    periodic = arb('0.02253466947949527')
    for n in range(25, 212, 2):
        beta = arb(optimized[n]) if n in optimized else periodic
        x = [2+2*(arb(2*j)/n).cos_pi() for j in range(n)]
        z = [(beta+(1-beta)*v).sqrt() for v in x]
        for value in (sum(z)/n, sum(1/v for v in z)/n,
                      sum(v/w for v, w in zip(x, z, strict=True))/n):
            cert.require(value < lower, ('full odd cycle', n, value))
    bound = arb('1.27499848771672')+200/((arb(212)/10).exp()-1)
    cert.require(bound < lower, 'long-cycle strip bound')
    boost = arb(cert.BOOST.numerator)/cert.BOOST.denominator
    cert.require(boost*(arb(1)/448).cos_pi() > 1, 'angular interpolation')
    cert.require(cert.BOOST*cert.TAIL < LEFT, 'boosted middle path')


def verify(path, selected):
    analytic_tests()
    with lzma.open(path, 'rt') as source:
        data = json.load(source)
    verify_small_graphs(data)
    verify_lower_radii(data['lower_radii'])
    for diameter in TREE_DIAMETERS:
        for double in (False, True):
            verify_tree_family(diameter, double, data['trees'][f'{diameter}.{int(double)}'])
    print('Short tree diameters', TREE_DIAMETERS.start, TREE_DIAMETERS.stop-1, flush=True)
    verify_isolated_values(data['isolated'])
    for n in selected:
        cases = data['cycles'][str(n)]
        verify_cycle_coverage(n, cases)
        numerical_cycle_tests(n, cases)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data', type=Path, nargs='?', default=HERE/'fork-finite.json.xz')
    parser.add_argument('--cycles', type=int, nargs='*', choices=CYCLE_ORDERS, default=CYCLE_ORDERS)
    options = parser.parse_args()
    verify(options.data, options.cycles)
