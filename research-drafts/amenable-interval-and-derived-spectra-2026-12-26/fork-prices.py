"""Verify fork comparisons near the Lambert threshold with exact integers.

Run with NumPy, SciPy and python-flint. The SVD proposes vectors, whose
rounded integer coordinates are tested independently of SVD accuracy.
"""
import json
import lzma
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

from flint import fmpz_mat
import numpy as np
from scipy.linalg.lapack import dgejsv
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import splu

FACTOR_SCALE = 10**16
MASK_SCALE = 40000
T_LOWER = Fraction('1.27507412558577642583264934')
T_UPPER = Fraction('1.27507412558577642583264935')
R_LOWER = Fraction('0.87639172099352066639382412')
R_UPPER = Fraction('0.87639172099352066639382413')
TAIL = Fraction('1.27499848771672')
BOOST = Fraction(40001, 40000)
OVERLAP = Fraction(1000059, 10**6)


def require(condition, subject):
    if not condition:
        raise ArithmeticError(subject)


def mask(radius, marks, tip=False, boosted_at=None):
    """The integer matrix is MASK_SCALE times the signed-free incidence mask."""
    require(type(radius) is int and radius >= 1, 'radius')
    require(marks == sorted(set(marks)), 'distinct ascending marks')
    require(all(type(j) is int and 0 < j <= radius for j in marks), 'mark positions')
    rows = [(j, j+1) for j in range(radius)]
    rows += [(0, radius+1), (0, radius+2)]
    rows += [(j,) for j in marks]
    if tip:
        rows.append((radius+1,))
    A = np.zeros((len(rows), radius+3), dtype=np.int64)
    for i, row in enumerate(rows):
        A[i, list(row)] = MASK_SCALE
    if boosted_at is not None:
        require(type(boosted_at) is int and 0 <= boosted_at < radius, 'boost position')
        A[boosted_at:radius] += (A[boosted_at:radius] != 0)
    return A


def gram_proposal(A, masses):
    row_count, column_count = A.shape
    weights = np.array(masses, dtype=float)
    require(weights.shape == (row_count+column_count,), 'upper trial dimensions')
    require(np.isfinite(weights).all() and (weights >= 0).all(), 'upper trial masses')
    p, q = np.sqrt(weights[:row_count]), np.sqrt(weights[row_count:])
    require((q > 0).all(), 'positive column masses')
    a = A / MASK_SCALE
    weighted = a*p[:, None]*q
    s, _, v, _, _, info = dgejsv(weighted, joba=0, jobr=0,
                                  lwork=2*row_count+6*column_count+2*column_count**2)
    require(info == 0 and (s > 0).all(), 'Jacobi SVD proposal')
    columns = v*np.sqrt(s)/q[:, None]
    rows = a@(v*q[:, None]/np.sqrt(s))
    return s, rows, columns


def rounded_factors(factors):
    scaled = np.rint(factors*FACTOR_SCALE)
    require(np.isfinite(scaled).all() and abs(scaled).max() < 2**62, 'finite factor coordinates')
    return fmpz_mat(scaled.astype(np.int64).tolist())


def upper_value(A, masses):
    """Add the absolute residual at each entry to both squared-length budgets."""
    _, proposed_rows, proposed_columns = gram_proposal(A, masses)
    rows = rounded_factors(proposed_rows)
    columns = rounded_factors(proposed_columns)
    exact = fmpz_mat(A.tolist())*(FACTOR_SCALE**2//MASK_SCALE)
    residual = exact-rows*columns.transpose()
    row_count, column_count = A.shape
    max_row = max(sum(rows[i, k]**2 for k in range(rows.ncols()))
                  + sum(abs(residual[i, j]) for j in range(column_count))
                  for i in range(row_count))
    max_column = max(sum(columns[j, k]**2 for k in range(columns.ncols()))
                     + sum(abs(residual[i, j]) for i in range(row_count))
                     for j in range(column_count))
    return Fraction(int(max(max_row, max_column)), FACTOR_SCALE**2)


def identity(size):
    matrix = fmpz_mat(size, size)
    for j in range(size):
        matrix[j, j] = 1
    return matrix


def row_sum_bound(matrix):
    return int(max(sum(abs(matrix[i, j]) for j in range(matrix.ncols()))
                   for i in range(matrix.nrows())))


def inverse_gram_prices(A, integer_columns, scale, columns):
    """Enclose row prices using an exact Newton refinement of a trial inverse."""
    size = A.shape[1]
    gram = integer_columns*integer_columns.transpose()
    gram_scale = scale**2
    trial = rounded_factors(np.linalg.inv(columns@columns.T))
    inverse = trial*(2*gram_scale*FACTOR_SCALE)-trial*gram*trial
    inverse_scale = gram_scale*FACTOR_SCALE**2
    residual_scale = gram_scale*inverse_scale
    residual = identity(size)*residual_scale-gram*inverse
    defect = Fraction(row_sum_bound(residual), residual_scale)
    require(defect < 1, 'invertibility from the inverse residual')
    inverse_error = Fraction(row_sum_bound(inverse), inverse_scale)*defect/(1-defect)
    # The Gram is positive semidefinite as a product and invertible by the test.
    # Each incidence row has at most two entries, all bounded by BOOST.
    error = 2*BOOST**2*inverse_error
    rows = []
    for row in A:
        support = np.flatnonzero(row)
        value = sum(int(row[j])*int(row[k])*int(inverse[j, k])
                    for j in support for k in support)
        rows.append(Fraction(value, MASK_SCALE**2*inverse_scale)+error)
    return rows+[Fraction(int(gram[j, j]), gram_scale) for j in range(size)]


def price_correction(s, rows, columns, reference, active, errors):
    """Propose a small change of factors by solving the linear price equations."""
    size = len(s)
    sigma = np.sqrt(s)
    denominator = s[:, None]+s
    relative = np.sqrt(2*(sigma[:, None]*sigma)/denominator)
    factors = np.r_[rows, columns]
    signs = np.r_[np.ones(len(rows)), -np.ones(len(columns))]
    scaled = factors[active]*(reference[active, None]/(2*s))**.25
    indices, values, offsets = [], [], [0]
    for vector in scaled:
        support = np.flatnonzero(abs(vector) > 2e-5)
        weights = vector[support]
        block = (weights[:, None]*weights*relative[np.ix_(support, support)]).ravel()
        keep = abs(block) > 2e-8
        indices.append((support[:, None]*size+support).ravel()[keep])
        values.append(block[keep])
        offsets.append(offsets[-1]+int(keep.sum()))
    outer_products = csr_matrix((np.concatenate(values), np.concatenate(indices), offsets),
                                shape=(len(offsets)-1, size**2))
    form = (outer_products@outer_products.T).multiply(signs[active, None]*signs[active])
    solver = splu(form.tocsc())
    roots = np.sqrt(reference)
    correction = np.zeros((size, size))
    for _ in range(12):
        change = np.zeros(len(factors))
        change[active] = roots[active]*solver.solve((roots*errors)[active])
        step = ((factors.T*(signs*change))@factors)/denominator
        step = (step+step.T)/2
        correction += step
        errors -= signs*np.einsum('ij,ij->i', factors@step, factors)
        if max(abs(errors[active])) < 2e-24:
            break
    return correction


def polished_upper(A, masses, target, stop=None):
    """Test an exact Gram after small rational corrections to the proposal."""
    s, rows, columns = gram_proposal(A, masses)
    integer_columns = rounded_factors(columns)
    scale = FACTOR_SCALE
    row_count, size = A.shape
    p = np.array(masses)
    reference = np.r_[p[row_count+np.argmax(A != 0, axis=1)], p[row_count:]]
    prices = inverse_gram_prices(A, integer_columns, scale, columns)
    for _ in range(2):
        errors = np.array([float(price-target) for price in prices])
        active = (p > 1e-10*reference) | (errors > -1e-12)
        active[row_count] = False
        correction = price_correction(s, rows, columns, reference, active, errors)
        correction_scale = 10**26
        integer_correction = fmpz_mat([[round(x*correction_scale) for x in row]
                                     for row in correction])
        integer_columns *= identity(size)*(2*correction_scale)+integer_correction
        scale *= 2*correction_scale
        change = np.eye(size)+correction/2
        columns = columns@change
        rows = np.linalg.solve(change, rows.T).T
        prices = inverse_gram_prices(A, integer_columns, scale, columns)
        if stop is not None and max(prices) < stop:
            break
    return max(prices)


def lower_value(A, amplitudes):
    """Use integer amplitudes and a rounded polar test, then bound its norm."""
    row_count, column_count = A.shape
    require(len(amplitudes) == row_count+column_count, 'lower trial dimensions')
    require(all(type(x) is int and x >= 0 for x in amplitudes) and max(amplitudes) > 0,
            'nonnegative integer amplitudes')
    weights = np.array(amplitudes, dtype=float)/max(amplitudes)
    weighted = A*weights[:row_count, None]*weights[None, row_count:]
    right_side = row_count >= column_count
    proposal = weighted if right_side else weighted.T
    m, n = proposal.shape
    _, left, right, _, _, info = dgejsv(proposal, joba=0, jobr=0, lwork=2*m+6*n+2*n*n)
    require(info == 0, 'polar SVD proposal')
    polar = left@right.T
    contraction = rounded_factors(polar if right_side else polar.T)
    gram = (contraction.transpose()*contraction if right_side
            else contraction*contraction.transpose())
    size = gram.nrows()
    scale = FACTOR_SCALE**2
    require(max(sum(abs(gram[i, j]) for j in range(size)) for i in range(size)) <= 4*scale,
            'polar Gram bound')
    correction = -gram
    for i in range(size):
        correction[i, i] += 3*scale
    # For 0 <= x <= 4, 1-x*(3-x)^2/4 = (1-x)^2*(4-x)/4 >= 0.
    # Applying this to singular squares gives a rational contraction.
    rational_test = contraction*correction if right_side else correction*contraction
    denominator = 2*FACTOR_SCALE**3
    gain = 2*sum(int(A[i, j])*int(rational_test[i, j])*amplitudes[i]*amplitudes[row_count+j]
                 for i, j in np.argwhere(A))
    return Fraction(gain, MASK_SCALE*denominator*sum(x*x for x in amplitudes))


@lru_cache(maxsize=None)
def check_extension(count, bound):
    """The hyperbolic overlap for the fully marked ray."""
    require(OVERLAP*TAIL < bound, 'marked-ray tail bound')
    u, v = 0, 1
    for _ in range(count):
        u, v = v, 2*OVERLAP*v-u
    require(2*(BOOST-1)*(OVERLAP**2-1)*u*u >= 1, 'overlap length')


def check_coverage(cylinders, first_marks):
    """Check that the labelled leaves cover the binary extensions in question."""
    remaining = set(cylinders)
    pending = ['0'*(j-1)+'1' for j in first_marks]
    while pending:
        prefix = pending.pop()
        if prefix in remaining:
            remaining.remove(prefix)
        else:
            require(any(word.startswith(prefix) for word in remaining),
                    ('uncovered prefix', prefix))
            pending.extend((prefix+'0', prefix+'1'))
    require(not remaining, ('unused leaves', sorted(remaining)))


def check(path, first_marks):
    from lambert import prices

    lower_r, upper_r = prices(R_LOWER), prices(R_UPPER)
    require(lower_r[1] < 1 < upper_r[0], 'Lambert root enclosure')
    require(T_LOWER**2 < upper_r[2] and lower_r[3] < T_UPPER**2, 'Lambert price enclosure')
    with lzma.open(path, 'rt') as source:
        data = json.load(source)
    hi, lo = Fraction(data['upper']), Fraction(data['lower'])
    require(hi < T_LOWER < T_UPPER < lo, 'target interval')
    require(hi <= Fraction('1.27507412558577642580') and
            lo >= Fraction('1.27507412558577642586'), 'stated interval')
    require(all(set(word) <= {'0', '1'} and '1' in word and word.index('1')+1 in (12, 13, 14)
                for word in data['cylinders']), 'cylinder labels')
    cylinders = {word: case for word, case in data['cylinders'].items()
                 if word.index('1')+1 in first_marks}
    check_coverage(cylinders, first_marks)
    lower_tests = []
    upper_tests = [OVERLAP*TAIL]
    for j in range(1, 12):
        case = data['first_marks'][str(j)]
        require(case['radius'] <= 100, 'early radius')
        value = lower_value(mask(case['radius'], [j]), case['trial'])
        require(value > lo, ('early mark', j, value))
        lower_tests.append(value)
    tip = data['marked_tip']
    require(tip['radius'] <= 100, 'tip radius')
    value = lower_value(mask(tip['radius'], [], tip=True), tip['trial'])
    require(value > lo, ('marked tip', value))
    lower_tests.append(value)

    cases = {**cylinders, 'late': data['late_marks']}
    for word, case in cases.items():
        radius = case['radius']
        if word == 'late':
            cut, marks = 14, []
        else:
            require(word and set(word) <= set('01'), 'binary prefix')
            cut = len(word)
            marks = [j for j, digit in enumerate(word, 1) if digit == '1']
        require(radius >= cut, 'prefix fits in truncation')
        if case['side'] == 'lower':
            require(word != 'late', 'late marks require upper bound')
            require(radius <= 184, 'lower radius')
            value = lower_value(mask(radius, marks), case['trial'])
            require(value > lo, (word, value))
            lower_tests.append(value)
        else:
            require(case['side'] == 'upper', 'case side')
            boost = case['boost']
            require(radius <= 444 and radius-boost == 268, 'upper radius and overlap')
            require(cut <= boost, 'boost after the fixed prefix')
            check_extension(2*(radius-boost), hi)
            marked = marks+list(range(cut+1, radius+1))
            A = mask(radius, marked, boosted_at=boost)
            if 'polish' in case:
                value = polished_upper(A, case['trial'], Fraction(case['polish']), stop=hi)
            else:
                value = upper_value(A, case['trial'])
            require(value < hi, (word, value))
            upper_tests.append(value)
    print(f'{len(cylinders)} cylinders with first marks {sorted(first_marks)}')
    print(f"Excluded interval [{data['upper']}, {data['lower']}]")
    digits = 24
    scale = 10**digits
    left = int(max(upper_tests)*scale)+1
    right = int(min(lower_tests)*scale)-1
    left_decimal = f'{left//scale}.{left%scale:0{digits}d}'
    right_decimal = f'{right//scale}.{right%scale:0{digits}d}'
    print(f'Rounded test limits [{left_decimal}, {right_decimal}]')


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data', type=Path, nargs='?', default=Path(__file__).with_suffix('.json.xz'))
    parser.add_argument('--first', nargs='+', type=int, choices=(12, 13, 14), default=(12, 13, 14))
    args = parser.parse_args()
    check(args.data, args.first)
