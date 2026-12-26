"""Verify extrapolation of the rooted comparisons in interval3.tex."""
import argparse
from fractions import Fraction
import json
import lzma
from pathlib import Path

import interval3
import interval7 as proof
import greedy

HERE = Path(__file__).resolve().parent
HIGH = 1290474000000
BASE_SCALE = proof.S


def read_cert(source):
    def reject(value):
        raise ValueError(f"nonintegral datum {value}")
    return json.loads(source, parse_float=reject, parse_constant=reject)


def extend(high=HIGH, extras=None, words=(0, 1, 2)):
    (rays, *tests), cones, (lowers, old), _ = proof.read(HERE/'interval3.json.xz')
    _, masks = interval3.tails()
    increase = high-interval3.HIGH
    points, _ = proof.bounds([[x, [], 0] for x in rays])
    budgets = []
    for j in words:
        line = [value-((-increase*sum(data[:sum(masks[j].shape)]))//proof.S)
                for data, value in tests[j]]
        budgets.append([line[0]]*3+[0, 0]+[value for v in line[1:] for value in (v, v)])
    costs = [max(a) for a in zip(*budgets, strict=True)]
    forms = [[h+increase if j < 3 else h for j, h in enumerate(form)]
             for form in proof.lower_forms(lowers)]
    extras = extras or {}
    proof.check(all(0 <= int(j) < len(cones) for j in extras), 'mixture index')
    mixtures = [cone+extras.get(str(j), old[j]) for j, cone in enumerate(cones)]
    proof.cover(points, costs, forms, mixtures)
    print('Verified', len(cones), 'cones at', high, '/', proof.S, flush=True)


def expanded_line(line):
    return [line[0]]*3+[0, 0]+[value for value in line[1:] for value in (value, value)]


def advanced(data):
    (rays, *tests), cones, (source_lowers, source_mixtures), _ = proof.read(HERE/'interval3.json.xz')
    old_price = interval3.HIGH
    new_price = data['price']
    words = data['words']
    delta = new_price-old_price
    A, masks = interval3.tails()
    override = data.get('override', {})
    for key, (word, _) in override.items():
        j = int(key)
        proof.check(j in words, 'overridden word index')
        masks[j] = interval3.tails(gaps=(tuple(word),))[1][0]
    points, _ = proof.bounds([[x, [], 0] for x in rays])
    old_upper, new_upper = [], []
    for j in words:
        n = sum(masks[j].shape)
        if str(j) in override:
            high, low = [], []
            _, candidates = override[str(j)]
            for ray, (datum, bound) in zip(rays, candidates, strict=True):
                proof.upper(ray, datum, bound, mask=masks[j], level=new_price)
                high.append(bound)
                low.append(bound-(delta*sum(datum[:n]))//BASE_SCALE)
        else:
            low = [value for datum, value in tests[j]]
            high = [value-((-delta*sum(datum[:n]))//BASE_SCALE) for datum, value in tests[j]]
        old_upper.append(expanded_line(low))
        new_upper.append(expanded_line(high))
    old_budget = [max(values) for values in zip(*old_upper, strict=True)]
    new_budget = [max(values) for values in zip(*new_upper, strict=True)]
    for multiple, point, checks in data['refinement']['points']:
        proof.check([j for j, _, _ in checks] == words, 'refined ray word list')
        proof.check(type(multiple) is int and multiple >= 1, 'refined ray scale')
        lower = []
        try:
            proof.S = BASE_SCALE*multiple
            for j, trial, bound in checks:
                proof.upper(point, trial, bound, mask=masks[j], level=new_price*multiple)
                slope = sum(trial[:sum(masks[j].shape)])
                lower.append(bound-(delta*slope)//BASE_SCALE)
        finally:
            proof.S = BASE_SCALE
        points.append(point)
        old_budget.append(max(lower))
        new_budget.append(max(bound for j, trial, bound in checks))
    raw_forms = proof.lower_forms(source_lowers)
    shifted = [[v+delta if j < 3 else v for j, v in enumerate(form)] for form in raw_forms]
    for gram in data['grams']:
        proof.lower(*gram, mask=A, level=new_price)
    shifted.extend(proof.lower_forms(data['grams']))
    rows_old, rows_new = [], []
    patch = data['patch']
    replacements = data['refinement']['replacements']
    for j, cone in enumerate(cones):
        original_mix = source_mixtures[j]
        if str(j) in replacements:
            for replacement in replacements[str(j)]:
                rows_new.append(replacement)
                rows_old.append(replacement[:5]+original_mix)
        else:
            rows_new.append(cone+patch.get(str(j), original_mix))
            rows_old.append(cone+original_mix)
    proof.cover(points, old_budget, raw_forms, rows_old)
    proof.cover(points, new_budget, shifted, rows_new)
    print('Verified rooted comparisons for words', words, 'over', old_price,
          'to', new_price, '/', BASE_SCALE, 'with', len(rows_new), 'cones', flush=True)


def reflection_caps():
    trials = read_cert((HERE/'subcubic-low-caps.json').read_text())
    specs = {
        'q3-p2': (1, (5, 5), 1, '1.291194488'),
        'q3-p3': (1, (5, 5, 5), 1, '1.290527315'),
        'q3-p3-side': (1, (5,), 2, '1.290527315'),
        'q3-long': (1, (), 3, '1.289166'),
        'q3-end2': (1, (5, 3), 22, '1.288866'),
        'q3-end3': (1, (5, 5, 3), 14, '1.288999'),
    }
    for name, (left, word, right, limit) in specs.items():
        weights, width = trials[name]
        A = greedy.cell(*interval3.reflected(left, word, right))
        _, high = greedy.estimates(A, weights, width)
        proof.check(high < Fraction(limit), ('reflection upper comparison', name))
    weights = read_cert((HERE/'interval3.json').read_text())[0]
    _, high = greedy.estimates(greedy.cell(5, [0]), weights, 22)
    proof.check(high < Fraction('1.288545'), 'spacing-five upper comparison')
    print('Verified reflection caps below 1.291194488 for k=2 and 1.290527315 for k=3', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full', action='store_true', help='also replay the original comparisons')
    parser.add_argument('--advanced', action='store_true', help='replay the refined comparison certificates')
    options = parser.parse_args()
    if options.full:
        interval3.endpoints()
        interval3.overlap(Fraction('1.0125'), Fraction(interval3.LOW, proof.S), 42,
                          Fraction('0.000006'))
        interval3.comparison(HERE/'interval3.json.xz', *interval3.tails(), interval3.LOW, interval3.HIGH)
    weights = read_cert((HERE/'interval3.json').read_text())[1]
    comb_lower, _ = greedy.estimates(greedy.cell(3, [0]), weights, 19, True)
    proof.check(comb_lower > Fraction(HIGH, proof.S), 'spacing-three comb is above the interval')
    extend(extras=read_cert((HERE/'subcubic-low.json').read_text()))
    if options.advanced:
        with lzma.open(HERE/'subcubic-low-advanced.json.xz', 'rt') as source:
            phases = read_cert(source.read())
        proof.check([(p['price'], tuple(p['words'])) for p in phases[:3]] == [
            (1290534000000, (0, 1, 2)), (1291204000000, (1, 2)), (1291204000000, (0, 1, 2))],
                    'advanced comparison coverage')
        proof.check([list(p.get('override', {})) for p in phases] == [[], [], ['0']],
                    'unchanged comparison words')
        proof.check(phases[2]['override']['0'][0] == [3, 5, 5, 3], 'replacement word')
        for phase in phases:
            proof.check(comb_lower > Fraction(phase['price'], proof.S), 'upper spacing-three bound')
            advanced(phase)
        reflection_caps()
