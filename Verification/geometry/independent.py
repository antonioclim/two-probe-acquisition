"""Audit the direct bound in Section F4 of Online Resource 1 using exact fractions and a centred cube.

Pass the path to direct.json, or place the script in the same directory.
No other data file, solver or verifier is required. All results go to stdout.
"""
import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
import json
from math import comb
from pathlib import Path


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def distinct(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), 'repeated certificate key')
    return obj


def cases():
    """Enumerate graphs and comparisons by two independent binary masks."""
    for n in (4, 5):
        number = {e: k for k, e in enumerate(combinations(range(n), 2))}
        for graph in range(1 << len(number)):
            if graph.bit_count() <= 2 * n - 4:
                continue
            edges = tuple(e for e in number if graph & (1 << number[e]))
            triangles = []
            for a, b, c in combinations(range(n), 3):
                left, right, long = (a, b), (b, c), (a, c)
                if {left, right, long}.issubset(edges):
                    triangles.append((left, right, long))
            prefix = str(n) + '_' + ''.join(str(number[e]) for e in edges) + '-'
            for mask in range(1 << len(triangles)):
                oriented = []
                for t, (left, right, long) in enumerate(triangles):
                    if mask & (1 << t):
                        left, right = right, left
                    oriented.append((left, right, long))
                key = prefix + ''.join(str(number[i]) for i, _, _ in oriented)
                yield key, n, edges, oriented


def constraints(edges, triangles):
    """Produce (scale, upper bound, coefficients) in the order of Section S3.

    Use the natural fractional inequalities. Multiplying both sides by scale
    gives the integer row used to store its dual weight in direct.json.
    """
    yield 10, Q(1, 10), {'u': 1}
    for t, (i, j, long) in enumerate(triangles):
        small, big = ('r', i), ('r', j)
        yield 1, 0, {small: 1, big: -1}
        yield 1, 0, {('sigma', t): 1, small: -1}
        yield 1, 0, {('sigma', t): 1, ('r', long): -1}
        yield 10, 0, {('z', t): -1, small: Q(3, 5), 'u': -Q(2, 5)}
        yield 10, 0, {('z', t): -1, small: 1, 'u': -Q(21, 10),
                      ('b', i): -1, ('b', j): -1}

    for edge in edges:
        r, b = ('r', edge), ('b', edge)
        yield 2, 1, {r: 1, b: Q(5, 2)}
        group = [t for t, (_, _, long) in enumerate(triangles) if long == edge]
        for k in (1, 2):
            for selected in combinations(group, k):
                lhs = {r: 1, b: Q(5, 2) - k * Q(11, 10)}
                lhs.update({('z', t): 1 for t in selected})
                yield 10, 1, lhs


def minimum_slack(n, edges, triangles, certificate):
    """Minimise the residual slack after subtracting the selected row slacks.

    The target in Section F4 of Online Resource 1 is used without the factor of 1,000. For a cube
    coordinate x write x = (1 + y)/2, with -1 <= y <= 1. An affine function
    has minimum equal to its central value minus half the l1 norm of its
    coefficients in x. All arithmetic here is rational.
    """
    rows = list(constraints(edges, triangles))
    bound = 2 * n - 4
    constant = Q(bound)
    gradient = Counter({'u': bound})
    gradient.update({('r', e): -1 for e in edges})
    gradient.update({('sigma', t): -Q(1, 1000) for t in range(len(triangles))})
    used = set()
    require(type(certificate) is list, 'certificate must be a list')
    for item in certificate:
        require(type(item) is list and len(item) == 3, 'malformed triple')
        require(all(type(v) is int and abs(v) < 2 ** 53 for v in item),
                'invalid integer')
        index, numerator, denominator = item
        require(0 <= index < len(rows) and index not in used, 'invalid row')
        require(min(numerator, denominator) > 0, 'non-positive weight')
        used.add(index)
        scale, upper, lhs = rows[index]
        weight = Q(numerator * scale, denominator * 1000)
        constant -= weight * upper
        for column, coefficient in lhs.items():
            gradient[column] += weight * coefficient
    centre = constant + Q(sum(gradient.values()), 2)
    radius = Q(sum(map(abs, gradient.values())), 2)
    require(centre >= radius, 'negative margin')
    return centre - radius


def coverage(actual, expected):
    require(actual == expected, 'missing or unexpected case')


def negative_tests(certificates, expected):
    key, n, edges, triangles = next(cases())
    cert = certificates[key]
    first = cert[0]
    index, num, den = first
    require(key == '4_01234-00', 'wrong anchor case')

    def check(replacement):
        minimum_slack(n, edges, triangles, replacement)

    tests = {
        'empty': lambda: check([]),
        'weight_halved': lambda: check([[r, p, 2*q] for r, p, q in cert]),
        'repeated_row': lambda: check(cert + [first]),
        'negative_weight': lambda: check([[index, -num, den]] + cert[1:]),
        'zero_denominator': lambda: check([[index, num, 0]] + cert[1:]),
        'boolean_index': lambda: check([[False, num, den]] + cert[1:]),
        'negative_index': lambda: check([[-1, num, den]] + cert[1:]),
        'oversized_integer': lambda: check([[index, 2**53, den]] + cert[1:]),
        'float': lambda: check([[index, float(num), den]] + cert[1:]),
        'missing_graph': lambda: coverage(set(certificates) - {key}, expected),
        'extra_graph': lambda: coverage(set(certificates) | {'extra'}, expected),
        'duplicate_key': lambda: json.loads('{"x":[],"x":[]}', object_pairs_hook=distinct)
    }
    rejected = {}
    for name, test in tests.items():
        try:
            test()
        except ValueError as exc:
            rejected[name] = str(exc)
        else:
            raise ValueError('mutation accepted ' + name)
    return rejected


def audit(path):
    certificates = json.loads(path.read_bytes(), object_pairs_hook=distinct)
    require(type(certificates) is dict, 'expected a keyed object')
    expected = set()
    groups = {}
    graphs = set()
    positives = []
    for key, n, edges, triangles in cases():
        require(key not in expected, 'repeated generated case')
        expected.add(key)
        require(key in certificates, 'missing case ' + key)
        cert = certificates[key]
        try:
            margin = minimum_slack(n, edges, triangles, cert)
        except ValueError as exc:
            raise ValueError(key + ' ' + str(exc)) from exc
        group = str(n) + 'v' + str(len(edges)) + 'e'
        g = groups.setdefault(group, Counter())
        g['cases'] += 1
        g['zero_margins'] += (margin == 0)
        g['positive_multipliers'] += len(cert)
        graphs.add((n, edges))
        if margin > 0:
            positives.append((margin, key))

    coverage(set(certificates), expected)
    total_graphs = sum(comb(comb(n, 2), k) for n in (4, 5)
                       for k in range(2*n - 3, comb(n, 2) + 1))
    require(len(graphs) == total_graphs and len(expected) == 4544,
            'enumeration count')
    smallest, example = min(positives)
    return {
        'graphs': len(graphs),
        'cases': len(expected),
        'zero_margins': len(expected) - len(positives),
        'positive_multipliers': sum(map(len, certificates.values())),
        'smallest_positive_unscaled_margin': str(smallest),
        'example_with_this_margin': example,
        'groups': groups,
        'rejected': negative_tests(certificates, expected),
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('file', nargs='?', type=Path,
                        default=Path(__file__).resolve().with_name('direct.json'))
    print(json.dumps(audit(parser.parse_args().file), indent=2, sort_keys=True))
