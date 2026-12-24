"""Regression tests for policy.py. Run with Python 3.11+ from any directory."""
from collections import deque
from fractions import Fraction as F
import json
from pathlib import Path
import subprocess
import sys
import unittest

import policy


ROOT = Path(__file__).resolve().parent
EXAMPLES = ROOT/'examples'
RADII = json.loads((ROOT/'geometry_lp.json').read_text(encoding='utf-8'))


def fixture(name):
    return policy.read_policy(EXAMPLES/(name+'.json'))


def case(n, tickets, cap, a='3'):
    return {'a': a, 'quota': str(F(tickets.get('12', 0), n)), 'ratio_cap': cap,
            'total': n, 'tickets': tickets}


def compositions(n, d):
    """Weak compositions into d labelled counts."""
    if d == 1:
        yield (n,)
    else:
        for i in range(n+1):
            for rest in compositions(n-i, d-1):
                yield (i,)+rest


def distances(sources):
    """Breadth-first search with one edge for each single-ticket move."""
    dist = {t: 0 for t in sources}
    todo = deque(dist)
    while todo:
        t = todo.popleft()
        for i, count in enumerate(t):
            if count:
                for j in range(len(t)):
                    if i != j:
                        r = list(t)
                        r[i] -= 1
                        r[j] += 1
                        key = tuple(r)
                        if key not in dist:
                            dist[key] = dist[t]+1
                            todo.append(key)
    return dist


class PolicyTests(unittest.TestCase):
    def test_examples(self):
        ref = fixture('600')
        self.assertEqual(ref['continuous']['maximum_quota'], F(71, 200))
        self.assertEqual(ref['submitted']['tv_from_optimum'], F(13, 600))
        self.assertEqual(ref['continuous']['maximum_tv'], F(13, 600))
        self.assertEqual(ref['continuous']['guaranteed_tv_radius_at_optimum'], F(13, 3825))
        self.assertEqual(ref['continuous']['maximum_safe_tv_radius'], F(13, 3600))
        self.assertEqual(ref['grid']['spare_after_minima'], 13)
        self.assertEqual(ref['grid']['maximum_safe_changes'], 2)
        self.assertEqual(ref['submitted']['expected_ratio'], F(46, 25))
        before, after = fixture('1800_before'), fixture('1800_after')
        self.assertEqual(before['submitted']['worst_rows'], ['C3', 'C4', 'C5'])
        self.assertEqual(before['submitted']['normalised_loss'], F(1513, 3600))
        self.assertEqual(before['submitted']['expected_ratio'], F(3313, 1800))
        self.assertEqual(before['submitted']['tv_from_optimum'], F(1, 24))
        self.assertEqual(before['optimum']['minimum_rows_for_value'], 6)
        self.assertEqual(before['optimum']['minimum_rows_for_tv_curve'], 9)
        self.assertEqual(before['grid']['minimum_reassignments'], 3)
        self.assertEqual(before['grid']['repaired_tickets'], after['submitted']['tickets'])
        self.assertEqual(after['submitted']['tv_from_optimum'], F(1, 25))
        self.assertEqual(after['submitted']['expected_ratio'], F(46, 25))
        invalid_grid = fixture('120_grid')
        self.assertTrue(invalid_grid['continuous']['quota_feasible'])
        self.assertFalse(invalid_grid['grid']['quota_feasible'])
        self.assertIsNone(invalid_grid['grid']['minimum_reassignments'])
        self.assertEqual(invalid_grid['grid']['spare_after_minima'], -1)
        self.assertEqual(invalid_grid['submitted']['expected_ratio'], F(221, 120))

    def test_tv_and_centres(self):
        cap = fixture('30600_at_cap')['submitted']
        breach = fixture('30600_breach')['submitted']
        targeted = fixture('30600_targeted')['submitted']
        self.assertEqual(cap['tv_from_optimum']*30600, 104)
        self.assertEqual(cap['expected_ratio'], F(46, 25))
        self.assertEqual(breach['tv_from_optimum']*30600, 105)
        self.assertEqual(breach['above_cap_by'], F(1, 30600))
        self.assertEqual(targeted['tv_from_optimum']*30600, 663)
        self.assertEqual(targeted['expected_ratio'], F(46, 25))
        self.assertEqual(targeted['tickets'],
                         {k: 51*t for k, t in fixture('600')['submitted']['tickets'].items()})
        base = fixture('3600')
        submitted = base['submitted']['tickets']
        self.assertEqual(base['continuous']['robust_centre'],
                         {k: F(v, 3600) for k, v in submitted.items()})
        self.assertEqual(base['continuous']['centre_expected_ratio'], F(7439, 4050))
        self.assertEqual(base['grid']['submitted_safe_changes'], 13)
        for k in ('13', '14', '15', '23', '24', '25'):
            for delta in (13, 14):
                trial = submitted.copy()
                trial[k] -= delta
                trial['34'] += delta
                result = policy.evaluate(case(3600, trial, '1.84'))
                self.assertEqual(result['submitted']['passes'], delta == 13)
        nominal, centre = fixture('61200_nominal'), fixture('61200_centre')
        self.assertEqual(nominal['grid']['submitted_safe_changes'], 208)
        self.assertEqual(centre['grid']['submitted_safe_changes'], 221)
        self.assertEqual(nominal['grid']['one_robust_centre'], centre['submitted']['tickets'])
        self.assertEqual(centre['submitted']['tv_from_optimum']*61200, 39)
        self.assertEqual(centre['grid']['maximum_safe_changes'], 221)

    def test_boundaries(self):
        for count, k, curve in [(0, 6, 6), (75, 6, 6), (76, 6, 9), (80, 6, 6),
                                (159, 6, 6), (160, 3, 3), (239, 3, 3), (240, 1, 1)]:
            data = case(240, {'12': count, '-': 240-count}, '2')
            report = policy.evaluate(data)
            self.assertEqual(report['optimum']['minimum_rows_for_value'], k)
            self.assertEqual(report['optimum']['minimum_rows_for_tv_curve'], curve)
            self.assertTrue(report['continuous']['whole_slice'])
            self.assertEqual(report['continuous']['maximum_safe_tv_radius'], 1-F(count, 240))
            self.assertIsNone(report['continuous']['robust_centre'])
            self.assertEqual(report['grid']['maximum_safe_changes'], 240-count)
            self.assertIsNone(report['grid']['one_robust_centre'])
        tight = policy.evaluate(case(4, {'12': 1, '34': 3}, '11/6'))
        self.assertEqual(tight['continuous']['lower_quota_diameter'], F(1, 16))
        self.assertEqual(tight['continuous']['maximum_tv'], 0)
        self.assertEqual(tight['continuous']['maximum_safe_tv_radius'], 0)
        late = policy.evaluate(case(10, {'12': 7, '34': 3}, '1.94'))
        self.assertEqual(late['continuous']['positive_floor_count'], 3)
        self.assertEqual(late['continuous']['maximum_safe_tv_radius'], F(1, 25))
        self.assertEqual(late['grid']['one_robust_centre']['23'], 1)
        for cap in ('1', '1.84'):
            low = policy.evaluate(case(1, {'12': 1}, cap))
            self.assertFalse(low['continuous']['quota_feasible'])
            self.assertIsNone(low['continuous']['maximum_tv'])
            self.assertIsNone(low['grid']['repaired_tickets'])
        self.assertEqual(policy.evaluate(case(2, {'12': 1, '5': 1}, '1.24', '3/2'))
                         ['optimum']['minimum_rows_for_value'], 3)

    def test_16_purchases_and_all_stored_radii(self):
        """Compare every pure purchase directly with the stored two-state data."""
        self.assertEqual(set(policy.P), set(RADII['purchases']))
        for a, raw in RADII['radii_by_dilation'].items():
            for i, purchase in enumerate(RADII['purchases']):
                result = policy.evaluate(case(1, {purchase: 1}, '2', a))
                scores = result['submitted']['normalised_row_losses']
                for key, series in raw.items():
                    label = ('B' if '*' in key else 'C' if key[0] == '1' else 'A')+key[1]
                    radii = [F(v) for v in series]
                    self.assertEqual(scores[label], (max(radii)/radii[i]-1)/(F(a)-1))

    def test_grid_by_direct_enumeration(self):
        """Use raw radius ratios and an unweighted graph, independently of floors.

        Holding 12 fixed leaves six cross-pairs and a pool of nine identical
        columns. Moving any pooled ticket to a target costs exactly one move.
        The distance to the nearest violating (or compliant) assignment is
        unchanged by pooling because the other eight labels have identical cost.
        """
        labels = ('13', '14', '15', '23', '24', '25', '34')
        coefficients = []
        for series in RADII['radii_by_dilation']['3'].values():
            radii = [F(v) for v in series]
            best = max(radii)
            ratios = dict(zip(RADII['purchases'], (best/r for r in radii)))
            self.assertEqual(len({ratios[k] for k in ratios if k not in labels[:6]+('12',)}), 1)
            # All row ratios are multiples of 1/9 at factor three.
            row = [9*ratios[k] for k in labels+('12',)]
            self.assertTrue(all(x.denominator == 1 for x in row))
            coefficients.append(list(map(int, row)))

        for n, z, rho in [(6, 2, '1.84'), (10, 4, '1.98'), (12, 0, '1.98')]:
            good, bad = set(), set()
            for parts in compositions(n-z, 7):
                candidate = parts+(z,)
                highest = max(sum(t*c for t, c in zip(candidate, row)) for row in coefficients)
                (good if F(highest, 9*n) <= F(rho) else bad).add(parts)
            expected = distances(good)
            failures = distances(bad)
            best = max((failures[t]-1 for t in good), default=None)
            # Exhaust the grid for the reference answer and check the calculator
            # at deterministic sample points, including a best and a worst point.
            checked = set(sorted(good | bad)[::67])
            if good:
                checked.add(max(good, key=failures.get))
                checked.add(max(bad, key=expected.get))
            for t in checked:
                report = policy.evaluate(case(n, {'12': z, **dict(zip(labels, t))}, rho))
                grid = report['grid']
                self.assertEqual(t in good, report['submitted']['passes'])
                self.assertEqual(grid['minimum_reassignments'], expected.get(t))
                self.assertEqual(grid['maximum_safe_changes'], best)
                self.assertEqual(grid['submitted_safe_changes'], failures[t]-1 if t in good else None)
                if good:
                    centre = tuple(grid['one_robust_centre'][k] for k in labels)
                    self.assertEqual(failures[centre]-1, best)

    def test_ticket_centre(self):
        lottery = fixture('600')
        centre = fixture('600_centre')
        self.assertEqual(lottery['grid']['submitted_safe_changes'], 0)
        self.assertEqual(lottery['grid']['one_robust_centre'], centre['submitted']['tickets'])
        self.assertEqual(centre['grid']['submitted_safe_changes'], 2)
        for delta in (2, 3):
            t = centre['submitted']['tickets'].copy()
            t['23'] -= delta
            t['34'] += delta
            result = policy.evaluate(case(600, t, '1.84'))
            self.assertEqual(result['submitted']['passes'], delta == 2)

    def test_bad_inputs(self):
        valid = case(3, {'12': 1, '13': 2}, '1.84')
        bad = [
            [], {}, {**valid, 'unknown': 1}, {**valid, 'quota': '1/2'},
            {**valid, 'tickets': {'12': 1, '13': 1}}, {**valid, 'tickets': None},
            {**valid, 'tickets': {'12': 1, '13': 3, '14': -1}},
            {**valid, 'tickets': {'12': 1, '31': 2}},
            {**valid, 'tickets': {'12': 1, '13': True, '14': 1}},
            {**valid, 'tickets': {'12': 1, '13': 2.0}},
            {**valid, 'tickets': {'12': 1, '13': '2'}},
        ]
        for key, values in [('a', [1, '0', True, '1/0', 'inf', None, '1e10']),
                            ('quota', ['-1/3', '4/3', '1/0', 0.333]),
                            ('ratio_cap', [1.84, '0.99', '1,84', False, 'NaN']),
                            ('total', [0, -3, True, 3.0])]:
            bad.extend({**valid, key: v} for v in values)
        for obj in bad:
            with self.subTest(obj=obj):
                with self.assertRaises(ValueError):
                    policy.evaluate(obj)
        for text in ['{"a":3,"a":4}', '{"tickets":{"13":1,"13":2}}', '{']:
            with self.assertRaises(ValueError):
                json.loads(text, object_pairs_hook=policy.unique)

    def test_command(self):
        cmd = [sys.executable, '-B', str(ROOT/'policy.py')]
        for name in ('600', '1800_before'):
            out = subprocess.run(cmd+[str(EXAMPLES/(name+'.json'))],
                                 capture_output=True, check=True, text=True)
            data = json.loads(out.stdout)
            self.assertEqual(data['submitted']['passes'], name == '600')
            self.assertEqual(data['ratio_cap'], '46/25')
        invalid = subprocess.run(cmd+[str(ROOT/'geometry_lp.json')], capture_output=True)
        self.assertEqual(invalid.returncode, 2)
        self.assertIn(b'Required fields', invalid.stderr)


if __name__ == '__main__':
    unittest.main(verbosity=2)
