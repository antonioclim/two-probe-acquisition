"""Exact ticket-policy calculator for the second five-probe profile in Section 6.

Example from the archive root:
    python3 -B Quotas/policy.py Quotas/examples/600.json

Every calculation uses rational arithmetic. A valid input yields a JSON report,
including when the specified ceiling is unattainable or the lottery breaches it.
"""
import argparse
from fractions import Fraction as F
import json
from math import ceil
from pathlib import Path
import re

P = ('-', '1', '2', '3', '4', '5', '12', '13', '14', '15',
     '23', '24', '25', '34', '35', '45')
J = ('3', '4', '5')
X = tuple(i+j for i in '12' for j in J)
ZERO, HALF, BASE = F(0), F(1, 2), F(5, 12)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique(pairs):
    out = {}
    for key, value in pairs:
        require(key not in out, f'Duplicate key {key!r}')
        out[key] = value
    return out


def rational(s, name):
    """Use strings for decimals and fractions to avoid binary rounding."""
    if type(s) is int:
        return F(s)
    require(isinstance(s, str) and re.fullmatch(r'[0-9]+(?:\.[0-9]+|/[0-9]+)?', s),
            f'{name} must be a non-negative integer, decimal string or fraction string')
    try:
        return F(s)
    except ZeroDivisionError as exc:
        raise ValueError(f'Zero denominator in {name}') from exc


def validate(data):
    fields = {'a', 'quota', 'ratio_cap', 'total', 'tickets'}
    require(isinstance(data, dict) and set(data) == fields,
            'Required fields are a, quota, ratio_cap, total and tickets, with no extras')
    a, m, rho = (rational(data[k], k) for k in ('a', 'quota', 'ratio_cap'))
    require(a > 1, 'a must exceed 1')
    require(0 <= m <= 1, 'quota must be in [0,1]')
    require(rho >= 1, 'ratio_cap must be at least 1')
    n, t = data['total'], data['tickets']
    require(type(n) is int and n > 0, 'total must be a positive integer')
    require(isinstance(t, dict) and t.keys() <= set(P),
            'tickets must be an object with purchase labels from ' + ', '.join(P))
    require(all(type(v) is int and v >= 0 for v in t.values()),
            'Each ticket count must be a non-negative integer')
    require(sum(t.values()) == n, 'Ticket counts must sum to total')
    require(t.get('12', 0) == n*m, 'Count for 12 must equal total times the exact quota')
    return a, m, rho, n, {k: t.get(k, 0) for k in P}


def rows(a, q):
    """Nine compatible expected losses in equation (18a)."""
    lam = (a+1)/(2*a+3)
    losses = {}
    for j in J:
        losses['A'+j] = (1-q['2'+j])/2
        losses['B'+j] = lam*(1-q['1'+j])
        losses['C'+j] = (1-q['1'+j])/2-q['12']/6
    return losses


def floors(a, m, w):
    lam = (a+1)/(2*a+3)
    u = max(ZERO, 1-2*w-m/3, 1-w/lam)
    v = max(ZERO, 1-2*w)
    return {k: u if k[0] == '1' else v for k in X}


def tv(p, q):
    return sum(abs(p[k]-q[k]) for k in P)/2


def repair(t, required):
    """Meet integer minima at unchanged total and quota, moving fewest tickets."""
    fixed = t.copy()
    moves = []
    # Prefer unused purchases as donors. Never move a ticket from purchase 12.
    donors = tuple(k for k in P if k != '12' and k not in X) + X
    for target in X:
        deficit = required[target]-fixed[target]
        if deficit <= 0:
            continue
        for donor in donors:
            available = fixed[donor]-required.get(donor, 0)
            if available <= 0:
                continue
            count = min(deficit, available)
            fixed[donor] -= count
            fixed[target] += count
            deficit -= count
            moves.append({'from': donor, 'to': target, 'count': count})
            if deficit == 0:
                break
        if deficit:
            raise ArithmeticError('Insufficient tickets despite grid feasibility')
    return fixed, moves


def continuous(a, m, w, W, opt, f):
    """Distinguish a farthest feasible lottery from a guaranteed safe ball."""
    feasible = w >= W
    max_quota = min(F(1), 6*w-2, 3*(4*a+5)*w/(a+1)-5) if w >= BASE else None
    active = [x for x in X if f[x] > 0]
    D = safe = witness = best = centre = centre_ratio = None
    if feasible:
        D = min(12*w-5, max_quota-m)
        safe = 1-m if w >= HALF else 2*(w-W)
        margin = min((opt[x]-f[x] for x in active), default=1-m)
        witness = dict.fromkeys(P, ZERO)
        witness.update(f)
        witness['12'], witness['34'] = m, D
        best = D/len(active) if active else 1-m
        if active:
            centre = dict.fromkeys(P, ZERO)
            centre['12'] = m
            centre.update({x: f[x]+best for x in active})
            loss = max(rows(a, centre).values())
            centre_ratio = 1+(a-1)*loss
            if (sum(centre.values()) != 1 or loss > w
                    or min(centre[x]-f[x] for x in active) != best):
                raise ArithmeticError('Inconsistent robust centre')
        if (safe != margin or not 0 <= safe <= best <= D <= 1-m or
                sum(witness.values()) != 1 or tv(opt, witness) != D or
                max(rows(a, witness).values()) > w):
            raise ArithmeticError('Inconsistent total variation bounds')
    return {
        'quota_feasible': feasible, 'maximum_quota': max_quota,
        'whole_slice': w >= HALF, 'floors': f,
        'positive_floor_count': len(active),
        'guaranteed_tv_radius_at_optimum': safe,
        'maximum_safe_tv_radius': best, 'robust_centre': centre,
        'centre_expected_ratio': centre_ratio,
        'maximum_tv': D, 'maximum_tv_policy': witness,
        'lower_quota_diameter': max_quota-m if feasible else None
    }


def grid(a, n, rho, t, f):
    """Optimise the safe number of ticket changes on the prescribed grid."""
    required = {x: ceil(n*f[x]) for x in X}
    free = n-t['12']-sum(required.values())
    deficits = {x: max(0, required[x]-t[x]) for x in X}
    active = [x for x in X if required[x] > 0]
    moves = fixed = changes = repaired_ratio = best = centre = safe = None
    if free >= 0:
        changes = sum(deficits.values())
        fixed, moves = repair(t, required)
        adjusted = {key: F(value, n) for key, value in fixed.items()}
        repaired_ratio = 1+(a-1)*max(rows(a, adjusted).values())
        if (repaired_ratio > rho or sum(fixed.values()) != n or fixed['12'] != t['12']
                or sum(abs(t[x]-fixed[x]) for x in P) != 2*changes):
            raise ArithmeticError('Invalid repair')
        if not changes:
            safe = min((t[x]-required[x] for x in active), default=n-t['12'])
        best = n-t['12']
        if active:
            best, remainder = divmod(free, len(active))
            centre = dict.fromkeys(P, 0)
            centre['12'] = t['12']
            for x in active:
                centre[x] = required[x]+best
            centre['34'] = remainder
            if (sum(centre.values()) != n or
                    min(centre[x]-required[x] for x in active) != best):
                raise ArithmeticError('Invalid grid centre')
    return {
        'quota_feasible': free >= 0, 'minimum_counts': required,
        'spare_after_minima': free, 'deficits': deficits,
        'minimum_reassignments': changes, 'moves': moves,
        'repaired_tickets': fixed, 'repaired_expected_ratio': repaired_ratio,
        'submitted_safe_changes': safe, 'maximum_safe_changes': best,
        'one_robust_centre': centre
    }


def evaluate(data):
    a, m, rho, n, t = validate(data)
    q = {k: F(t[k], n) for k in P}
    w = (rho-1)/(a-1)
    W = max(BASE, (2+m)/6, (a+1)*(5+m)/(3*(4*a+5)))
    opt = dict.fromkeys(P, ZERO)
    opt.update(floors(a, m, W))
    opt['12'] = m
    if sum(opt.values()) != 1 or max(rows(a, opt).values()) != W:
        raise ArithmeticError('Inconsistent optimum')
    losses = rows(a, q)
    H = max(losses.values())
    ratio = 1+(a-1)*H
    f = floors(a, m, w)
    b = max(HALF, 2*a/(2*a+3))
    band = a > F(3, 2) and F(5, 4)/(a+1) < m < 3/(2*a+3)
    k = 1 if m == 1 else 3 if m >= b else 6
    integer = grid(a, n, rho, t, f)
    if (H <= w) != (sum(integer['deficits'].values()) == 0):
        raise ArithmeticError('Row and ticket checks disagree')
    return {
        'a': a, 'quota': m, 'ratio_cap': rho, 'normalised_ceiling': w,
        'optimum': {
            'normalised_loss': W, 'expected_ratio': 1+(a-1)*W,
            'probabilities': opt, 'minimum_rows_for_value': k,
            'minimum_rows_for_tv_curve': 9 if band else k
        },
        'continuous': continuous(a, m, w, W, opt, f),
        'submitted': {
            'total': n, 'tickets': t, 'normalised_row_losses': losses,
            'worst_rows': sorted(key for key in losses if losses[key] == H),
            'normalised_loss': H, 'expected_ratio': ratio,
            'above_cap_by': max(ZERO, ratio-rho), 'passes': ratio <= rho,
            'tv_from_optimum': tv(q, opt)
        },
        'grid': integer
    }


def read_policy(path):
    return evaluate(json.loads(path.read_text(encoding='utf-8'), object_pairs_hook=unique))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('policy', type=Path, help='UTF-8 JSON ticket file')
    args = parser.parse_args()
    try:
        report = read_policy(args.policy)
        result = json.dumps(report, indent=2, default=str)
    except (OSError, ValueError, RecursionError) as exc:
        parser.error(str(exc))
    print(result)


if __name__ == '__main__':
    main()
