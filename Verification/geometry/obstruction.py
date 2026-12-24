"""Show why bounding a triangle solely from its smaller short-edge weight can fail."""

from fractions import Fraction as Q
from itertools import combinations
import json


def credit(m):
    return (3 * m + 2 * m * m) / 5


if not __debug__:
    raise SystemExit('Run with assertions enabled')

m = Q(1, 20)
n = 1 - credit(1 - credit(m))
r = {12: 1, 13: 1 - credit(m), 15: 1 - credit(n), 23: m,
     24: 1 - credit(m), 25: n, 34: 1, 45: 1}
triangles = []
for i, j, k in combinations(range(1, 6), 3):
    left, long, right = 10 * i + j, 10 * i + k, 10 * j + k
    if all(e in r for e in [left, long, right]):
        triangles.append(f'{i}{j}{k}')
        assert r[long] + credit(min(r[left], r[right])) == 1

assert len(triangles) == 4 and all(0 < x <= 1 for x in r.values())
excess = sum(r.values()) - 6
violation = r[13] + Q(7, 10) * m - Q(3, 100) * (1 - r[12]) - 1
assert excess > 0 and violation > 0
print(json.dumps({
    'weights': {e: str(x) for e, x in r.items()},
    'tight_triangles': triangles,
    'excess_over_six': str(excess),
    'violation_on_123': str(violation)
}, indent=2))
