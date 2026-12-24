"""Reproduce the exact checks offline. Use --solve for the optional numerical run."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
MANIFEST = ROOT / 'SHA256SUMS.txt'
PYTHON = [sys.executable, '-B']


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def inventory():
    expected = {}
    for entry in MANIFEST.read_text(encoding='ascii').splitlines():
        digest, name = entry.split('  ', 1)
        require(re.fullmatch('[a-f0-9]{64}', digest), 'Invalid checksum')
        require(name not in expected, 'Duplicate file in inventory')
        expected[name] = digest

    actual = {}
    for item in ROOT.rglob('*'):
        if '__pycache__' in item.parts:
            continue
        require(not item.is_symlink(), f'Symbolic link in archive {item.name}')
        if item.is_file() and item != MANIFEST:
            actual[item.relative_to(ROOT).as_posix()] = hashlib.sha256(item.read_bytes()).hexdigest()

    differences = sorted(k for k in set(actual) | set(expected) if actual.get(k) != expected.get(k))
    require(not differences, f'Inventory mismatch {differences}')
    print(f'PASS  SHA-256 for {len(actual)} files', flush=True)


def unique(pairs):
    result = dict(pairs)
    require(len(pairs) == len(result), 'Duplicate JSON key')
    return result


def canonical(data):
    obj = json.loads(data, object_pairs_hook=unique)
    return json.dumps(obj, sort_keys=True, allow_nan=False)


def run(command, path):
    return subprocess.check_output(command, cwd=path, text=True, encoding='utf-8')


def compare(name, runtime):
    script = ROOT / name
    reference = script.with_suffix('.json')
    result = run([*runtime, script.name], script.parent)
    require(canonical(result) == canonical(reference.read_bytes()), f'Unexpected results in {name}')
    print(f'PASS  {name}', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--hashes', action='store_true', help='check file inventory only')
    mode.add_argument('--solve', action='store_true', help='also solve the symmetric sensor LPs with SciPy')
    args = parser.parse_args()
    require(sys.version_info >= (3, 11), 'Use Python 3.11 or later')
    require(__debug__ and not os.getenv('PYTHONOPTIMIZE'), 'Keep Python assertions enabled')
    inventory()
    if args.hashes:
        return

    node = shutil.which('node')
    require(node, 'Install Node.js 18 or later and place node on PATH')
    version = run([node, '--version'], ROOT).strip()
    require(int(version.lstrip('v').split('.')[0]) >= 18, 'Use Node.js 18 or later')
    print(f'Python {sys.version.split()[0]} and Node.js {version}', flush=True)
    compare('geometry/certificates.mjs', [node])
    for name in ('geometry/independent.py', 'geometry/orientation.py', 'geometry/interpolation.py', 'geometry/obstruction.py',
                 'sensors/check.py', 'sensors/asymmetric.py', 'sensors/contacts.py'):
        compare(name, PYTHON)
    if args.solve:
        versions = run([*PYTHON, '-c', 'import numpy, scipy; print(numpy.__version__, scipy.__version__)'], ROOT)
        print('NumPy and SciPy', versions.strip(), flush=True)
        print(run([*PYTHON, 'symmetric.py'], ROOT / 'sensors').strip(), flush=True)
        print('PASS  sensors/symmetric.py', flush=True)

    print('PASS  All requested checks completed')


if __name__ == '__main__':
    main()
