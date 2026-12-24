"""Run the offline checks for Buying two probes under unknown dependence."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def inventory(base):
    manifest = base / 'SHA256SUMS.txt'
    expected = {}
    for line in manifest.read_text(encoding='ascii').splitlines():
        digest, name = line.split('  ', 1)
        if name in expected:
            raise ValueError(f'Duplicate entry {name}')
        expected[name] = digest
    actual = {}
    for path in base.rglob('*'):
        relative = path.relative_to(base)
        if (base == ROOT and relative.parts[0] == '.git' and
                (base / '.git').is_dir() and not (base / '.git').is_symlink()):
            continue
        if '__pycache__' in relative.parts:
            continue
        if path.is_symlink():
            raise ValueError(f'Symbolic link {path.name}')
        if path.is_file() and path != manifest:
            name = path.relative_to(base).as_posix()
            actual[name] = hashlib.sha256(path.read_bytes()).hexdigest()
    diff = sorted(k for k in set(expected) | set(actual) if expected.get(k) != actual.get(k))
    if diff:
        raise ValueError(f'SHA-256 inventory mismatch {diff}')
    print(f'PASS  {manifest.relative_to(ROOT)} covers {len(actual)} files', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--integrity-only', action='store_true', help='check both SHA-256 inventories')
    mode.add_argument('--examples', action='store_true', help='also run the procurement and ticket examples')
    mode.add_argument('--exact', action='store_true', help='run all checks except the numerical solves')
    args = parser.parse_args()
    if sys.version_info < (3, 11) or not __debug__ or os.getenv('PYTHONOPTIMIZE'):
        raise SystemExit('Use Python 3.11 or later with assertions enabled and PYTHONOPTIMIZE unset.')
    inventory(ROOT)
    inventory(ROOT / 'Verification')
    if args.integrity_only:
        return
    jobs = ['examples.py --check', 'Quotas/test_policy.py', 'repair.py', 'repair_quota.py']
    if not args.examples:
        jobs[2] += ' --check'
        import sympy
        print('Python', sys.version.split()[0], 'SymPy', sympy.__version__)
        extra, lp = ('', '') if args.exact else (' --solve', ' --lp')
        jobs.extend(['Verification/verify.py' + extra, 'allocation.py',
                     'Figures/figure.py --check', 'Quotas/geometry_lp.py --certificates',
                     'Quotas/lotteries.py' + lp, 'Quotas/exact.py', 'Quotas/availability.py' + lp,
                     'Checks/identities.py', 'Checks/weights.py', 'Checks/refinements.py',
                     'Checks/calibrate.py', 'Checks/hidden_pairs.py' + lp,
                     'repair_exact.py --compare', 'repair_curve.py', 'Checks/reports.py',
                     'Checks/pair_certificate.py', 'Checks/partial_calibration.py',
                     'Calibration/panels.py', 'Calibration/independent.py', 'Checks/profile_lp.py', 'Checks/quota_projection.py',
                     'Calibration/cube.py', 'Calibration/targets.py', 'Calibration/stress.py',
                     'Checks/budget11.py', 'Calibration/wine11.py',
                     'Calibration/contacts.py', 'Checks/negotiation.py'])
        if not args.exact:
            import numpy, scipy
            print('NumPy', numpy.__version__, 'SciPy', scipy.__version__)
            jobs.extend(['Quotas/geometry_lp.py --check',
                         'Quotas/independent.py Quotas/geometry_lp.json',
                         'Quotas/safety_lp.py Quotas/geometry_lp.json',
                         'Checks/deformation_geometry.py', 'Checks/deformation_lp.py',
                         'Checks/exposure.py', 'Checks/availability.py',
                         'Checks/weak_transfer.py', 'Checks/repair_mip.py', 'Calibration/score.py', 'Calibration/score_oracle.py'])
    env = dict(os.environ, PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1',
               OMP_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')
    for job in jobs:
        print('\nRunning', job, flush=True)
        subprocess.run([sys.executable, '-B', *job.split()], check=True, cwd=ROOT, env=env)
    print(f'\nPASS  {len(jobs)} requested programmes completed.')


if __name__ == '__main__':
    main()
