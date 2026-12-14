"""Run all arithmetic checks for the classification argument."""
from pathlib import Path
import sys
import subprocess
from time import monotonic

files = [
    'verify_density', 'verify_spinor_gap', 'verify_coupled_gap',
    'verify_c15', 'verify_rounding', 'verify_shift', 'verify_joint',
    'verify82', 'verify_half', 'verify_nash', 'verify_svariance',
    'verify_dirac_rows', 'verify_bootstrap', 'verify_boost_nash',
    'hs_audit_constants', 'hs_audit_gap', 'hs_verify_radial', 'hs_verify_envelope', 'hs_verify_vrows',
    'hs_verify_theta', 'hs_verify_theta6', 'hs_verify_sign',
    'hs_verify_sign6', 'hs_verify_flex',
    'verify_rank4', 'verify_rank3', 'verify_rank2'
]
if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    root = Path(__file__).resolve().parent
    start = monotonic()
    for test in files:
        print('Checking', test, flush=True)
        subprocess.run([sys.executable, '-B', test+'.py'], check=True, cwd=root)
        print('Passed', test, 'at', round(monotonic()-start,1), 'seconds', flush=True)
    print('All',len(files),'checks passed.')
