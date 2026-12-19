#!/usr/bin/env python3
"""Export just the authenticated normalized coefficients for local reconstruction."""
import argparse
from pathlib import Path

from run_frozen_flat_top_leading import put, sh
from verify_frozen_flat30_prime_power import assemble


def run(root,digits,out,last=None):
    c,b,y,m=assemble(root,digits,last,coefficients_only=True)
    v=y['coefficients']
    stages=c['digits_verified'] if last is None else last
    assert m==c['prime']**stages
    put(out,dict(schema='11d-PBW30-normalized-coefficient-prime-power-v1',
        prime=c['prime'],exponent=stages,modulus=str(m),
        digit_status_sha256=sh(digits/'prime-power-status.json'),
        digit_sha256=[x['digit_sha256'] for x in c['digits'][:stages]],
        common_pivots_sha256=b['common_pivots_sha256'],
        source_coordinates_sha256=b['source_coordinates_sha256'],
        coefficient_shape=list(v.shape),coefficients=[str(a) for a in v.ravel()]))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','digits','out'):p.add_argument(k,type=Path)
    p.add_argument('--last',type=int)
    run(**vars(p.parse_args()))
