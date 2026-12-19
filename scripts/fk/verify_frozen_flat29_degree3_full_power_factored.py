#!/usr/bin/env python3
"""Replay every PBW29 degree-three literal row at a certified prime power."""

import argparse
from pathlib import Path

import numpy as np

from run_frozen_flat_top_leading import load, put, sh
from verify_frozen_flat30_prime_power import assemble
from verify_frozen_flat30_rational_factored import apply_literal


def run(root,digits,roots,kit,prior,template,layout,out,operator_cache=None):
    out.mkdir(parents=True,exist_ok=True)
    R=load(roots)
    C,b,Y,M=assemble(root,digits)
    assert R['all_signed_root_and_literal_pivot_residuals_zero_mod_power']
    assert R['lift_status_sha256']==sh(digits/'prime-power-status.json')
    assert R['modulus']==str(M) and R['modulus_bits']==M.bit_length()
    assert b['source_coordinates_sha256']==sh(template/'source-keys.u32')
    assert sum(q['rows'] for q in R['signed_root_checks'].values())==1028130
    x=Y['weighted_source']
    xy=np.where(x>M//2,x-M,x)
    receipt=apply_literal(kit,prior,template,layout,xy,1,out,modulus=M,operator_cache=operator_cache)
    assert receipt['typed_total_rows']==509964
    assert receipt['weighted_literal_A3_rows']==207784
    assert receipt['weighted_literal_metric_rows']==71759
    assert receipt['nonzero_normalization_rows']>0
    put(out/'literal-full-prime-power-factored.json',dict(**receipt,prime=C['prime'],
        digits=C['digits_verified'],modulus_bits=M.bit_length(),modulus=str(M),
        all_literal_residuals_zero_mod_power=receipt['literal_nonzero_residual_rows']==0,
        characteristic_zero_claim=False,root_receipt_sha256=sh(roots),
        digit_status_sha256=R['lift_status_sha256']))
    print('full-layout residual rows modulo the certified power:',
          receipt['literal_nonzero_residual_rows'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','digits','roots','kit','prior','template','layout','out'):
        p.add_argument(k,type=Path)
    p.add_argument('--operator-cache',type=Path)
    run(**vars(p.parse_args()))
