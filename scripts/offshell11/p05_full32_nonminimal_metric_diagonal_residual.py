#!/usr/bin/env python3
"""Bind the full-diagonal subtraction and evaluate its off-diagonal residual."""
from fractions import Fraction
from hashlib import sha256
import json
import p05_full32_nonminimal_metric_filtration_characters as W
import p05_full32_nonminimal_metric_five_radical_euler as A

P=A.ROOT/'docs/11d-offshell-work/P05'
FILES={
  'global_top_two_seeds':'a5a0c4db53793c66c2825d665a1825a0e089e6e018d22a36f2981199eab1e776',
  'trace_closure_cut':'9c71c022e02853c8260a2acdd0e4c852d86c925d7be5eb9215fb4fcfbe0e00f9',
  'filtration_characters':'4c4de4b1184baaf9cfbfa3a3e8a3179770290acf80c586610d79d6bee3b7e1c2',
}


def main():
    rec={}
    for suff,digest in FILES.items():
        raw=(P/f'p05_full32_nonminimal_metric_{suff}-20261203.json').read_bytes()
        assert sha256(raw).hexdigest()==digest
        rec[suff]=json.loads(raw)
    Q=rec['global_top_two_seeds']
    bound=rec['filtration_characters']
    p=Q['prime']
    # At v=e16, v^t C theta is theta1. It occurs at exterior position
    # zero, so the target is minus the single archived transverse cofactor.
    assert Q['top_word']==[1,2,3,4,7,14,31] and Q['top_rows'][1]=='v=e16'
    target=-Q['new_transverse_cofactor_residue']%p
    candidate=-Q['minor'][1][1]*pow(4,-1,p)%p
    residual=(target-candidate)%p
    fac=Fraction(rec['trace_closure_cut']['archived_metric_euler_factor_on_this_column'])
    scaled=residual*fac.numerator*pow(fac.denominator,-1,p)%p
    assert (target,candidate,residual,scaled)==(11126,20726,55921,600)

    # New diagonal codomain: lambda^5 theta_rad^6 theta_act, no spectator,
    # has the same compact character as the prior lambda^5 top-q0 target.
    # Its next slot lambda^6 theta_rad^6 has zero compact multiplicity.
    s=W.spin(4)
    r6=W.subtract(W.symmetric(s,6),W.symmetric(s,4))
    diag_next=W.mult(W.mul(W.exterior(s,6),r6,6),(0,)*4)
    diag=bound['active_q0_top_target_compact_singlets']-diag_next
    kernel=bound['active_q0_closed_compact_top_size']-diag
    assert (diag_next,diag,kernel)==(0,7,35)
    print(json.dumps({
       'schema':'p05-full32-nonminimal-metric-diagonal-residual-v1',
       'bound_receipts_sha256':FILES,
       'spectator_identification':'Theta(v)=v^T C theta',
       'diagonal_matching_multiplier':'-1/4 on the physically normalized B8',
       'off_diagonal_lambda':'e16+i e18',
       'off_diagonal_spectator':'e16',
       'six_radical_top_word':Q['top_word'],
       'prime':p,
       'raw_target_residue':target,
       'raw_diagonal_matching_candidate_residue':candidate,
       'raw_off_diagonal_residual':residual,
       'off_diagonal_residual_with_archived_metric_factor':scaled,
       'full_closed_top_dimension':bound['active_q0_closed_compact_top_size'],
       'diagonal_closed_top_dimension':diag,
       'diagonal_kernel_dimension':kernel,
       'scope':'Whole diagonal matched; off-diagonal residual nonzero for this global primitive. No exclusion or full-source membership.',
    },indent=2))


if __name__=='__main__':
    main()
