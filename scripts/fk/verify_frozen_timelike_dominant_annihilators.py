#!/usr/bin/env python3
"""Verify rank upper bounds from explicit integer relations, independent of FLINT rank."""
import argparse
import json
from pathlib import Path

from certify_timelike_integer_left_annihilator import verify_integer_annihilator
from run_g27_cartan_stonkbot import publish
from seal_frozen_timelike_gaussian_Cartan import exact_real_phase
from verify_descendant_prolongation_certificate import sha


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('gaussian','annihilator','device','output'):a.add_argument(k,type=Path)
    z=a.parse_args()
    G,A,D=(json.loads(f.read_bytes()) for f in (z.gaussian,z.annihilator,z.device))
    assert G['scale_bank_uses_typed_metric_normalization'] and D['scale_bank_uses_typed_metric_normalization']
    assert G['input_plan_sha256']==D['literal_plan_inputs']['plan']
    assert A['matrix_sha256']==sha(z.gaussian)
    exact={tuple(q['doubled_weight']):q for q in G['blocks']}
    device={tuple(q['doubled_weight']):q for q in D['blocks']}
    found=[]
    for b in A['blocks']:
        w=tuple(b['weight'])
        q=exact[w]; d=device[w]
        X=exact_real_phase(q['D_times_joint_Gaussian_matrix'])
        assert X is not None
        R,rr,cc=X
        assert (rr,cc)==(b['real_row_phases'],b['real_column_phases'])
        assert (rr,cc)==(q['row_realifying_i_exponents'],q['column_realifying_i_exponents'])
        assert R.shape==tuple(b['matrix_shape'])==(d['rows'],d['columns'])
        rows=b['integer_left_annihilator_rows']
        verify_integer_annihilator(R,rows,b['annotated_free_row_positions'])
        hi=R.shape[0]-len(rows)
        lo=max(d['joint_rank_by_prime'])
        assert lo==hi==q['exact_joint_rank']==b['certified_rank']
        found.append({'doubled_weight':w,'exact_joint_rank':hi,'explicit_integer_left_nullity':len(rows)})
    assert len(found)==len(exact)==2
    o={'schema':'11d-frozen-timelike-independent-dominant-upper-verification-v1',
       'inputs':{f.name:sha(f) for f in (z.gaussian,z.annihilator,z.device)},
       'blocks':found,'method':'Gaussian unit rephasing, independent free-row pivots, and literal exact integer product zero; device prime-field rank supplies the lower side.'}
    publish(z.output,o)
    print(found,flush=True)


if __name__=='__main__':
    main()
