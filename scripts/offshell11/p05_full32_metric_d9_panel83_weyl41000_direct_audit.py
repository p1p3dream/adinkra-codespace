#!/usr/bin/env python3
"""Replay the weighted top subtraction and scope of the direct Weyl read."""
from pathlib import Path
import json
import sys
import numpy as np

from p05_full32_metric_d9_panel83_weyl41000_direct import (
    DOC,A,J,P,Q,IDS,PARENT,d9,sha)


def main(f):
    r=A.load(f)
    p=d9('panel83_grouped_cache_audit')
    assert sha(p)==PARENT==r['parent']
    a=A.load(p)['direct_weyl_next']
    assert r['top_weights']==a['weighted_upper_rows'] and r['ids']==json.loads(json.dumps(IDS))
    q=DOC/'p05_full32_metric_b8_curvature_pilot-20261203.json'
    U=A.load(q)
    assert sha(q)==a['top_chart_ref']
    U0=np.array(U['genuine_chart_square_in_natural_row_order'],dtype=np.int64)
    i=U['selected_genuine_id_certificate']['selected_genuine_ids'].index(r['missing_old_pivot'])
    assert J.determinant(U0,P)==8949
    assert (np.array(r['top_weights'])@U0%P).tolist()==[
        np.eye(42,dtype=np.int64)[i].tolist(),a['known_top_lower_functionals']]
    assert [b['id'] for b in r['upper']]==r['ids']
    top=np.array([[b['value'] for b in c['reads']] for c in r['upper']])
    assert top.tolist()==[[0,0],[28085,7797]]
    aa,bb=(top[:,i] for i in range(2))
    assert aa.tolist()==r['alpha'] and bb.tolist()==r['beta']
    assert r['upper_literal_control']['value']==28085 and r['upper_charged']<=Q.CAP
    a0,=r['lower']
    c=a0['original_column_coefficients']
    assert c==[1,0] and [z*pow(n,-1,P)%P for z,n in zip(c,r['native_right_norms'])]==[46028,0]
    assert aa@c%P==a0['missing_top_coefficient']==0 and bb@c%P==a0['cached_top_subtraction']==0
    assert a0['direct_raw']==a0['values'][0]==a0['z']==0
    assert a0['charged']<=Q.CAP and a0['literal_branch']['compared_nonzero']
    d=f.with_name(f.stem+'-lower0-dots.json')
    assert sha(d)==a0['literal_dot_table']
    assert 'unit84' not in r
    print(json.dumps(dict(schema='p05-d9-row83-weyl41000-direct-audit-v1',prime=P,source_receipt=sha(f),
        top_parent=PARENT,natural_unit83=62750,target_residue83=34630,normalized_ids=r['ids'],
        top_by_copy=top.tolist(),top_unit=8949,norm_units=r['native_right_norms'],
        tested_coefficient=c,tested_z=0,scope='kernel of the missing top coefficient on these two direct copies at this prime',
        unresolved_copy=r['ids'][1],upper_moves=r['upper_charged'],lower_moves=a0['charged'],
        lower_dots_sha256=sha(d),total_charged=r['upper_charged']+a0['charged'],
        no_natural_unit84_or_84_to_87_launch=True),indent=2,sort_keys=True))


if __name__=='__main__':
    main(Path(sys.argv[1]))
