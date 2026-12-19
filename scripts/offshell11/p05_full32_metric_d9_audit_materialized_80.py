#!/usr/bin/env python3
"""Audit the final scalar minor and the literal prefix carry without any reads."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_materialize_80 import A,J,N,P,Q,NEW,fixed,fixed_q77


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('direct',type=Path)
    ap.add_argument('--carry',type=Path)
    ap.add_argument('--panel',type=Path)
    args=ap.parse_args()
    d=A.load(args.direct)
    assert d['control_passed'] and not d.get('blocker')
    q,x=fixed_q77()
    w=np.asarray(q['final_schur_vector'],dtype=np.int64)
    assert w.tolist()==d['functional'] and q['retained_unit79']==d['unit79']==20923
    assert q['residual_mod_prime']==d['target_residue']==58748
    assert [j['id'] for j in d['reads']]==[['scalar','22000',0],list(NEW[-1])]
    for j,c in zip(d['reads'],[0,24255],strict=True):
        assert (j['raw']-sum(k*l for _,k,l in j['top_terms']))%P==j['corrected']==c
        assert sum(k*l for _,k,l in j['top_terms'])%P==j['top_subtraction']
    assert d['reads'][0]['raw']==16170 and d['pivot']['raw']==43077
    assert d['pivot']['top_subtraction']==18822 and d['pivot']['corrected']==24255
    assert d['pivot']['proof']['native_norm_check']==3042
    assert 3042*d['pivot']['proof']['right']['norm_inverse']%P==1
    assert d['coefficient']==60842 and 60842*24255%P==58748
    assert d['unit80']==20923*24255%P==27220
    out=dict(schema='p05-d9-final80-natural-unit-audit-v1',prime=P,direct=N.W.digest(args.direct),
             old_unit79=20923,final_axis_pivot=list(NEW[-1]),raw=43077,top_subtraction=18822,z=24255,
             modular_coefficient=60842,unit80=27220,certified_rows=list(range(80)),
             natural_append_sign=1,direct_moves=d['moves'],second_scalar_unread=True,
             direct_traceless_not_launched=True)
    if args.carry:
        a=A.load(args.carry)
        assert a['panel_passed_by_unit'] and a['modular_substitution_verified']
        assert a['parent_proof']==N.W.digest(args.direct)
        b,_,o,_=fixed()
        a0=a['carried_basis']
        g=o['carried_basis']
        keys=list(map(tuple,a0['kernel_pivots']))
        assert keys==list(map(tuple,g['kernel_pivots']))+NEW
        cache={tuple(k):v for k,v in a0['raw_cache']}
        old={tuple(k):v for k,v in b['raw_cache']}
        assert all(all(y is None or y==z for y,z in zip(v,cache[k],strict=True))
                   for k,v in old.items())
        assert {(tuple(t['id']),t['row']) for t in a['literal_reads']}=={
            (k,j) for k in NEW for j in range(42,80) if j-42>=len(old.get(k,[])) or old[k][j-42] is None}
        assert all(t['value']==cache[tuple(t['id'])][t['row']-42] and t['total_transaction']<=Q.CAP
                   for t in a['literal_reads'])
        ids,piv,Tc,_=N.top_system()
        ix={k:i for i,k in enumerate(ids)}
        tcol={k:Tc[:,ix[k]] if len(k)<5 else np.zeros(42,dtype=np.int64) for k in keys}
        def corrected(k):
            raw=np.asarray(cache[k],dtype=np.int64)
            c=tcol[k]
            for j in np.flatnonzero(c):
                raw=(raw-int(c[j])*np.asarray(cache[ids[piv[j]]],dtype=np.int64))%P
            return raw
        M=np.array([corrected(k) for k in keys],dtype=np.int64).T
        assert M.tolist()==a0['corrected_kernel_square']
        assert J.determinant(M,P)*8949%P==a0['unit']==27220
        assert (w@M%P).tolist()==[0]*37+[24255]
        R=np.array(a['projected_4by4'],dtype=np.int64)
        assert R[[0,2,3],:3].tolist()==x['known_natural_triple']
        assert R[1,:3].tolist()==x['q77_raw_triple']
        assert J.determinant(R,P)*57032%P==27220
        dc=np.array(a['correction_delta'],dtype=np.int64)
        assert (M@dc%P).tolist()==a['actual_bottom_delta'] and dc[-1]==60842
        assert (M@dc%P).tolist()==[0]*34+b['residual_after_old_witness']
        assert ((np.r_[g['kernel_coefficients'],[0]*4]+dc)%P).tolist()==a0['kernel_coefficients']
        tc=np.array([tcol[k] for k in keys],dtype=np.int64).T
        assert ((np.array(g['btop'])-tc@dc)%P).tolist()==a0['btop']
        out.update(carry=N.W.digest(args.carry),literal_cells=len(a['literal_reads']),
                   max_transaction=max(t['total_transaction'] for t in a['literal_reads']),
                   four_by_four=R.tolist(),actual_four_by_four_det=J.determinant(R,P),
                   carried_unit_verified=True)
    if args.panel:
        assert args.carry
        z=A.load(args.panel)
        assert z['parent']==N.W.digest(args.carry)
        assert (z['start'],z['stop'],z['old_unit'])==(80,84,27220)
        if z['panel_passed_by_unit']:
            H=np.array(z['projected_pivot_square'],dtype=np.int64)
            assert J.determinant(H,P)==z['panel_unit']
            assert z['panel_unit']*27220%P==z['combined_unit']
            assert (H@np.array(z['panel_coefficients_mod_prime'])%P).tolist()==z['residual_after_old_witness']
        out.update(panel=N.W.digest(args.panel),panel_passed=z['panel_passed_by_unit'],
                   panel_joint_unit=z.get('combined_unit'),panel_blocker=z.get('blocker'),
                   panel_reads=len(z['literal_reads']),panel_candidates=len(z['attempts']))
    print(json.dumps(out,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
