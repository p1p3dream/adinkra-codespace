#!/usr/bin/env python3
"""Check the cached orientation, literal carry, and row-70 determinant without contractions."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np
from p05_full32_metric_d9_fold_70 import A,J,N,P,Q,archived,TARGET,inputs


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('carry',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    s=A.load(a.carry)
    old,l=archived()
    assert s['panel_passed_by_unit'] and s['row']==70 and s['target_sha256']==TARGET
    assert s['retained_rows']==old['subset_row_ids']==[*range(70),71]
    W=np.zeros(30,dtype=np.int64)
    W[np.asarray(s['fold_rows'],dtype=np.int64)-42]=s['fold_weights']
    K=np.asarray(l['corrected_old_kernel_offblock'],dtype=np.int64)
    G72=np.asarray(s['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    assert np.array_equal(W[:26],(-K[2]@Q.T.inverse(G72[:26,:26]))%P)
    assert W[26:].tolist()==[0,0,1,0]
    assert (W@G72%P).tolist()==[0]*29+[57018]
    k=s['selected']
    nr=s['carried_basis']
    raw={tuple(j):v for j,v in nr['raw_cache']}
    test=s['cached_dual_sign_check']
    z=lambda job:int(sum(int(W[j])*raw[tuple(job)][j] for j in np.flatnonzero(W)))%P
    assert z(test['id'])==test['value']==65129 and test['projected']==0
    assert z(k['id'])==k['raw_folded']
    assert (z(k['id'])-sum(t['coefficient']*z(t['id']) for t in k['top_correction']))%P==57018
    root_raw={tuple(j):v for j,v in l['raw_cache']}
    cells=set()
    for rec in s['literal_reads']:
        r=tuple(rec['id'])
        assert rec['proof']['total_block_moves']<=Q.CAP
        for j,v in zip(rec['rows'],rec['values'],strict=True):
            assert (r,j) not in cells and raw[r][j-42]==v
            assert r not in root_raw or root_raw[r][j-42] is None
            cells.add((r,j))
    rows=[*range(28),29]
    assert J.determinant(G72[rows,:29],P)*8949%P==old['subset_unit']==25482
    assert J.determinant(G72[[*rows,28]],P)*8949%P==s['append_unit']==25482*57018%P
    assert J.determinant(G72,P)*8949%P==s['natural_unit']==61020
    assert 57018*nr['kernel_coefficients'][-1]%P==6380
    # The new raw coefficient difference is zero on old rows and exactly
    # the known residual on row 70, with both direct top subtractions.
    ground,top,T,_=N.top_system()
    offset={k:i for i,k in enumerate(ground)}
    tops=[ground[i] for i in top]
    oldids=list(map(tuple,old['subset_kernel_pivots']))
    newids=list(map(tuple,nr['kernel_pivots']))
    assert newids[:-1]==oldids and newids[-1]==tuple(k['id'])
    dc=np.asarray(nr['kernel_coefficients'])-np.r_[old['subset_kernel_coefficients_mod_prime'],0]
    dt=np.asarray(nr['btop'])-np.asarray(old['subset_raw_top_coefficients_mod_prime'])
    def rho(x):
        return T[:,offset[x]] if len(x)<5 else np.zeros(42,dtype=np.int64)
    def corrected(j):
        v=np.asarray(raw[j],dtype=np.int64)
        t=rho(j)
        for a in np.flatnonzero(t):
            v=(v-int(t[a])*np.asarray(raw[tops[a]],dtype=np.int64))%P
        return v
    assert np.array_equal(G72,np.asarray(list(map(corrected,newids)),dtype=np.int64).T)
    assert not ((dt+sum((int(c)*rho(j) for c,j in zip(dc,newids,strict=True)),
                        start=np.zeros(42,dtype=np.int64)))%P).any()
    dq=np.zeros(30,dtype=np.int64)
    for cs,js in ((dt,tops),(dc,newids)):
        for c,j in zip(cs,js,strict=True):
            if c%P:
                dq=(dq+int(c)*np.asarray(raw[j],dtype=np.int64))%P
    assert dq.tolist()==[0]*28+[6380,0]
    val=dict(schema='p05-d9-natural-72-audit-v1',materialized=N.W.digest(a.carry),
             parent=s['parent'],target_sha256=TARGET,natural_72=True,unit=61020,
             appended_unit=s['append_unit'],new_column=k['id'],folded_raw=k['raw_folded'],
             folded_corrected=57018,folded_target=6380,new_coefficient=nr['kernel_coefficients'][-1],
             literal_cells=len(cells),cached_control=65129,all_old_rows_preserved=True,
             top_delta_zero=True,new_quotient_delta=dq.tolist(),no_source_or_top_replay=True)
    a.out.write_text(json.dumps(val,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
