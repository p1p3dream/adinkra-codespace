#!/usr/bin/env python3
"""Verify the affine q79 read, raw-row reconstruction and natural 79-minor."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_folded_panel76_q79 import A,B,N,P,Q,J,M,FIRST,C3,INV,PRE,AUD,fixed
from p05_full32_metric_d9_quotient_56 import Reader
from p05_full32_metric_b8_traceless_shapovalov import projection_form


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('ledger','dots','q77','out'):p.add_argument(k,type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    s,tab,x=map(A.load,(a.ledger,a.dots,a.q77))
    assert s['parent']==PRE and s['retained76']==57032
    assert s['dot_digest']==N.W.digest(a.dots)
    assert x['q79']==N.W.digest(a.ledger) and x['remaining']==Q.CAP-s['charged']
    d=Q.DOC/'p05_full32_metric_d9_genuine_folded_panel76_left1-20261203.json'
    assert N.W.digest(d)==AUD
    old=A.load(d)
    A0,B0=np.asarray(old['projected_residues'],dtype=np.int64)
    assert s['old_projection']==[A0.tolist(),B0.tolist()]
    b,_a,_m,prior=fixed()
    W=np.column_stack((-np.asarray(b['old_row_elimination'],dtype=np.int64),np.eye(4,dtype=np.int64)))%P
    Z=M@W%P
    f=s['costed_affine_axis'];u=f['A_coeff'];v=f['B_coeff']
    assert f['q79_coeff']==1 and f['literal_functional']==((Z[2]+u*Z[0]+v*Z[1])%P).tolist()
    R0=next(w for k,w in b['raw_cache'] if tuple(k)==FIRST)
    assert np.asarray(f['literal_functional'],dtype=np.int64)@R0%P==0
    raw=s['affine_axis_raw_values']
    assert raw[0]==s['right0_control']==0
    q79=(np.asarray(raw[1:],dtype=np.int64)-u*A0-v*B0)%P
    q78=(B0-A0-52752*q79)*INV%P
    q76=(A0-8597*q78)%P
    G=np.vstack((q76,q78,q79))%P
    assert s['natural_rows']==[76,78,79]
    assert G.tolist()==s['natural_values']==s['natural_triple_screen']['minor']
    assert int(A0@C3%P)==int(B0@C3%P)==0
    c=int(q79@C3%P)
    d0=J.determinant(G,P)
    assert c==s['third_column_q79']==33707 and 50670*INV*c%P==d0==62053
    z=s['natural_triple_screen']
    assert z['natural_row_sort_sign']==1 and z['unit_natural']==57032*d0%P==20923
    assert z['exact_rows']==[*range(77),78,79]
    sol=np.asarray(z['coefficients'],dtype=np.int64)
    assert (G@sol%P).tolist()==[42020,37910,45161]
    r=Reader([])
    fr,lo,hi,n=r.high(*FIRST[:2])
    n0=[projection_form(fr,h,B.S.weyl(fr,h)) for h in hi]
    assert n0==n['copy_normalization']['unit_norms']==[13051,37000,47986,50510]
    row={(i,j):v for i,j,v in tab['q79_affine_pre_normalization']}
    p0=s['literal_check']
    assert p0['root_path'] and p0['compared_nonzero']
    assert all(row.get((p0['node'],j),0)==v for j,v in p0['literal_packet_dots'])
    assert s['charged']==sum(s['meter'].values())<=Q.CAP
    assert x['no_new_descendant_or_amplitude_run']
    out=dict(schema='p05-d9-folded-panel76-q79-audit-v1',ledger=N.W.digest(a.ledger),
             q77_preflight=N.W.digest(a.q77),prime=P,affine_offsets=[u,v],right0_control=0,
             natural_rows=G.tolist(),conditioned_q79=c,old_transformed_unit=7735,
             natural_triple_det=d0,natural_unit=20923,certified_rows=z['exact_rows'],
             natural_row_sign=1,modular_solution=z['coefficients'],q79_moves=s['charged'],
             q77_remaining=x['remaining'],q77_blocker=x.get('q77_prep_blocker',x.get('q77_mask_blocker')),
             q77_unmeasured=True,full_80_not_claimed=True)
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
