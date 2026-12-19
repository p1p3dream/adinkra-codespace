#!/usr/bin/env python3
"""Audit the two measured constraints without treating them as natural rows."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_folded_panel76_left1 import A,B,N,P,Q,F,J,M,FIRST,LEFT,CARRY,PANEL,fixed
from p05_full32_metric_d9_quotient_56 import Reader
from p05_full32_metric_b8_traceless_shapovalov import projection_form


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('ledger','dots','out'):p.add_argument(k,type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    s,d=map(A.load,(a.ledger,a.dots))
    b,old,m,left=fixed()
    assert s['parent']==PANEL and s['natural_carry']==CARRY and s['unit76']==old['common_unit']==57032
    W=np.column_stack((-np.asarray(b['old_row_elimination'],dtype=np.int64),np.eye(4,dtype=np.int64)))%P
    Z=M@W%P
    yy=M@np.asarray(b['residual_after_old_witness'],dtype=np.int64)%P
    assert s['transformation']==M.tolist() and J.determinant(M,P)
    assert s['reduced_basis_supports']==np.count_nonzero(Z,axis=1).tolist()==[21,22,32,35]
    assert s['transformed_target']==yy.tolist()==[52836,26114,45161,63246]
    k={tuple(l):v for l,v in b['raw_cache']}
    assert np.array_equal(Z@np.asarray(k[FIRST],dtype=np.int64)%P,np.zeros(4,dtype=np.int64))
    assert old['panels'][0]['quotient_rank']==0 and len(b['attempts'])==47
    assert s['selected_directions']==[0,1] and s['untested_directions']==[2,3] and s['natural_subminor_not_inferred']
    assert N.W.digest(a.dots)==s['folded_dot_digest']
    assert s['charged']==sum(s['polynomial_compression']['arithmetic_work'])+sum(s['operation_meter'].values())<=Q.CAP
    norm=[13051,37000,47986,50510]
    f,lo,rr,n=Reader([]).high(*FIRST[:2])
    assert norm==n['copy_normalization']['unit_norms']
    assert [projection_form(f,v,B.S.weyl(f,v)) for v in rr]==norm
    H=[]
    wanted=[(F,'31110',1,j,'full') for j in (1,2,3)]
    for i,x in enumerate(s['completed_axes']):
        assert x['direction']==i and x['right0_control']==0
        assert x['right_copy_ids']==list(map(list,wanted))
        assert x['inverse_norms']==[pow(v,-1,P) for v in norm]
        q={(j,k):v for j,k,v in d[f'axis{i}']}
        t=x['literal_dots']
        assert t['root_path'] and t['compared_nonzero']
        assert all(q.get((t['node'],k),0)==v for k,v in t['literal_packet_dots'])
        H.append(x['normalized_projection'])
    assert H==[[38988,3903,18343],[19516,56818,18455]]
    t=s['transformed_screen']
    H=np.asarray(H,dtype=np.int64)
    G=H[:,[0,1]]
    assert G.tolist()==t['transformed_minor']
    u=J.determinant(G,P)
    assert u*57032%P==t['unit_in_listed_row_order']==7735
    assert (G@np.asarray(t['modular_coefficients'],dtype=np.int64)%P).tolist()==yy[:2].tolist()
    assert t['rank']==2 and t['target_augmented_rank']==2
    a.out.write_text(json.dumps(dict(schema='p05-d9-folded-panel76-left1-audit-v1',ledger=N.W.digest(a.ledger),
        natural_rows_certified=76,unit76=57032,transformed_axes_tested=[0,1],right_ids=wanted,
        transformed_target=yy[:2].tolist(),projected_residues=H.tolist(),right0_actual_control=[0,0],
        transformed_unit=7735,unmeasured_transformed_axes=[2,3],no_natural_subminor_claim=True,
        charged=s['charged'],prime=P),indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
