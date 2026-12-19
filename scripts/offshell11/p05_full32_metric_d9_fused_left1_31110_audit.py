#!/usr/bin/env python3
"""Independent audit of the distinct left-1 four-slot witness."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json

from p05_full32_metric_d9_fused_left1_31110 import (
    A,B,N,P,Q,F,ANCHOR,ID,CHARGE,REMAIN,alternative,projection_form)
from p05_full32_metric_d9_quotient_56 import Reader


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('ledger','dots','out'):p.add_argument(k,type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    x,v=map(A.load,(a.ledger,a.dots))
    assert x['parent']==ANCHOR and x['left0_not_replayed']
    assert x['fixed_left']==v['left']==1 and x['mask_and_preparation_charge']==CHARGE
    assert x['remaining_original_budget']==REMAIN and x['left_dots_sha256']==N.W.digest(a.dots)
    assert x['total_charged']==1022994+sum(x['counters'].values())<=Q.CAP
    f,e,r,n=Reader([]).high(F,ID[1])
    z=x['fixed_seed']
    assert z==v['seed'] and z['id']==[F,'31110',1]
    assert z['nnz']==len(e[1])==792 and z['highest_exterior_receipt']==n['E']
    assert z['literal_sparse_sha256']==sha256(json.dumps(sorted(e[1].items()),separators=(',',':')).encode()).hexdigest()
    dots={(j,p):w for j,p,w in v['packet_dots']}
    a0=x['literal_packet_check']
    assert a0['root_path'] and a0['compared_nonzero']
    assert len(dots)==x['fused_progress']['nonzero_dots']==3106
    assert all(dots.get((a0['node'],j),0)==w for j,w in a0['literal_packet_dots'])
    norms=x['native_norms']
    assert norms==[13051,37000,47986,50510]
    reads=[]
    for i,row in enumerate(x['four_normalized_S_values']):
        assert row['id']==[F,'31110',1,i,'full']
        assert projection_form(f,r[i],B.S.weyl(f,r[i]))==norms[i]
        assert row['norm_inverse']==pow(norms[i],-1,P)
        reads.append(row['S'])
    g=next((y for y in x['four_normalized_S_values'] if y['S']),None)
    assert g==x['gain'] and g['S']==reads[0]==4563
    _,s=alternative()
    unit=s['alternate_unit_75']*g['S']%P
    assert unit==x['natural_unit76']==57032 and x['exact_rows']==list(range(76))
    assert x['modular_coefficient']==s['target_residue']*pow(g['S'],-1,P)%P
    a.out.write_text(json.dumps(dict(schema='p05-d9-fused-two-form-31110-left1-audit-v1',
                       ledger=N.W.digest(a.ledger),left_dot_digest=N.W.digest(a.dots),left=1,
                       exterior_seed=z,prime=P,normalized_S=reads,known_left0_modular_zeros=[0]*4,
                       cap=Q.CAP,total_moves=x['total_charged'],
                       nonroot_literal_packet_dots=len(a0['literal_packet_dots']),
                       natural_unit76=unit,new_pivot=g['id'],exact_rows=list(range(76))),
                       indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
