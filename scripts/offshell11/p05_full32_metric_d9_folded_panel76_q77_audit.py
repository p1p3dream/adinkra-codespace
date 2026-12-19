#!/usr/bin/env python3
"""Replay q77 affine recovery, target residual and final Schur functional."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_folded_panel76_q77 import A,N,P,Q,R79,AUD,FIRST,read_triple,fixed


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('ledger','dots','out'):p.add_argument(k,type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    x,d=map(A.load,(a.ledger,a.dots))
    assert x['parent']==AUD and x['fixed_left']==1 and x['retained79']==R79
    assert x['dot_digest']==N.W.digest(a.dots)
    z,_=read_triple()
    b,*_=fixed()
    H=np.asarray(z['natural_rows'],dtype=np.int64)
    assert H.tolist()==x['known_natural_triple']
    W=np.column_stack((-np.asarray(b['old_row_elimination'],dtype=np.int64),np.eye(4,dtype=np.int64)))%P
    y=x['new_axis'];a0=np.asarray(y['offsets_on_natural_triple'],dtype=np.int64)
    assert y['q77_coefficient']==1 and y['literal_functional']==((W[1]+a0@W[[0,2,3]])%P).tolist()
    r0=next(v for k,v in b['raw_cache'] if tuple(k)==FIRST)
    assert np.asarray(y['literal_functional'],dtype=np.int64)@r0%P==0
    assert x['affine_q77_raw_values'][0]==x['right0_control']==0
    h=(np.asarray(x['affine_q77_raw_values'][1:])-a0@H)%P
    assert h.tolist()==x['q77_raw_triple']==[11684,23287,4042]
    c=(63246-h@np.asarray(z['modular_solution'],dtype=np.int64))%P
    assert c==x['remaining_modular_residue']==58748 and x['q77_old_witness']==4498
    assert x['chosen79_augmented_unit']==R79*c%P==10444
    l=-h@Q.T.inverse(H)%P
    assert np.array_equal((h+l@H)%P,np.zeros(3,dtype=np.int64))
    w=(W[1]+l@W[[0,2,3]])%P
    assert w.tolist()==x['residual_functional'] and l.tolist()==x['residual_offsets_on_triple']
    assert x['natural_append_sign']==1
    assert x['charged']==sum(x['meter'].values())<=Q.CAP
    ck=x['literal_branch']
    dd={(i,j):v for i,j,v in d['pre_normalization']}
    assert ck['root_path'] and all(dd.get((ck['node'],i),0)==v for i,v in ck['literal_packet_dots'])
    a.out.write_text(json.dumps(dict(schema='p05-d9-folded-panel76-q77-audit-v1',ledger=N.W.digest(a.ledger),
        retained_unit79=R79,prime=P,normalized_q77=h.tolist(),right0_control=0,
        residual_mod_prime=int(c),natural_sign=1,fixed_span_augmented_unit=10444,
        final_schur_vector=w.tolist(),charged=x['charged'],exact_80_not_inferred=True),
        indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
