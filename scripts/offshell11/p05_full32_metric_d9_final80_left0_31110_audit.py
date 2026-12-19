#!/usr/bin/env python3
"""Audit the new fourth column block on the actual final Schur axis."""
from argparse import ArgumentParser
from pathlib import Path
import json

from p05_full32_metric_d9_final80_left0_31110 import A,B,N,P,Q,NEW,R79,AUD,LEDGER,fixed_q77
from p05_full32_metric_d9_quotient_56 import Reader
from p05_full32_metric_b8_traceless_shapovalov import projection_form


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('ledger','dots','out'):p.add_argument(k,type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    s,d=map(A.load,(a.ledger,a.dots))
    z,q=fixed_q77()
    assert s['q77_audit']==AUD and s['q77_ledger']==LEDGER
    assert s['retained79']==R79==20923 and s['residual_final']==z['residual_mod_prime']==58748
    assert s['final_literal_functional']==z['final_schur_vector']
    assert s['left_dot_digest']==N.W.digest(a.dots)
    c={(i,j):v for i,j,v in d['pre_normalization']}
    check=s['literal_branch']
    assert check['root_path'] and check['compared_nonzero']
    assert all(c.get((check['node'],j),0)==q for j,q in check['literal_packet_dots'])
    f,lo,hi,n=Reader([]).high(*NEW[:2])
    ns=n['copy_normalization']['unit_norms']
    rr=[]
    for k,r in enumerate(s['normalized_final_S_values']):
        assert r['id']==[NEW[0],NEW[1],0,k,'full']
        assert projection_form(f,hi[k],B.S.weyl(f,hi[k]))==ns[k]
        assert r['norm_inverse']==pow(ns[k],-1,P)
        rr.append(r['S'])
    assert s['charged']==sum(s['meter'].values())<=Q.CAP
    g=next((x for x in s['normalized_final_S_values'] if x['S']),None)
    out=dict(schema='p05-d9-final80-left0-31110-audit-v1',ledger=N.W.digest(a.ledger),prime=P,
             normalized_S=rr,retained_unit79=R79,charged=s['charged'])
    if g:
        p0=s['unit80']
        assert p0==R79*g['S']%P and p0 and s['exact_natural_rows']==list(range(80))
        assert s['final_pivot']==g and s['natural_row_sort_sign']==1
        assert s['modular_new_coefficient']*g['S']%P==58748
        out.update(natural_unit80=p0,pivot=g['id'],pivot_S=g['S'],exact_natural_rows=list(range(80)),
                   natural_append_sign=1,modular_coefficient=s['modular_new_coefficient'])
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
