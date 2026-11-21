#!/usr/bin/env python3
"""Join complete D23 and metric22 rows for the 178-column trial."""
import argparse
import json
from pathlib import Path

import numpy as np

from probe_frozen_Maxwell_D23_bridge import J,sha


def stage(d25,old,new,bridge,out):
    d=J(d25/'rank-plan.json')
    ref=J(old/'device.json')
    G=J(new/'new-columns-device.json')
    assert G['stage_sha256']==sha(new/'extension-stage.json')
    z=old/'rows.npz'; q=new/'new-columns257.npz'
    assert ref['residue_sha256']==sha(z) and G['residue_sha256']==sha(q)
    assert (ref['prime'],ref['i_residue'])==(G['prime'],G['imag'])==(257,16)
    p=257
    src=np.load(z); extra=np.load(q)
    assert np.array_equal(src['A3'][0].astype(np.int64)%p,d['top_normalization_row'])
    # Confirm the known individual literal D25 entry is preserved.
    from fractions import Fraction as F
    def mod(x):
        a=F(x)
        return a.numerator*pow(a.denominator,-1,p)%p
    assert np.array_equal(extra['D25'][0].astype(np.int64)%p,[0,mod('-705290102230471875/64')])
    k=J(bridge/'bridge-stage.json')
    b=J(bridge/'bridge-receipt.json')
    v=np.zeros(2,dtype=np.int64)
    for name,j,a,b0 in k['selected_coefficients']:
        v+=(mod(a)+16*mod(b0))*extra[name][j].astype(np.int64)
    assert (v%p).tolist()==b['fields'][0]['old_dual_on_new_H19_H21']
    u=np.memmap(d25/'constraint.u16c',dtype='<u2',mode='r',shape=(len(d['labels']),176))
    assert all(k[0]=='upper' for k in d['labels'][:13])
    X=[np.pad(u[:13],((0,0),(0,2)))]
    tags=('D29','E29','Metric26','Metric24','D27','E27','D25','E25','D23','E23','Metric22')
    labels=[['upper',j] for j in range(13)]
    for k in tags:
        r=src[k] if k in src else np.zeros((len(extra[k]),176),dtype=np.int16)
        s=extra[k] if k in extra else np.zeros((len(r),2),dtype=np.int16)
        M=np.concatenate((r,s),axis=1).astype(np.int64)%p
        ix=np.flatnonzero(np.any(M,axis=1))
        labels.extend([k,int(j)] for j in ix)
        X.append(M[ix].astype(np.uint16))
    X=np.concatenate(X)
    norm=np.r_[np.asarray(d['top_normalization_row'],dtype=np.uint16),[0,0]]
    out.mkdir(parents=True,exist_ok=True)
    a,b=out/'constraint178.u16c',out/'with-top178.u16c'
    X.astype('<u2').tofile(a)
    np.vstack((norm,X)).astype('<u2').tofile(b)
    R=dict(schema='11d-frozen-Maxwell-178-through-D23-and-M22-rank-plan-v1',
           old_full_rows_sha256=sha(z),new_full_rows_sha256=sha(q),
           labels=labels,operand_hashes={f.name:sha(f) for f in (a,b)})
    (out/'rank-plan178.json').write_text(json.dumps(R,separators=(',',':'))+'\n')
    print(len(labels),'actual rows with 178 columns',flush=True)


def seal(out):
    v=J(out/'rank-plan178.json')
    p=[]
    for n in ('constraint178','with-top178'):
        z,ix=map(json.loads,(out/(n+'.log')).read_text().splitlines())
        assert z['rows']==178 and z['columns']==len(v['labels'])+int(n=='with-top178') and z['prime']==257
        assert z['rank']==len(ix) and sorted(set(ix))==ix
        p.append((z,ix))
    a,b=p[0][0]['rank'],p[1][0]['rank']
    assert a>=102 and b in (a,a+1)
    r=dict(schema='11d-frozen-Maxwell-178-through-D23-and-M22-modular-v1',
           prime=257,constraint_rank=a,augmented_rank=b,normalized_solvable_mod257=b>a,
           rank_plan_sha256=sha(out/'rank-plan178.json'),
           actual_constraint_pivot_rows=[v['labels'][j] for j in p[0][1]],
           actual_augmented_pivot_rows=[v['labels'][j-1] if j else ['top',0] for j in p[1][1]],
           scope='Through full D23 and E23 and all available metric rows, with H19 and H21 added to the 176 cubic inputs. Finite field only.')
    (out/'joined-ranks178.json').write_text(json.dumps(r,indent=2,sort_keys=True)+'\n')
    print('178 full rank',a,b,flush=True)


if __name__=='__main__':
    P=argparse.ArgumentParser(description=__doc__)
    p=P.add_subparsers(dest='action',required=True)
    a=p.add_parser('stage')
    for k in ('d25','old','new','bridge','out'):a.add_argument(k,type=Path)
    a=p.add_parser('seal');a.add_argument('out',type=Path)
    a=P.parse_args()
    if a.action=='stage':stage(a.d25,a.old,a.new,a.bridge,a.out)
    else:seal(a.out)
