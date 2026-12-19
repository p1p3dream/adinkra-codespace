#!/usr/bin/env python3
"""Build the 124-column exact pivot subsystem selected by the quartic GPU replay."""
import argparse
from collections import defaultdict
from itertools import combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from frozen_Maxwell_signed_limbs import write_signed_block
from run_frozen_Maxwell_D23_quartic import J,sha,dump


def values(npz,ix=None):
    k='signed_limbs' if 'signed_limbs' in npz else 'values'
    a=npz[k]
    return {k:a if ix is None else a[:,ix]}


def cbound(D):
    if 'values' in D:
        a=D['values']
        return max(abs(int(a.min(initial=0))),int(a.max(initial=0)))
    a=D['signed_limbs']
    t=a[:,:,-1].view(np.int32)
    return (max(abs(int(t.min(initial=0))),int(t.max(initial=0)))+1)<<(32*(a.shape[-1]-1))


def run(results,fixture,cubic,two,quartic,weights,old_stage,old_kernel,out):
    from stage_frozen_Maxwell_weighted_packet import metric_bank
    from stage_frozen_Maxwell_weighted_rows import halves,stage_coords,sumw
    from stage_frozen_Maxwell_top_intertwiners import action_basis
    O=J(quartic/'quartic-normalized-mod257.json')
    v=O['selected_columns']
    assert O['normalized_solvable'] and len(v)==124 and max(v)<350 and sorted(set(v))==v
    q=J(quartic/'quartic-exact-anchors.json')
    f=quartic/'quartic-exact-anchors.npz'
    assert sha(f)==q['output_sha256'] and sha(quartic/'quartic-normalized-mod257.json')==q['modular_witness_sha256']
    Q=[j for j in v if j>=178]
    assert Q==[r['column'] for r in q['columns']]
    root=cubic/'weighted-packet.npz'
    E=J(cubic/'packet.json')
    assert sha(root)==E['hashes'][root.name]
    S=np.load(root)
    V=np.load(two/'extension-packet.npz')
    assert sha(two/'extension-packet.npz')==J(two/'extension-stage.json')['packet_sha256']
    a=values(S,[j for j in v if j<176])
    b=values(V,[j-176 for j in v if 176<=j<178])
    c=values(np.load(f))
    width=max(2,*(u['signed_limbs'].shape[-1] for u in (a,b,c) if 'signed_limbs' in u))
    cap=max(map(cbound,(a,b,c)))
    xyz=[np.fromfile(p/'source-keys.u32',dtype='<u4').reshape(-1,3) for p in (cubic,two,quartic)]
    cols=sum(len(o) for o in xyz)
    assert cols==sum(len(next(iter(u.values()))) for u in (a,b,c))
    target=np.zeros((cols,len(v),width),dtype=np.uint32)
    r=s=0
    for X in (a,b,c):
        rows,c0=next(iter(X.values())).shape[:2]
        write_signed_block(target[r:r+rows,s:s+c0],X)
        r+=rows; s+=c0
    assert (r,s)==target.shape[:2]
    coords=np.concatenate(xyz)
    out.mkdir(parents=True,exist_ok=True)
    coords.tofile(out/'source-keys.u32')
    for k in ('A3-words.u32','B-imag.i32'):
        (out/k).write_bytes((cubic/k).read_bytes())
    T={k:S[k] for k in S.files if k not in ('values','signed_limbs','input_count')}
    T.update(input_count=len(v),metric_labels=np.array(['Metric26','Metric24','Metric22']))
    p=out/'weighted-packet.npz'
    np.savez_compressed(p,signed_limbs=target,**T)
    del target,a,b,c
    W=np.load(weights)
    sw,vw,*_=action_basis(J(fixture))
    chart=[u for u in combinations_with_replacement(range(11),2) if 8 not in u]
    assert np.array_equal(np.array(chart),W['metric_chart_fields'])
    w={k:W[k] for k in ('VI','VI_div','metric_chart_fields','Metric26','Metric24')}
    w['Metric22']=stage_coords(halves(sw,10),[sumw(vw,u) for u in chart],22,5)
    Mt=metric_bank(results,old_stage,old_kernel,coords,w,out,labels=('Metric26','Metric24','Metric22'))
    scales={r['column']:r['denominator'] for r in q['columns']}
    Y=defaultdict(set)
    for k,i in O['independent_rows']:
        if k=='upper':continue
        Y['A3' if k=='top' else k].add(i)
    dump(out/'pivot-export.json',{k:sorted(v) for k,v in Y.items()})
    dump(out/'packet.json',dict(schema='11d-frozen-Maxwell-D23-exact-selected-source-v1',
         source_table_shape=[cols,len(v)],input_count=len(v),source_global_numerator_bound=str(cap),
         source_global_numerator_bound_bits=cap.bit_length(),joint_columns=v,
         modular_column_rescalings=[scales.get(j,'1') for j in v],
         verified_exact_anchor_columns=len(Q),metric=Mt,
         hashes={x:sha(out/x) for x in ('source-keys.u32','A3-words.u32','B-imag.i32',
                 'weighted-packet.npz','metric-gauge.npz','pivot-export.json')},
         inputs={k:sha(p) for k,p in [('cubic',root),('two',two/'extension-packet.npz'),
                 ('quartic_anchors',f),('modular_witness',quartic/'quartic-normalized-mod257.json'),
                 ('weights',weights)]}))
    print('full exact pivot source',cols,'coordinates and',len(v),'columns, input bound',cap.bit_length(),'bits',flush=True)


def run_solve(packet,root,capacity,upper,modular,out):
    from reconstruct_frozen_Maxwell_176_pivots import residues
    from reconstruct_frozen_Maxwell_degree31 import gaussian_solve,evaluate,numbers
    P=J(packet/'packet.json')
    W=J(modular/'quartic-normalized-mod257.json')
    assert P['inputs']['modular_witness']==sha(modular/'quartic-normalized-mod257.json')
    col=P['joint_columns']
    n=len(col); assert n==len(W['selected_columns'])==124
    exp=J(packet/'pivot-export.json')
    B=J(capacity)
    M,files=residues(root,B,exp,n)
    piv={}
    for k,rows in exp.items():
        for j,r in enumerate(rows):
            piv[k,r]=list(zip(M[k][0][j],M[k][1][j],strict=True))
    zero=(0,0)
    U=J(upper)['rows']
    for j,x in enumerate(U):
        z=[tuple(map(int,a)) for a in x]
        assert len(z)==71
        piv['upper',j]=[z[c] if c<len(z) else zero for c in col]
    keys=[('A3' if k=='top' else k,i) for k,i in W['independent_rows']]
    assert len(keys)==n and set(keys)==piv.keys() and keys[0]==('A3',0)
    rhs=[(-2*B['denominator']['A3'],0)]+[zero]*(n-1)
    mat=[piv[k] for k in keys]
    x=gaussian_solve(mat,rhs)
    y=dict(enumerate(x))
    assert [evaluate(r,y) for r in mat]==rhs
    dump(out,dict(schema='11d-frozen-Maxwell-quartic-rational-D23-pivot-candidate-v1',
         exact_verified_pivot_rows=n,source_columns=col,candidate=numbers(y),
         normalization=-2,hashes=dict(packet=sha(packet/'packet.json'),upper=sha(upper),
              modular=sha(modular/'quartic-normalized-mod257.json'),capacity=sha(capacity),fields=files),
         scope='Exact on the 124-row pivot subsystem only; require full literal row replay for a characteristic-zero D23 witness.'))
    print('exact characteristic-zero pivot solve',sum(bool(a or b) for a,b in x),'nonzero terms',flush=True)


def canary(packet,modular,check):
    P=J(packet/'packet.json')
    e=J(packet/'pivot-export.json')
    Q=J(modular/'rank353-plan.json')
    meta=J(check/'device.json')
    assert meta['packet_sha256']==sha(packet/'packet.json') and meta['columns']==124
    assert (meta['prime'],meta['i_residue'])==(257,16)
    p=modular/'with-top353.u16c'
    assert sha(p)==Q['rows_hashes'][p.name]
    F=np.memmap(p,dtype='<u2',mode='r',shape=(len(Q['labels'])+1,353))
    rows={tuple(r):j for j,r in enumerate(Q['labels'],1)}
    wanted=P['joint_columns']
    Den=np.asarray([int(x)%257 for x in P['modular_column_rescalings']],dtype=np.int64)
    with np.load(check/'rows.npz') as T:
        assert meta['residue_sha256']==sha(check/'rows.npz') and set(T.files)==set(e)
        for k,block in e.items():
            j=[0 if k=='A3' and i==0 else rows[k,i] for i in block]
            a=F[j][:,wanted].astype(np.int64)*Den%257
            assert np.array_equal(a,T[k].astype(np.int64)%257), k
    dump(check/'exact-input-parity.json',dict(schema='11d-frozen-Maxwell-D23-pivot-exact-input-parity-v1',
         columns=124,literal_rows=sum(map(len,e.values())),prime=257,
         modular_input_sha256=sha(p),exact_input_sha256=sha(packet/'packet.json'),
         selected_residue_sha256=meta['residue_sha256']))
    print('every selected literal pivot entry matches after exact anchor scaling',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    q=p.add_subparsers(dest='act',required=True)
    for n,args in (('stage',('results','fixture','cubic','two','quartic','weights','old_stage','old_kernel','out')),
                   ('solve',('packet','root','capacity','upper','modular','out')),
                   ('canary',('packet','modular','check'))):
        a=q.add_parser(n)
        for k in args:a.add_argument(k,type=Path)
    a=vars(p.parse_args())
    {'stage':run,'solve':run_solve,'canary':canary}[a.pop('act')](**a)
