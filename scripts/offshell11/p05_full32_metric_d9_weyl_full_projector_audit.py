#!/usr/bin/env python3
"""Audit the recorded guard and literal transpose, without projector replay."""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json

from p05_full32_metric_d9_weyl_full_projector import (
    SITE, P, Q, LIVE, BIVECTORS, BI_ID, SB, WeylFrame, normal_order,
    root_matrices, lists, transition, sha, push,
)


def dict_act(V,pairs,pair_id,curv):
    bmat=lists(V)
    pair0=pairs[curv]
    w={}
    for j,ij in enumerate(pair0):
        ff={}
        for i,o in enumerate(BIVECTORS[ij]):
            for v,c in bmat[o]:
                a=(*BIVECTORS[ij][:i],v,*BIVECTORS[ij][i+1:])
                if a[0]!=a[1]:
                    b=BI_ID[tuple(sorted(a))]
                    push(ff,b,c if a[0]<a[1] else -c)
        for k,c in ff.items():
            a=(*pair0[:j],k,*pair0[j+1:])
            push(w,pair_id[tuple(sorted(a))],c)
    return w


def audit(receipt):
    r=json.loads(receipt.read_bytes())
    assert r['site']==[SITE[0],list(SITE[1])] and r['budget']==Q.CAP and r['live_cap']==LIVE
    assert not r['contracted_seed'] and not r['used_signed_fold']
    factors=r['completed_factors']
    assert [a['output'] for a in factors]==[2,64,820,5086]
    assert [a['charged'] for a in factors]==[5,1127,11513,58489]
    fail=r['first_unaffordable_step']
    assert fail['root_index']==5 and fail['root']==[2,0,0,0] + [0]
    assert fail['k']==2 and fail['E_substep']==2 and fail['operator']=='accumulate'
    assert fail['estimated_live_after_batch']==r['peak_live_bound_during_actions']==2164747
    assert r['charged']==5061565 and LIVE<2164747 and r['charged']<Q.CAP
    assert fail['step_input_support']==1044646

    f=WeylFrame()
    s,roots,_=normal_order()
    data=root_matrices(f,s,roots)
    pairs,pair_id=f.geo['V2'],f.geo['w2n']
    terms=0
    base=SITE[1]
    # Compare all 1540 curvature columns for each signed generator against
    # the separately written forward replacement in both ordered slots.
    # Compare repeated spin monomials by forward replacement at each
    # predecessor and at 26 unaffected test monomials.
    spin_sites=[base[:4],(1,1,1,1),(0,0,31,31),(3,3,3,4),(7,8,9,10)]
    spin_sites+= [(*t,31) for t in combinations(range(7),3)]
    for d in data:
        for S,V in zip(d['spin'],d['vector']):
            core,ext,cp=transition(S,V,pairs,pair_id)
            lhs=[{} for _ in pairs]
            for j in range(len(pairs)):
                for k,c in dict_act(V,pairs,pair_id,j).items():
                    lhs[k][j]=c
            assert lhs==list(map(dict,cp))
            terms+=sum(map(len,lhs))
            forward=lists(S)
            for b in spin_sites:
                x,y=core(b)
                a={}
                for v,c in x:
                    push(a,(*v,b[3]),c)
                for v,c in y:
                    push(a,(*b[:3],v),c)
                candidates=set(a)|set(spin_sites)
                assert {v: c for v in candidates if (c:=SB.sym_act(v,forward).get(b,0))}==a
            # Covector transpose of the diagonal negative dual action
            # uses the negative *forward* exterior generator.
            m=SITE[0]
            assert {k:-c%P for k,c in ext(m)}=={
                k:-c%P for k,c in SB.ext_act(m,forward).items()}
    return dict(preflight_receipt=sha(receipt), signed_root_count=2*len(data),
                complete_curvature_forward_columns=2*len(data)*len(pairs),
                curvature_nonzero_entries=terms, repeated_spin_targets=len(spin_sites),
                site_transpose_forward_exterior_sign=-1, full_sparse_projector_replayed=False,
                no_invariant_read=True)


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('receipt',type=Path)
    print(json.dumps(audit(p.parse_args().receipt),sort_keys=True,indent=2))
