#!/usr/bin/env python3
"""One saved-seed edge control and arithmetic audit; no descendant walk."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import gzip
import json

from p05_full32_metric_d9_panel83_weyl_scalar_preflight import (
    P,Q,N,A,WeylFrame,FROZEN,dual_coefficient)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('scalar',type=Path)
    ap.add_argument('alternative',type=Path)
    z=ap.parse_args()
    x=A.load(z.scalar);y=A.load(z.alternative)
    f=WeylFrame()
    a=z.scalar.with_name(z.scalar.stem+'-seed.json.gz')
    assert N.W.digest(a)==x['seed_recipe']['sha256']
    d=json.loads(gzip.decompress(a.read_bytes()))
    pair={}
    # Pick the first saved dual node; test the action of a monomial from
    # its incoming edge against the entire saved local covector.
    for node,s in d['seeds'][:1]:
        _,par,n=d['path'][node]
        u=-Q.B.ROOTS[n]
        dd={tuple(k):v for k,v in s}
        assert par>=0
        for target,value in list(dd.items())[:4]:
            test=[]
            for slot in range(4):
                for j,r in enumerate(f.spin_terms[u]):
                    if any(k==target[slot] and v for k,v in r):
                        qq=list(target)
                        qq[slot]=j
                        if slot<3:qq[:3]=sorted(qq[:3])
                        test.append(tuple(qq))
            for j,r in enumerate(f.vec_terms[u]):
                if r.get(target[4],0):test.append((*target[:4],j))
            for old in test:
                act=f.act(old,u)
                literal=sum(c*dd.get(k,0) for k,c in act.items())%P
                if not literal:continue
                # Independent reverse summation, including entries absent
                # from the sparse action. No propagation to the parent.
                transpose=sum(c*dual_coefficient(f,u,old,k) for k,c in dd.items())%P
                assert literal==transpose
                key=next(k for k in act if k in dd and act[k]*dd[k]%P)
                pair=dict(node=node,parent=par,lowering_root=int(u),predecessor=old,
                    saved_seed_nnz=len(dd),forward=literal,reverse=transpose,
                    contributing_key=key,transition=act[key]%P,saved_seed=dd[key])
                break
            if pair:break
    assert pair
    assert x['prior_charge']==14891505 and x['used']==x['prior_charge']+sum(x['additional'].values())>Q.CAP
    assert x['forward']['complete_seed_nodes']<x['forward_graph']['seed_nodes'] and 'value' not in x
    assert y['parent']==N.W.digest(z.scalar)
    assert y['axis']['charged']<=Q.CAP and y['axis']['values']==[36318] and y['old_contribution']==29203
    assert y['final_read']==(36318+29203)%P==0
    assert y['axis']['literal_branch']['compared_nonzero']
    e=A.load(FROZEN.with_suffix('.json'))
    assert e['target_residue']==34630 and e['old_unit']==62750
    def binding(path):return dict(file=path.name,sha256=sha256(path.read_bytes()).hexdigest())
    cv=Q.DOC/'p05_full32_metric_b8_traceless_block-20261203.json'
    n=next(b for b in A.load(cv)['blocks'] if b['weight']=='42000')['proof']['E']
    assert e['left']['reused']==n['output_sha256'] and (n['weight_size'],n['rank'],n['minor'])==(52,51,40)
    print(json.dumps(dict(schema='p05-d9-current-row83-bounded-continuation-v1', prime=P,
        source_receipts=[binding(p) for p in (z.scalar,a,z.alternative,z.alternative.with_name(z.alternative.stem+'-dots.json'))],
        exact_42000=dict(**x['exact_inventory'],left_highest=n,left_reference=binding(cv)),
        nonzero_saved_seed_edge=pair,
        weyl_state=dict(cost_prefix=x['prior_charge'],added=x['used']-x['prior_charge'],cap=x['cap'],
                        completed_edges=x['forward']['completed_edges'],
                        completed_seed_nodes=x['forward']['complete_seed_nodes'],
                        total_seed_nodes=x['forward_graph']['seed_nodes'],
                        scalar_returned=False,parked=True,full_meet_route_tested=False),
        other_direction=dict(id=y['id'],old_part=29203,new_part=36318,residual_read=0,
                             cost=y['axis']['charged'],scope='one candidate, at this prime'),
        status=dict(old_unit=62750,target=34630,last_natural_row_proven=82,natural_84_minor=False)),
        sort_keys=True,indent=2))


if __name__=='__main__':
    main()
