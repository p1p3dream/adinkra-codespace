#!/usr/bin/env python3
"""Stage deterministic modular and rational probes for a complete Maxwell B5 frame."""
import argparse
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from solve_frozen_physical_anchor_scale import slots
from stage_frozen_Maxwell_B5_endpoint import (FICK, POS, RHO, SIM, coroot,
    fmod, max_power, root_matrices, write_rational_plan)
from stage_frozen_Maxwell_weighted_rows import halves, minus


P = 257


def sha(path):
    with path.open('rb') as f:
        h=sha256()
        while block:=f.read(1<<20):
            h.update(block)
    return h.hexdigest()


def stage(fixture, inventory, out, grade, slack, focus, packet='matter'):
    out.mkdir(parents=True, exist_ok=True)
    assert sha(fixture)==FICK
    J=json.loads(inventory.read_text())
    model=next(p for p in J['packets'] if p['sector']=='Maxwell' and p['packet']==packet)
    G=next(j for j in next(c for c in model['carriers'] if c['field']=='frame')['grades']
           if j['exterior_degree']==grade)
    frame, roots=root_matrices(json.loads(fixture.read_text()))
    T=halves(frame[0], min(grade,32-grade))
    by_weight=defaultdict(list)
    for i,w in enumerate(frame[2]):
        by_weight[w].append(i)
    @lru_cache(None)
    def masks(weight):
        return np.asarray(slots(T,grade,weight), dtype=np.uint32)
    blocks=[]
    for k, j in enumerate(G['types']):
        if focus is not None and k!=focus:
            continue
        wt=tuple(j['weight'])
        dim=j['receiver']
        assert j['donor']==1
        if not dim:continue
        d=out/f'H{k}'
        d.mkdir(exist_ok=True)
        # Index each block by (mask rank, frame label). Only selected slots
        # are materialized. Exterior complements never go through C(32,9).
        groups=[(masks(minus(wt,w)), labels) for w,labels in sorted(by_weight.items())]
        end=np.cumsum([len(a)*len(b) for a,b in groups])
        assert end[-1]>=dim
        seed_count=min(512,int(end[-1]))
        hdr=[f'FK_AST_B5_2 {P} {len(POS)} {grade}']
        for a, ((e,_,h),(g,_,b)) in reversed(list(zip(POS,roots,strict=True))):
            cap=max_power(wt,a,min(grade,32-grade)+3)
            shift=coroot(wt,a)+coroot(RHO,a)
            assert 0<=cap<=9 and 0<shift and shift+cap<P
            hdr.append(f'{cap} {shift} {int(a in SIM)}')
            for O in (e,h,g,b):
                terms=[(i,v,fmod(c,P)) for i,col in enumerate(O) for v,c in col.items()]
                assert all(c for _,_,c in terms)
                hdr.extend([str(len(terms)),*(f'{i} {v} {c}' for i,v,c in terms)])
        header='\n'.join(hdr)+'\n'
        plans=[]
        for seed in range(dim+slack):
            rng=np.random.default_rng(np.random.SeedSequence([23_190_711,grade,k,seed]))
            indices=rng.choice(end[-1],size=seed_count,replace=False)
            data={}
            for i,x in zip(indices,rng.integers(1,P,size=len(indices)),strict=True):
                t=int(np.searchsorted(end,i,side='right'))
                a,b=groups[t]
                m,s=divmod(int(i-(end[t-1] if t else 0)),len(b))
                coordinate=(int(a[m]),b[s])
                data[coordinate]=int(x if x<=P//2 else x-P)
            assert len(data)==len(indices)
            q=min(data)
            mod=d/f'{seed:03d}.mod.plan'
            rat=d/f'{seed:03d}.rational.plan'
            mod.write_text(header+str(len(data))+'\n'+''.join(
                f'{m} {h} {v%P}\n' for (m,h),v in sorted(data.items()))+
                f'1\n{q[0]} {q[1]} 1\n')
            write_rational_plan(rat,grade,wt,roots,data,[(q,1)])
            plans.append(dict(trial=seed,modular=mod.name,modular_sha256=sha(mod),
                              rational=rat.name,rational_sha256=sha(rat)))
        blk=dict(block=d.name,grade=grade,weight=wt,expected=dim,ambient=int(end[-1]),
                 prime=P,plans=plans,fixture_sha256=FICK,inventory_sha256=sha(inventory))
        (d/'plans.json').write_text(json.dumps(blk,indent=2,sort_keys=True)+'\n')
        blocks.append({k:r for k,r in blk.items() if k!='plans'})
        print(d.name,grade,wt,int(end[-1]),dim,len(plans),flush=True)
    if focus is None:
        assert sum(p['expected'] for p in blocks)==G['hom_dimension']
    (out/'frame-plan.json').write_text(json.dumps(dict(
        schema='11d-frozen-Maxwell-weight-enumerated-B5-frame-v1',grade=grade,packet=packet,
        blocks=blocks,full_frame_dimension=G['hom_dimension'],focused=focus),indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for a in ('fixture','inventory','out'):
        p.add_argument(a,type=Path)
    p.add_argument('--grade',type=int,choices=(31,29,27,25,23,21,19,17),default=23)
    p.add_argument('--packet',choices=('matter','metric'),default='matter')
    p.add_argument('--extra-trials',type=int,default=6)
    p.add_argument('--focus',type=int,choices=range(4))
    a=p.parse_args()
    stage(a.fixture,a.inventory,a.out,a.grade,a.extra_trials,a.focus,a.packet)
