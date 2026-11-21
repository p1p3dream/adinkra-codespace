#!/usr/bin/env python3
"""Recouple the next frozen Maxwell source into four small Spin(11) problems."""

import argparse
from array import array
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import numpy as np

from count_frozen_Maxwell_top_packet import (
    WEYL_GENERATOR, ZERO, exterior, multiplicity, plus, tensor,
)
from seal_corrected_line_generic_cubic_origin import coo
from solve_descendant_prolongations import add
from stage_frozen_Maxwell_top_intertwiners import action_basis, FULL


PAIR=tuple(k for k in combinations_with_replacement(range(11),2) if k!=(0,0))
LAYOUT={k:j for j,k in enumerate(PAIR)}
CUBIC=tuple(k for k in combinations_with_replacement(range(11),3) if k.count(0)<2)
FORMS=tuple(sum(1<<j for j in t) for t in combinations(range(11),4))


def momentum_monomials(power):
    return tuple(k for k in combinations_with_replacement(range(11),power) if k.count(0)<2)


def mask_actions(mask,root):
    z=mask
    while z:
        b=z&-z
        q=b.bit_length()-1
        for r,c in root[q].items():
            t=1<<r
            if not t&mask:
                swaps=(mask&(max(t,b)-min(t,b))&~min(t,b)).bit_count()
                yield mask^b^t,c*(-1)**swaps
        z^=b


def quadratic_root(root):
    ans=[]
    for a,b in PAIR:
        out={}
        for i,j in ((a,b),(b,a)):
            for k,c in root[i].items():
                p=tuple(sorted((j,k)))
                if p==(0,0):
                    for z in range(1,11,2):
                        add(out,LAYOUT[z,z+1],-c)
                else:
                    add(out,LAYOUT[p],c)
        ans.append(out)
    return ans


def shell_monomials(layout, factors):
    w=list(sorted(factors))
    if w.count(0)<2:
        yield layout[tuple(w)],1
    else:
        del w[:2]
        for j in range(1,11,2):
            yield layout[tuple(sorted((*w,j,j+1)))],-1


def polynomial_root(root,basis):
    ids={k:j for j,k in enumerate(basis)}
    # q=y0^2+sum y_(j+) y_(j-). It must be invariant before reduction.
    poly={}
    for mon in ((0,0),*((j,j+1) for j in range(1,11,2))):
        for i,k in enumerate(mon):
            for w,c in root[k].items():
                m=list(mon);m[i]=w
                add(poly,tuple(sorted(m)),c)
    assert not poly
    result=[]
    for mon in basis:
        col={}
        for i,k in enumerate(mon):
            for w,c in root[k].items():
                m=list(mon);m[i]=w
                for j,s in shell_monomials(ids,m):
                    add(col,j,s*c)
        result.append(col)
    return result


def exterior_index(sw,missing):
    out=defaultdict(list)
    for ix in combinations(range(len(sw)),missing):
        weight=tuple(-sum(sw[j][k] for j in ix) for k in range(5))
        m=FULL^sum(1<<j for j in ix)
        out[weight].append(m)
    return out


def source_slots(ex,fw,wt):
    for f,t in enumerate(fw):
        z=tuple(a-b for a,b in zip(wt,t,strict=True))
        for m in ex.get(z,()):
            yield m,f,0


def donor_weight(m,k,vw,qw):
    return tuple(qw[k][j]+sum(vw[i][j] for i in range(11) if m>>i&1) for j in range(5))


def write_case(path,name,dom,ranges,step,dim,compact=False):
    path.mkdir(parents=True,exist_ok=True)
    offsets=[0]
    for v in ranges:
        offsets.append(offsets[-1]+len(v))
    ix=[{key:offsets[a]+i for i,key in enumerate(r)} for a,r in enumerate(ranges)]
    cols=[]
    ori=array('Q',[0]); row=array('I'); coeff=array('i')
    for key in dom:
        out={}
        for root,labels in enumerate(ix):
            for t,c in step(root,key):
                add(out,labels[t],c)
        if compact:
            for r,c in sorted(out.items()):
                row.append(r);coeff.append(c)
            ori.append(len(row))
        else:
            cols.append(out)
    if compact:
        f=path/'stage-operands.npz'
        np.savez_compressed(f,coordinate_basis=np.asarray(dom,dtype=np.uint32),
                            indptr=np.asarray(ori,dtype=np.uint64),indices=np.asarray(row,dtype=np.uint32),
                            coefficients=np.asarray(coeff,dtype=np.int32))
        entry=dict(expected_nullity=dim,shape=[offsets[-1],len(dom)],
                   root_target_counts=[len(v) for v in ranges],
                   compact_file=f.name,compact_file_sha256=sha256(f.read_bytes()).hexdigest(),
                   exact_nonzero_coefficients=len(row))
        print(name,len(dom),offsets[-1],len(row),dim,flush=True)
        return entry
    entry=dict(expected_nullity=dim,coordinate_basis=dom,
               root_target_counts=[len(v) for v in ranges],columns=cols)
    if dom:
        entry['coo']=coo(path/(name+'.coo'),cols,offsets[-1])
    print(name,len(dom),offsets[-1],sum(map(len,cols)),dim,flush=True)
    return entry


def stage(fixture,path,power=2,donor_only=False):
    raw=fixture.read_bytes()
    digest=sha256(raw).hexdigest()
    assert digest=='869254be42a5e544b92fe042743c3f14e38bdad7ca8be4d563e0b20e40037928'
    sw,vw,hw,roots,*_=action_basis(json.loads(raw))
    basis=momentum_monomials(power)
    assert len(basis)=={1:11,2:65,3:275,4:935,5:2717,6:7007,7:16445,8:35750}[power]
    QW=[tuple(sum(vw[a][j] for a in mon) for j in range(5)) for mon in basis]
    q=Counter(QW)
    tf=exterior(vw,4)
    donor=tensor(q,tf)
    types={x:multiplicity(donor,x) for x in sorted(donor)
           if min(x)>=0 and tuple(sorted(x,reverse=True))==x}
    types={x:n for x,n in types.items() if n}
    assert len(types)==(3 if power==1 else 4) and set(types.values())=={1}

    if not donor_only:
        if power not in (2,3):
            raise ValueError('For power >=4 use --donor-only and the B5 frame projector')
        ex5=exterior_index(sw,2*power+1)
        ex4=exterior_index(sw,2*power)
        Ch=tensor(Counter({w:len(v) for w,v in ex5.items()}),Counter(hw))
        Cs=Counter({w:len(v) for w,v in ex4.items()})
        expected={'H':{w:multiplicity(Ch,w) for w in types},
                  'scale':{w:multiplicity(Cs,w) for w in types}}
        wants={2:(51,2),3:(104,1)}[power]
        assert tuple(sum(v.values()) for v in expected.values())==wants

    donor_index={}
    qindex=defaultdict(list)
    for j,w in enumerate(QW):
        qindex[w].append(j)
    wants_weight=set(types)
    wants_weight.update(plus(w,r[0]) for w in types for r in roots)
    Fweights=[(m,tuple(sum(vw[i][k] for i in range(11) if m>>i&1)
                       for k in range(5))) for m in FORMS]
    for u in wants_weight:
        donor_index[u]=[(m,j,0) for m,v in Fweights
                        for j in qindex.get(tuple(a-b for a,b in zip(u,v,strict=True)),())]
        assert len(donor_index[u])==donor[u]
    qact=[polynomial_root(rv,basis) for _,_,rv,_ in roots]
    if power==2:
        assert qact==[quadratic_root(rv) for _,_,rv,_ in roots]
    for (delta,*_),r in zip(roots,qact,strict=True):
        assert all(QW[k]==plus(QW[j],delta) for j,c in enumerate(r) for k in c)
    def donor_action(a,key):
        m,i,_=key
        for n,z in mask_actions(m,roots[a][2]):
            yield (n,i,0),z
        for j,z in qact[a][i].items():
            yield (m,j,0),z

    catalogue=[]
    all_source=0
    cases={}
    metadata=lambda case: {k:v for k,v in case.items() if k not in ('coordinate_basis','columns')}
    def save(name,case):
        p=path/name
        (p/'stage.json').write_text(json.dumps(dict(
            schema='11d-frozen-Maxwell-recoupled-highest-weight-v1',
            fixture_sha256=digest,cases={name:case}),separators=(',',':'),sort_keys=True)+'\n')
    for pos,wt in enumerate(types):
        next_weights=[plus(wt,r[0]) for r in roots]
        bname=f'W{pos}'
        a=write_case(path/bname,bname,donor_index[wt],[donor_index[w] for w in next_weights],
                     donor_action,1)
        save(bname,a)
        rec=dict(type_weight=wt,external_tensor=metadata(a))
        for carrier,ex,fs in (() if donor_only else (('H',ex5,hw),('scale',ex4,(ZERO,)))):
            n=expected[carrier][wt]
            if not n:
                rec[carrier]=dict(expected_nullity=0)
                continue
            dom=list(source_slots(ex,fs,wt))
            rng=[list(source_slots(ex,fs,w)) for w in next_weights]
            acts=[{} for _ in roots]
            def lift_action(j,key):
                m,i,_=key
                r=roots[j]
                if m not in acts[j]:
                    acts[j][m]=tuple(mask_actions(m,r[1]))
                for k,z in acts[j][m]:
                    yield (k,i,0),z
                if carrier=='H':
                    for k,z in r[3][i].items():
                        yield (m,k,0),z
            name=f'{carrier}{pos}'
            a=write_case(path/name,name,dom,rng,lift_action,n,compact=power>2)
            save(name,a)
            rec[carrier]=metadata(a)
            all_source+=len(dom)
        catalogue.append(rec)
    coeff=lambda a:sum(c*a[tuple(l-u for l,u in zip(WEYL_GENERATOR,w,strict=True))]
                       for w,c in q.items())
    totals=dict(donor_only=True) if donor_only else dict(
        direct_highest_weight_source_columns=coeff(Ch)+coeff(Cs),
        recoupled_highest_weight_source_columns=all_source,total_lower_maps=sum(wants))
    (path/'catalogue.json').write_text(json.dumps(dict(
        schema='11d-frozen-Maxwell-next-recoupled-catalogue-v1',
        fixture_sha256=digest,
        momentum_polynomial_degree=power,external_carrier_dimension=len(basis)*330,
        degree_specific_momentum_monomials=basis,
        types=catalogue,**totals,
        scope=('The frame and scale intertwiners split by the four '
               'multiplicity-one external tensor types. The output consists '
               'of literal raising matrices, not a curvature solve.')),
        indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('fixture',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--power',type=int,choices=(1,2,3,4,5,6,7,8),default=2)
    p.add_argument('--donor-only',action='store_true')
    a=p.parse_args()
    stage(a.fixture,a.out,a.power,a.donor_only)
