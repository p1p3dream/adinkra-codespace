#!/usr/bin/env python3
"""Exact donor lowering words for the open parabolic Maxwell test pair."""

import argparse
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

from count_frozen_Maxwell_top_packet import WEYL_GENERATOR
from solve_descendant_prolongations import add, axpy
from stage_frozen_Maxwell_next_recoupled import mask_actions, momentum_monomials, polynomial_root
from stage_frozen_Maxwell_top_intertwiners import action_basis
from stage_frozen_Maxwell_B5_endpoint import POS, SIM, permutation_sign, root_matrices, rotor

FORM=sum(1<<j for j in (1,3,5,7))


def digest(f):
    return sha256(f.read_bytes()).hexdigest()


def insert(piv,raw,tag):
    r=dict(raw)
    c={tag:Q(1)}
    while r:
        j=min(r)
        if j not in piv:
            q=1/r[j]
            piv[j]=({k:q*x for k,x in r.items()}, {k:q*x for k,x in c.items()})
            return True
        a,b=piv[j]
        z=-r[j]
        axpy(r,a,z)
        axpy(c,b,z)
    return False


def extract(piv,target):
    r=dict(target)
    c={}
    while r:
        j=min(r)
        a,b=piv[j]
        z=r[j]
        axpy(r,a,-z)
        axpy(c,b,z)
    return c


def paths(roots,initial,bound,momenta):
    n=len(roots)
    qroots=[polynomial_root(r[2],momenta) for r in roots]

    @lru_cache(None)
    def action(j,m,a):
        res={}
        for k,c in mask_actions(m,roots[j][2]):
            add(res,(k,a),c)
        for k,c in qroots[j][a].items():
            add(res,(m,k),c)
        return res

    @lru_cache(None)
    def space(step):
        if not any(step):
            return (((),initial),)
        pivot={}
        keep=[]
        for j in range(n):
            if not step[j]:
                continue
            prev=step[:j]+(step[j]-1,)+step[j+1:]
            for w,x in space(prev):
                r={}
                for (m,a),c in x.items():
                    axpy(r,action(j,m,a),c)
                w=w+(j,)
                if insert(pivot,r,w):
                    keep.append((w,r))
        return tuple(keep)

    return space(bound),space.cache_info().currsize


def prop(a,b):
    q=0
    v=[]
    for x,y in zip(a,b,strict=True):
        q+=x-y
        assert q%2==0
        v.append(q//2)
    return tuple(v)


def transfer(fixture,replay,out,weyl_short=False):
    cat=replay/'catalogue.json'
    catalogue=json.loads(cat.read_text())
    assert catalogue['fixture_sha256']==digest(fixture)
    data=json.loads(fixture.read_text())
    _,vw,_,roots,*_=action_basis(data,lowering=True)
    degree=catalogue.get('momentum_polynomial_degree',2)
    mom=momentum_monomials(degree)
    assert tuple(map(tuple,catalogue['degree_specific_momentum_monomials']))==mom
    actual_weight=tuple(a+degree*b for a,b in zip(WEYL_GENERATOR,vw[8],strict=True))
    ext=tuple(j for j in range(11) if FORM>>j&1)
    if weyl_short:
        frame,factors=root_matrices(data)
        spin,v=rotor(frame)
        dest=[v[j][0] for j in ext]
        k,c=v[8]
        assert c==1 and all(v[j][1]==1 for j in ext)
        coeff=permutation_sign(dest)
        def dyadic(table):
            ans=[]
            for j,x in table:
                assert not x.imag and abs(x.real) in (0.5,1,2)
                ans.append((j,1 if x.real>0 else -1,{0.5:-1,1:0,2:1}[abs(x.real)]))
            return ans
        sv,vv=dyadic(spin),dyadic(v)
        # The literal Chevalley matrices have a retained normalization. Derive
        # their ratios to the B5 projector's lowerings in all three carriers.
        simple_lower=[]
        for j,(_, *old) in enumerate(roots):
            q=POS.index(SIM[j])
            fix=factors[q][1]
            n=Q(next(iter(old[0][next(i for i,r in enumerate(old[0]) if r)].values()))) / \
              next(iter(fix[0][next(i for i,r in enumerate(old[0]) if r)].values()))
            for a,b in zip(old,fix,strict=True):
                assert all(x=={k:n*v for k,v in y.items()} for x,y in zip(a,b,strict=True))
            simple_lower.append((len(POS)-q-1,n.numerator,n.denominator))
    else:
        dest,k,coeff=ext,8,1
    target_weight=tuple(sum(vw[j][i] for j in dest)+degree*vw[k][i] for i in range(5))
    mom_mask=sum(1<<j for j in dest)
    monomial=mom.index((k,)*degree)
    out.mkdir(parents=True,exist_ok=True)
    raw={}
    summary=[]
    hashes={'catalogue':digest(cat),'Clifford':digest(fixture)}
    for i,row in enumerate(catalogue['types']):
        lab=f'W{i}'
        s=replay/lab/'stage.json'
        e=replay/lab/'exact-kernel.json'
        hashes[lab]=digest(s)
        hashes[lab+'-kernel']=digest(e)
        a=json.loads(s.read_text())['cases'][lab]
        E=json.loads(e.read_text())
        assert E['raw_stage_sha256']==hashes[lab]
        w,=E['cases'][lab]['kernel_basis']
        t={tuple(a['coordinate_basis'][j][:2]):Q(x,y) for j,x,y in w}
        bound=prop(row['type_weight'],target_weight)
        assert min(bound)>=0
        values,count=paths(roots,t,bound,mom)
        for word,v in values:
            raw[i,word]=v
        summary.append(dict(type_weight=row['type_weight'],weight_space_dimension=len(values),
                            simple_lowering_counts=bound,examined_weight_spaces=count))
        print(lab,bound,len(values),count,flush=True)
    pivots={}
    for k,v in raw.items():
        assert insert(pivots,v,k),'external type decomposition was not direct'
    donor_coefficient=coeff
    target={(mom_mask,monomial):Q(donor_coefficient)}
    coeff=extract(pivots,target)
    check={}
    for k,c in coeff.items():
        axpy(check,raw[k],c)
    assert check==target
    selected=[[i,list(w),v.numerator,v.denominator] for (i,w),v in sorted(coeff.items())]
    print('exact donor transfer terms',len(selected),flush=True)
    output=dict(schema='11d-frozen-Maxwell-parabolic-donor-word-v1',
                input_sha256=hashes,target_weight=target_weight,generator_form_mask=FORM,
                momentum_polynomial_degree=degree,momentum_dual_monomial=monomial,
                complex_null_covector=[[a,1] for a in (7,8)],
                exact_donor_terms=selected,types=summary,
                scope=('Apply the same lowering words to each receiving highest vector, '
                       'in the matching external type. This gives a full covariant family '
                       'evaluated on the open pair, not yet its literal curvature rows.'))
    # The complex covector is p_7=1 and p_8=i in Cartesian components.
    output['complex_null_covector']={'7':['1','0'],'8':['0','1']}
    if weyl_short:
        output.update(anchor_weight=actual_weight,
                      donor_evaluated_form_mask=mom_mask,donor_evaluated_coefficient=donor_coefficient,
                      simple_lowering_scale_for_B5=simple_lower,
                      receiver_weyl_rotor=dict(table_encoding='destination, sign, power of two',
                                               old_to_short_spin=sv,old_to_short_vector=vv),
                      scope='Use the short lowering words, then apply the inverse Weyl rotor to return to the literal open pair.')
    (out/'donor-transfer.json').write_text(json.dumps(output,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for a in ('fixture','replay','out'):
        p.add_argument(a,type=Path)
    p.add_argument('--weyl-short',action='store_true')
    z=p.parse_args()
    transfer(z.fixture,z.replay,z.out,z.weyl_short)
