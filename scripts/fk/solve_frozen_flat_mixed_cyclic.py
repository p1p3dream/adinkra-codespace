#!/usr/bin/env python3
"""Exact cyclic Cartan comparison for a two-degree strict-flat target weight."""

import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import gcd,lcm
from pathlib import Path

from check_frozen_flat_a3_injectivity import PIN
from classify_frozen_flat29_quadratic import roots
from classify_frozen_flat30_quadratic import integer_basis,old_order,setup
from probe_frozen_flat_mixed_top_quadratic import ETA,FULL,potential
from probe_frozen_flat_mixed_weight33_completion import Z,add,determinant,exterior_columns,inv,mul,neg,push
from run_frozen_flat_top_leading import load,put,sh
from stage_frozen_Maxwell_top_intertwiners import action_basis


def pairs(M, sign):
    assert (M.real==M.real.round()).all() and (M.imag==M.imag.round()).all()
    return [[(a,(sign[a]*int(M[a,j].real),sign[a]*int(M[a,j].imag)))
             for a in range(len(sign)) if M[a,j]] for j in range(M.shape[1])]


def coefficient_rank(columns):
    piv=[]; reduced=[]; selected=[]
    labels=sorted(set().union(*columns))
    for k in labels:
        r=[v.get(k,Z) for v in columns]
        for i,s in zip(piv,reduced,strict=True):
            if r[i]!=Z:
                r=[add(a,neg(mul(r[i],b))) for a,b in zip(r,s,strict=True)]
        i=next((i for i,v in enumerate(r) if v!=Z),None)
        if i is not None:
            piv.append(i)
            selected.append(k)
            reduced.append([mul(v,inv(r[i])) for v in r])
        if len(piv)==len(columns):
            break
    A=[[columns[j].get(k,Z) for j in piv] for k in selected]
    d=determinant(A)
    assert d!=Z
    kernels=[]
    for j in range(len(columns)):
        if j in piv:continue
        y=[Z]*len(columns)
        y[j]=(1,0)
        for i,r in reversed(list(zip(piv,reduced,strict=True))):
            y[i]=neg(sumg(mul(a,b) for a,b in zip(r,y,strict=True)))
        den=lcm(*(Fraction(v).denominator for x in y for v in x))
        v=[tuple(int(t*den) for t in x) for x in y]
        factor=gcd(*(t for x in v for t in x))
        v=[tuple(t//factor for t in x) for x in v]
        assert all(sumg(mul(c,s.get(k,Z)) for c,s in zip(v,columns,strict=True))==Z for k in labels)
        kernels.append(v)
    return dict(rank=len(piv),matrix_rows=len(labels),selected_columns=piv,selected_rows=selected,
                minor=A,determinant=d,exact_integer_gaussian_kernel=kernels)


def sumg(seq):
    z=Z
    for q in seq:z=add(z,q)
    return z


def combine(columns,coefficients):
    out={}
    for v,c in zip(columns,coefficients,strict=True):
        for k,t in v.items():push(out,k,mul(c,t))
    return out


class Evaluator:
    def __init__(self,translation,clifford,real_axis=None):
        assert sh(translation)==PIN
        u=load(translation); c=load(clifford)
        assert u['gamma_columns']==c['gamma_columns']
        self.g=[tuple(map(tuple,x)) for x in u['gamma_columns']]
        self.sw,self.vw,_,_,_,_,_,self.ops=setup(clifford)
        _,_,_,_,S,V,_=action_basis(c)
        self.v,self.s=pairs(V,ETA),pairs(S,(1,)*32)
        i=self.vw.index(old_order((-2,0,0,0,0)))
        self.p=dict(self.v[i])
        assert i==8
        if real_axis is not None:self.p={0:(1,0),real_axis:(1,0)}
        assert sumg(mul((ETA[a],0),mul(x,x)) for a,x in self.p.items())==Z
        raw=u['translation_i_coefficients']
        self.b=tuple(tuple((s,t) for s in range(32)
                           if (t:=sumg(mul(v,(raw[a][s][k],0)) for k,v in self.p.items()))!=Z)
                     for a in range(32))
        self.cache={}

    def wedge(self,A,contr=False):
        z={}
        for (f,*tail),v in A.items():
            for j,w in self.p.items():
                bit=1<<j
                if bool(f&bit)!=contr:
                    continue
                sign=(-1)**((f&(bit-1)).bit_count())*(ETA[j] if contr else 1)
                push(z,(f^bit,*tail),mul(v,mul(w,(sign,0))))
        return z

    def curl(self,A,contr=False):
        # Split the two Gaussian input factors into integer operations.
        z={}
        for i in (0,1):
            Q={k:v[i] for k,v in A.items() if v[i]}
            for j in range(2 if contr else 1):
                bp=tuple(tuple((s,v[j]) for s,v in b if v[j]) for b in self.b) if contr else ()
                phase=((1,0),(0,1),(-1,0))[i+j]
                for (word,form,s),v in potential(Q,self.g,bp,contr).items():
                    push(z,(form,word,s),mul(phase,(v,0)))
        return self.wedge(z)

    def highest(self,form_degree,holes,w,want):
        k=(form_degree,holes)
        if k not in self.cache:
            def wt(axes,W):return tuple(sum(W[a][j] for a in axes) for j in range(5))
            vec=[(v,wt(v,self.vw)) for v in combinations(range(11),form_degree)]
            by=defaultdict(list)
            for v in combinations(range(32),holes):by[wt(v,self.sw)].append(v)
            self.cache[k]=vec,by
        vec,by=self.cache[k]
        old=old_order(w)
        basis=[(f,t) for f,v in vec for t in by.get(tuple(a-b for a,b in zip(old,v,strict=True)),())]
        root_rank,H=integer_basis(roots(basis,self.ops),len(basis))
        assert len(H)==want and root_rank==len(basis)-want
        formcache={}
        spincache={}
        ans=[]
        for h in H:
            out={}
            for x,(f,s) in zip(h,basis,strict=True):
                if not x:continue
                if f not in formcache:formcache[f]=exterior_columns(self.v,f)
                if s not in spincache:spincache[s]=exterior_columns(self.s,s)
                for fm,u in formcache[f].items():
                    for sm,v in spincache[s].items():
                        sign=(-1)**(sum(z for z in range(32) if sm>>z&1)-holes*(holes-1)//2)
                        push(out,(fm,FULL^sm),mul(mul(u,v),(sign*x,0)))
            assert out
            ans.append(out)
        return ans,dict(cartesian_highest_slot_count=len(basis),exact_root_rank=root_rank,
                        cartesian_donor_nonzeros=[len(x) for x in ans])


def run(a):
    I=load(a.inventory)
    G,=[q for q in I['grades'] if q['combined_weight']==a.weight]
    assert not a.real_control or a.leading_only
    f=Evaluator(a.translation,a.clifford,a.real_axis if a.real_control else None)
    out=[]
    for case in G['cases']:
        w=tuple(case['weight'])
        x,stats=f.highest(2,32-G['linear_PBW'],w,case['linear_donor_multiplicity'])
        A1=[f.wedge(v) for v in x]
        assert all(not f.wedge(v) for v in A1)
        lower=coefficient_rank([f.curl(A) for A in A1])
        K=lower['exact_integer_gaussian_kernel']
        result=dict(**case,linear_root_basis=stats,leading_power=lower,
                    possible_leading_copies=len(K),total_mixed_leading_copies=None)
        print('leading',w,case['dimension'],len(K),flush=True)
        if not K:
            result['total_mixed_leading_copies']=0
        elif not a.leading_only:
            y,qs=f.highest(3,32-G['quadratic_PBW'],w,case['tangent_quadratic_multiplicity'])
            A2=[f.wedge(f.wedge(v,True)) for v in y]
            assert all(not f.wedge(v) and not f.wedge(v,True) for v in A2)
            assert all(not f.curl(v,True) for v in A2)
            c2=[f.curl(v) for v in A2]
            c1=[f.curl(combine(A1,v),True) for v in K]
            qr=coefficient_rank(c2)
            r=coefficient_rank(c2+c1)
            assert qr['rank']==len(c2)-case['homogeneous_quadratic_kernel_multiplicity']
            count=qr['rank']+len(K)-r['rank']
            assert 0<=count<=len(K)
            result.update(quadratic_root_basis=qs,quadratic_coefficient_rank=qr,coupled_augmented_rank=r,
                          total_mixed_leading_copies=count)
            print('coupled',w,qr['rank'],r['rank'],count,flush=True)
        out.append(result)
    put(a.output,dict(schema='11d-two-degree-mixed-strict-flat-cyclic-exact-v1',
        combined_weight=a.weight,fixed_clifford_sha256=sh(a.clifford),translation_sha256=sh(a.translation),
        complete_inventory_sha256=sh(a.inventory),extreme_null_momentum=f.p,
        cyclic_evaluation_is_highest_donor_times_lowest_harmonic_momentum=not a.real_control,
        raw_contraction_column_common_factor='i/2',cases=out,
        remaining_leading_dimension_upper_bound=sum(x['dimension']*
            (x['possible_leading_copies'] if x['total_mixed_leading_copies'] is None else x['total_mixed_leading_copies'])
            for x in out)))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('translation','clifford','inventory','output'):p.add_argument(k,type=Path)
    p.add_argument('--weight',type=int,required=True)
    p.add_argument('--leading-only',action='store_true')
    p.add_argument('--real-control',action='store_true')
    p.add_argument('--real-axis',type=int,choices=range(1,11),default=1)
    run(p.parse_args())
