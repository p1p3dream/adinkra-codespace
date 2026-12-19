#!/usr/bin/env python3
"""Exact vertex bounds from composing the two uncurled physical relations."""

import argparse
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

from solve_descendant_global_origin import reduce_row, sha
from solve_descendant_prolongations import Q, add, echelon

N=11


def bits(m):
    return tuple(i for i in range(N) if m>>i&1)


def odd(axes):
    m=0
    for a in axes:
        m^=1<<a
    return m


def transfer(m,a,b):
    """e^a wedge i_b on a Cartesian four-form."""
    if not m>>b&1:
        return None
    t=m^(1<<b)
    if t>>a&1:
        return None
    return t^(1<<a), (-1)**((m&((1<<b)-1)).bit_count()+(t&((1<<a)-1)).bit_count())


def gamma_check(g):
    # All 66 symmetric vector pairs, all 330 four-form slots, all 32
    # spinor coordinates. The metric signs implement lower gamma indices.
    def action(word,s):
        c=1
        for a in reversed(word):
            s,t=g[a][s]
            c*=t
        return s,c
    count=0
    for a,b in combinations_with_replacement(range(N),2):
        for fs in combinations(range(N),4):
            m=odd(fs)
            for s in range(32):
                lhs={}
                for x,y in ((a,b),(b,a)):
                    k,c=action((x,y,*fs),s)
                    add(lhs,k,-c*(-1 if x==0 else 1)*(-1 if y==0 else 1))
                    if y in fs:
                        t=fs.index(y)
                        k,c=action((x,*fs[:t],*fs[t+1:]),s)
                        add(lhs,k,3*c*(-1)**(t+(x==0)))
                rhs={}
                if a==b:
                    t,c=action(fs,s)
                    add(rhs,t,-2*c*(-1 if a==0 else 1))
                for x,y in ((a,b),(b,a)):
                    z=transfer(m,x,y)
                    if z is not None:
                        n,d=z
                        t,c=action(bits(n),s)
                        add(rhs,t,3*d*c*(-1 if x==0 else 1))
                assert rhs==lhs
                count+=1
    return count


def case(degree,weight,literal,maxwell):
    target_tag=(1<<weight)-1
    # Work in a complex Euclidean orthonormal basis. The diagonal complex
    # change of the time axis does not alter any of the row dimensions.
    def field(row,prefix,form,c):
        if not literal:
            add(row,(1,prefix,form,0),Q(c))
        else:
            for j in bits(form):
                mon=tuple(sorted((*prefix,j)))
                add(row,(1,mon,form^(1<<j),0),Q(c*(-1)**((form&((1<<j)-1)).bit_count())))
    rows=[]
    targets=[]
    for ps in combinations_with_replacement(range(N),degree):
        tag=target_tag^odd(ps)
        if tag.bit_count()==4:
            t={}
            field(t,ps,tag,1)
            targets.append(t)
        for a,b in combinations_with_replacement(range(N),2):
            f=tag^(1<<a)^(1<<b)
            if f.bit_count()!=4:
                continue
            row={}
            if a==b:
                field(row,ps,f,-2)
            for i,j in ((a,b),(b,a)):
                # Invert the row operation e^i wedge i_j on a form label.
                z=transfer(f,j,i)
                if z is not None:
                    m,k=z
                    field(row,ps,m,3*k)
                # Actual ordinary metric gradient parameter.
                add(row,(0,tuple(sorted((*ps,i))),f,j),Q(-1))
            rows.append(row)
    for ps in combinations_with_replacement(range(N),degree-1) if degree else ():
        mask=target_tag^odd(ps)
        if not literal and mask.bit_count()==5:
            row={}
            for a in bits(mask):
                field(row,tuple(sorted((*ps,a))),mask^(1<<a),(-1)**((mask&((1<<a)-1)).bit_count()))
            rows.append(row)
        if maxwell and mask.bit_count()==3:
            row={}
            for a in range(N):
                if not mask>>a&1:
                    field(row,tuple(sorted((*ps,a))),mask^(1<<a),(-1)**((mask&((1<<a)-1)).bit_count()))
            rows.append(row)
    keys={key:i for i,key in enumerate(sorted(set().union(*(x.keys() for x in rows+targets))))}
    def ix(row):
        return {keys[k]:v for k,v in row.items()}
    basis=echelon(ix(x) for x in rows)
    rest=[reduce_row(ix(t),basis) for t in targets]
    return dict(momentum_degree=degree,axis_parity_weight=weight,literal_curl=literal,impose_maxwell=maxwell,
                rows=len(rows),columns=len(keys),rank=len(basis),target_rows=len(targets),
                nonzero_residuals=sum(bool(r) for r in rest),target_residual_rank=len(echelon(rest)))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('fixture',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--degree',type=int,nargs='+',default=[1,2])
    a=p.parse_args()
    g=json.loads(a.fixture.read_text())['gamma_columns']
    n=gamma_check(g)
    ans=[]
    for d in a.degree:
        for w in sorted({(f^odd(ps)).bit_count() for ps in combinations_with_replacement(range(N),d)
                         for f in [15]}):
            for l,m in ((True,False),(True,True)):
                row=case(d,w,l,m)
                ans.append(row)
                print(row,flush=True)
    a.output.write_text(json.dumps(dict(schema='11d-uncurled-flux-vertex-composed-metric-rows-v1',
        fixture_sha256=sha(a.fixture),gamma_coefficient_checks=n,results=ans,
        scope='Necessary composed algebraic consequence of both uncurled relations in an actual gradient metric. Not sufficient for the full superspace equations.'),indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
