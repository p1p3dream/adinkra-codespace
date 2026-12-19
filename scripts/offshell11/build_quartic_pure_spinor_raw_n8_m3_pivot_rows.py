#!/usr/bin/env python3
"""Exact shared d_R+d_A rows for the m=3/m=4 raw N=8 comparison."""
from collections import defaultdict, deque
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import hashlib
import json

from build_quartic_pure_spinor_raw_n8_m4 import (
    LABELS, WEIGHTS, LOWER, clean, highest, metric_signs, sign, spin_raise, step,
    subtract,
)
from p06_selector_n1_128_right128_total768_highest import exact_kernel

ROOT = Path(__file__).resolve().parents[2]
M4 = ROOT / 'docs/scalar-superfield-pure-spinor-raw-n8-m4-columns-20261201.json'
M4_SHA = '915758c31c2466ce94d60a2bddeb2058ac16d3c9849c0974f5fb6a1c17621b66'


def sparse_add(dst, src, scale=1):
    subtract(dst, src, -scale)


def g(i, u):
    j = i if i < 8 else 15-i
    occ = bool(u & (1 << j))
    if occ != (i < 8):
        return {}
    s = (-1)**((u & ((1 << j)-1)).bit_count())
    if i < 8:
        s *= -2 * (-1)**((j & 5).bit_count())
    return {u ^ (1 << j):s}


def action(v, op):
    out={}
    for i,c in v.items():
        sparse_add(out,op(i),c)
    return out


def gprod(i,j,u):
    return action(g(j,u),lambda v:g(i,v))


def spinlift(label_map,u):
    out={}
    for i,coordinates in enumerate(label_map):
        for j,c in coordinates.items():
            # Inverse of h_ij=-c_i delta_(i+j,15) equals h_ij.
            h = -(-1)**((i & 5).bit_count())
            sparse_add(out,gprod(j,15-i,u),F(c*h,4))
    return out


def label_maps():
    maps=[]
    for lower in (False,True):
        for r in range(4):
            targets=[LOWER[r].get(i) if lower else spin_raise(i,r) for i in LABELS]
            maps.append([{} if j is None else {j:1} for j in targets])
    for r in range(4):
        maps.append([{i:WEIGHTS[i][r]} for i in LABELS])
    return maps


def transpose(m):
    out=[{} for _ in m]
    for j,col in enumerate(m):
        for i,c in col.items():
            out[i][j]=c
    return out


def active_data():
    h = metric_signs()
    mats = [[spinlift(m,u) for u in range(256)] for m in label_maps()]
    cliff_checks=lie_checks=0
    for u in range(256):
        for i in LABELS:
            for j in LABELS:
                out=gprod(i,j,u)
                sparse_add(out,gprod(j,i,u))
                want={u:-2*h[i]} if i+j==15 else {}
                assert out==want
                cliff_checks+=1
        for mapping,m in zip(label_maps(),mats):
            for i in LABELS:
                out=action(g(i,u),lambda v:m[v])
                sparse_add(out,action(m[u],lambda v:g(i,v)),-1)
                assert out==action(mapping[i],lambda j:g(j,u))
                lie_checks+=1
    dual = [[{i:-c for i,c in r.items()} for r in transpose(m)] for m in mats[:8]]
    weights=[]
    for u in range(256):
        assert all(not m[u] or set(m[u])=={u} for m in mats[8:])
        weights.append(tuple(-m[u].get(u,0) for m in mats[8:]))
    return dual,weights,cliff_checks,lie_checks


def highest_duals(dual,weights):
    out={}
    for ty,w in (('44',(4,0,0,0)),('84',(2,2,2,0))):
        cols=[u for u in range(256) if u.bit_count()%2==0 and weights[u]==w]
        rows=defaultdict(dict)
        for j,u in enumerate(cols):
            for r in range(4):
                for v,c in dual[r][u].items():
                    rows[r,v][j]=c
        rank,basis=exact_kernel(rows,len(cols))
        assert rank+1==len(cols) and len(basis)==1
        a=clean(dict(zip(cols,basis[0])))
        if next(iter(a.values()))<0:
            a={i:-c for i,c in a.items()}
        assert all(not action(a,lambda u:dual[r][u]) for r in range(4))
        out[ty]=a
    return out


def source_maps(dual, highest_dual, receipt):
    # On the even Fock dual the two maps vanish on the other summand.
    selected={}
    # A coupled rational echelon with both complete Hom columns.
    pivots={}
    for ty,n in (('44',44),('84',84)):
        seed,panel=highest(8,'exterior',(4,0,0,0) if ty=='44' else (2,2,2,0))
        assert [[list(k),c] for k,c in sorted(seed.items())]==receipt['source_highest'][ty]
        queue=deque([(highest_dual[ty],seed)])
        count=0
        while queue:
            u,v=queue.popleft()
            a={k:F(c) for k,c in u.items()}
            b=[{},{}]
            b[0 if ty=='44' else 1]={k:F(c) for k,c in v.items()}
            while a:
                j=min(a)
                c=a[j]
                if j not in pivots:
                    pivots[j]=({k:d/c for k,d in a.items()},
                               [{k:d/c for k,d in x.items()} for x in b])
                    count+=1
                    for r in range(4):
                        queue.append((action(u,lambda i:dual[4+r][i]),step(v,r,'exterior')))
                    break
                a0,b0=pivots[j]
                for dst,src in zip((a,*b),(a0,*b0)):
                    subtract(dst,src,c)
            else:
                assert not any(b)
        assert count==n
        selected[ty]=count
    assert len(pivots)==128 and all(i.bit_count()%2==0 for i in pivots)
    return pivots,selected


def evaluate_source(a,pivots):
    a={k:F(c) for k,c in a.items()}
    b=[{},{}]
    while a:
        j=min(a)
        c=a[j]
        a0,bb=pivots[j]
        subtract(a,a0,c)
        for dst,src in zip(b,bb):
            sparse_add(dst,src,c)
    return b


def dual_word(row,i,j,weyl=False):
    o={}
    for u in range(256):
        if u.bit_count()%2:
            continue
        value=sum(row.get(v,0)*c for v,c in gprod(i,j,u).items())
        if weyl and i+j==15:
            value+=(-1)**((i & 5).bit_count())*row.get(u,0)
        if value:
            o[u]=value
    return o


def add_eval(acc,rad,octads,out,arity):
    outset=set(out)
    for t,c in octads.items():
        if not set(t)<=outset or rad is not None and rad in t:
            continue
        complement=tuple(sorted(outset-set(t)-({rad} if rad is not None else set())))
        assert len(complement)==arity
        word=((rad,) if rad is not None else ())+complement+t
        assert tuple(sorted(word))==out
        val=c*sign(word)
        if val:
            acc[complement]=val


def make_rows(receipt,highest_dual,pivots):
    panels=[]
    for pr in receipt['radical_closure']['probe_rows']:
        target=pr['physical_type']
        target_row=highest_dual[target]
        rad=pr['radical_label']
        out=tuple(pr['output_wedge'])
        a=pr['active_sum_labels']
        words=[('b0_dR',ij,dual_word(target_row,*ij,weyl=True),rad,5)
               for ij in combinations(LABELS,2)]
        for j in LABELS:
            row={}
            for i in a:
                sparse_add(row,dual_word(target_row,i,j))
            words.append(('b1_dA',(j,),row,None,6))
        data={('44','b0_dR'):[],('44','b1_dA'):[],('84','b0_dR'):[],('84','b1_dA'):[]}
        for label,word,func,rad0,arity in words:
            for ty,octads in zip(('44','84'),evaluate_source(func,pivots)):
                coeff={}
                add_eval(coeff,rad0,octads,out,arity)
                data[ty,label] += [[word,radmask,str(c)] for radmask,c in sorted(coeff.items())]
        panels.append({
            'reference_m4_probe':pr,
            'rows_by_source_and_differential':
                {ty+'_'+label:values for (ty,label),values in data.items()},
            'nonzeros_by_source_and_differential':
                {ty+'_'+label:len(values) for (ty,label),values in data.items()},
        })
    return panels


def main():
    assert hashlib.sha256(M4.read_bytes()).hexdigest()==M4_SHA
    receipt=json.loads(M4.read_text())
    dual,weights,cliff,lie=active_data()
    high=highest_duals(dual,weights)
    pivots,dims=source_maps(dual,high,receipt)
    for ty,row in high.items():
        reduced=evaluate_source(row,pivots)
        for src,octads in zip(('44','84'),reduced):
            expected={tuple(k):v for k,v in receipt['source_highest'][ty]} if src==ty else {}
            assert octads==expected
    output=make_rows(receipt,high,pivots)
    panel=[[F(pr['row'][c]) for c in (1,2,3)]
           for pr in receipt['radical_closure']['probe_rows']]
    inverse=[[F(1,2),0,0],[0,F(1,156),0],[-F(3,624),0,F(5,624)]]
    assert all(sum(inverse[i][k]*panel[k][j] for k in range(3))==(i==j)
               for i in range(3) for j in range(3))
    assert all(sum(panel[i][k]*inverse[k][j] for k in range(3))==(i==j)
               for i in range(3) for j in range(3))
    print(json.dumps({
        'schema':'raw-n8-m3-m4-shared-closure-row-contractions-v1',
        'm4_sha256':M4_SHA,
        'active_algebra_entry_checks':cliff,'active_lie_commutator_checks':lie,
        'dual_highest_fock_rows':{ty:sorted(r.items()) for ty,r in high.items()},
        'active_dual_source_embedding_dimensions':dims,
        'convention':'active D before radical D; active form -c_i; primitive dual-highest source convention from m4 receipt',
        'panels':output,
        'pivot_inverse':[[str(z) for z in row] for row in inverse],
        'pivot_order':['672x84','128x44','128x84'],
        'scope':'Three reusable closure covectors on evaluated m3 symbol factors. The 41-to-11 covariant m3 symbol coefficient join is not supplied.',
    },separators=(',',':')))


if __name__=='__main__':
    main()
