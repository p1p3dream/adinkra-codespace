#!/usr/bin/env python3
"""Certified orbit separation for the fixed generic completed field."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement
import argparse
import json
import sys

import probe_quartic_pure_spinor_raw_n8_generic_residual as g
import probe_quartic_pure_spinor_raw_n8_joined_closure as cl
import build_quartic_pure_spinor_raw_n8_m3_channel_highests as h
from p06_selector_n1_128_right128_total768_highest import exact_kernel

LAM=((0,1),(7,1),(24,1),(31,1))
PRIME=h.P


def multi(a,b):
    v=defaultdict(int)
    for (i,j),c in a.items():
        for (k,l),d in b.items():
            if j==k:v[i,l]+=c*d
    return cl.pc.clean(v)


def bracket(a,b):
    v=multi(a,b)
    for k,x in multi(b,a).items():v[k]=v.get(k,0)-x
    return cl.pc.clean(v)


def lie_group():
    simple=[]
    for r in range(1,5):
        for f in (h.sr,g.lower):
            simple.append({(q%16,i):1 for i in range(16) if (q:=f(i,r))>=0})
    gs=[];basis={}
    def add(v):
        row=[v.get((i,j),0) for i in range(16) for j in range(16)]
        if g.cl.gram.insert(row,basis,PRIME) is not None:gs.append(v)
    for x in simple:add(x)
    i=0
    while i<len(gs) and len(gs)<36:
        for y in simple:add(bracket(y,gs[i]))
        i+=1
    assert len(gs)==36
    return gs


def stab(gs,tbl):
    assert cl.gram.pure(LAM,tbl) and g.jac(LAM,tbl)==9
    lam=dict(LAM)
    mat=defaultdict(dict)
    for n,v in enumerate(gs):
        for side in (0,16):
            for (i,j),c in v.items():
                if side+j in lam:
                    ri=side+i
                    mat[ri][n]=mat[ri].get(n,0)+c*lam[side+j]
    # Last coordinates scale active and radical independently.
    for i,c in LAM:mat[i][36+(i<16)]=c
    rank,k=exact_kernel(mat,38)
    assert rank==23 and len(k)==15
    return k


def weights(g,b):
    aa=[i for i,c in LAM if i>=16];rr=[i for i,c in LAM if i<16]
    return {cl.sum_weight(l+r) for l in combinations_with_replacement(aa,g-b)
            for r in combinations_with_replacement(rr,b)}


def action_matrices(gs,stab):
    output=[]
    for vec in stab:
        s=defaultdict(dict)
        for i,g0 in enumerate(gs):
            if vec[i]:
                for (a,b),v in g0.items():s[b][a]=s[b].get(a,0)+v*vec[i]
        columns=[cl.pc.clean(s[i]) for i in range(16)]
        active=[cl.pc.spinlift(columns,u) for u in range(256)]
        output.append((columns,active,vec[-2],vec[-1]))
    return output


def vec_exterior(word,radial):
    ans={}
    for k,i in enumerate(word):
        for j,c in radial[i].items():
            if i!=j and j in word:continue
            w=word[:k]+(j,)+word[k+1:]
            q=tuple(sorted(w))
            z=ans.get(q,0)+cl.pc.sign(w)*c
            if z:ans[q]=z
            else:ans.pop(q,None)
    return ans


def separating(gs,g0,b,dualw,internal=False):
    basis=[]
    N=13+b
    E=cl.radical_masks(N);ww=weights(g0,b)
    for u in range(256):
        if u.bit_count()%2!=(g0-N)%2:continue
        for w in sorted(ww):
            for m in E.get(tuple(a+c for a,c in zip(w,dualw[u])),()):
                basis.append((u,m))
    assert len(set(basis))==len(basis)
    rows=defaultdict(dict)
    for i,(u,m) in enumerate(basis):
        for j,(radial,cliff,a,bb) in enumerate(gs):
            for v,c in cliff[u].items():
                h.add(rows,(j,v,m),i,2*c)
            for e,v in vec_exterior(m,radial).items():
                h.add(rows,(j,u,e),i,2*v)
            h.add(rows,(j,u,m),i,2*((g0-b)*a+b*bb))
    assert all(F(c).denominator==1 for v in rows.values() for c in v.values())
    rows={k:{i:int(c) for i,c in v.items()} for k,v in rows.items() if v}
    if internal:return basis,rows
    free,_=h.ff_null(len(basis),rows,PRIME)
    cols=[basis[i] for i in free]
    return dict(g=g0,b=b,n=len(basis),stabilizer_rows=len(rows),
                modular_pivot_rank=len(basis)-len(free),complete_coordinate_probes=cols)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--panel-only',action='store_true')
    args=ap.parse_args()
    tbl=cl.gram.load_gamma()
    labels=lie_group();ker=stab(labels,tbl)
    real=action_matrices(labels,ker)
    d,w,*_=cl.pc.active_data()
    sizes=[separating(real,4,b,w) for b in range(4)]
    print('separating sizes',[(x['b'],x['n'],len(x['complete_coordinate_probes'])) for x in sizes],file=sys.stderr,flush=True)
    out=[]
    if not args.panel_only:
        G=g.Generic()
        for row in sizes:
            for u,m in row['complete_coordinate_probes']:
                label='raw'+str(u);G.ps.rows[label]={u:1}
                val=G.row(row['b'],LAM,label,m)
                out.append(val)
                print('closure',row['b'],u,val['residual'],file=sys.stderr,flush=True)
                if F(val['residual']):break
            if out and F(out[-1]['residual']):break
    print(json.dumps(dict(schema='raw-n8-fixed-point-orbit-separation-v1',pure_point=LAM,
                          orbit_lie_rank=23,stabilizer_basis=ker,stabilizer_panels=sizes,
                          exact_residual_rows=out,
                          generic_closed=(not args.panel_only and len(out)==sum(len(x['complete_coordinate_probes']) for x in sizes)
                                          and all(F(x['residual'])==0 for x in out))),separators=(',',':')))


if __name__=='__main__':
    main()
