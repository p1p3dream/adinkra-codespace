#!/usr/bin/env python3
"""Test the full two-dimensional exceptional kernels over their exact fields."""
from fractions import Fraction as F
import json
import sympy as S

import certify_quartic_pure_spinor_raw_n8_orbit_separation as p
import seal_quartic_pure_spinor_raw_n8_expanded_pencil as q


def main():
    pencil,sealed=q.read('expanded-pencil')
    assert sealed==p.g.PENCIL_SHA
    prod,_=q.read('m3-gamma-products')
    extra,_=q.read('m3-projected-products')
    order=pencil['retained_m3_indices']
    delta=[g['products'][s]['delta_m4'] for g in prod['actual_product_closure_rows']
           for s in ('44','84')]+extra['delta_m4']
    G=p.g.Generic()
    meta=json.loads(p.g.proj.HIGH.read_text());prior=json.loads(p.g.proj.EVAL.read_text())
    j=2
    ch=p.g.proj.Channel(meta['channels'][j]['exterior_irrep'],[1,4],G.tbl,G.g,
                        meta['channels'][j],prior['channels'][j])
    vec=G.channels[0].on_point(p.LAM)+ch.on_point(p.LAM)
    pro=p.cl.gram.Probe(p.LAM,(),G.tbl)
    mem={i:{} for i in order if i<=8}
    t=S.Symbol('t')
    trials=[]
    g=S.Matrix(pencil['generic_kernel'])
    for z in pencil['finite_exceptional_strata']:
        f=S.Poly(z['factor'],t,domain=S.QQ)
        if f.degree()==1 and f.eval(0)!=0:continue
        vectors=[S.Matrix([S.sympify(v) for v in a]) for a in z['necessary_kernel']]
        assert len(vectors)==2
        basis=S.Matrix.hstack(*vectors)
        coeffs=basis.gauss_jordan_solve(g)[0]
        def red(x):return S.Poly(x,t,domain=S.QQ).rem(f.monic()).as_expr()
        piv=next(j for j,v in enumerate(coeffs) if red(v)!=0)
        v=vectors[1-piv]
        assert len(coeffs)==2 and all(red(x)==0 for x in basis*coeffs-g)
        assert any(red(g[i]*v[j]-g[j]*v[i]) for i in range(8) for j in range(i))
        trials.append([z['factor'],tuple(zip(g,v)),f.monic(),[]])

    lab=p.lie_group();stab=p.stab(lab,G.tbl);real=p.action_matrices(lab,stab)
    _,w,*_=p.cl.pc.active_data()
    probes=[(b,u,m) for b in (2,1,0,3)
            for u,m in p.separating(real,4,b,w)['complete_coordinate_probes']]
    for b,u,m in probes:
        ty='exception'+str(u);G.ps.rows[ty]={u:1}
        a,r=G.ps.m3_rows(b,p.LAM,ty,m)
        D=p.g.m4_row(G.ps,b,p.LAM,ty,m)
        pairs=[]
        for i in order:
            rr=[]
            for s in range(2):
                ed=dict(a[s]);p.cl.pc.sparse_add(ed,r[s])
                if i<=8:
                    z=sum(c*p.cl.qcoef(mem[i],k,pro,G.g[i-1]) for k,c in ed.items())
                else:
                    xx=vec[i-9]
                    z=sum(c*xx.get(k,0) for k,c in ed.items())
                z+=sum(c*F(d) for c,d in zip(D,delta[2*(i-1)+s]))
                rr.append(z)
            pairs.append(rr)
        for fac,span,mod,rows in trials:
            if rows and rows[-1]['residual_on_basis'][1]!='0':continue
            v=[]
            for k in range(2):
                z=sum((t*a+b)*x[k] for x,(a,b) in zip(span,pairs))
                v.append(str(S.Poly(z,t,domain=S.QQ).rem(mod).as_expr()))
            assert v[0]=='0'
            rows.append(dict(b=b,active_fock_mask=u,radical_word=m,
                             residual_on_basis=v))
        if all(rows[-1]['residual_on_basis'][1]!='0' for _,_,_,rows in trials):break
    result=[]
    for fac,span,mod,rows in trials:
        rank=int(any(row['residual_on_basis'][1]!='0' for row in rows))
        assert rank or len(rows)==len(probes)
        result.append(dict(factor=fac,full_necessary_kernel_basis=[list(map(str,col)) for col in zip(*span)],
                           tested_rows=rows,d3_rank=rank,closed_kernel_dimension=2-rank))
    print(json.dumps(dict(schema='raw-n8-exceptional-full-kernel-closure-v1',pencil_sha256=sealed,
                          same_separating_orbit=p.LAM,results=result),separators=(',',':')))


if __name__=='__main__':
    main()
