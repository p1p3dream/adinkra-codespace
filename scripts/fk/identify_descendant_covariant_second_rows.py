#!/usr/bin/env python3
"""Identify the exact additional second-prolongation rows in Clifford form."""

import argparse
import json
from pathlib import Path

from solve_descendant_global_origin import Global, reduce_row, sha
from solve_descendant_prolongations import Q, add, axpy, echelon
from verify_primitive_curvature_local_resolution import clifford, slash, wedge


def candidates(g):
    G = g.g
    W = lambda x: clifford(G,x,True)
    T = lambda x: clifford(G,x,False)
    basis = [tuple(int(v==j) for v in range(11)) for j in range(11)]
    keys = ('slash_R','p_wedge_T_R','W_iota_p_R','W_slash_T_R',
            'W2_iota_p_T_R','W2_slash_T2_R','W_p_wedge_T2_R')
    idx = {m:j for j,m in enumerate(g.rr)}
    rows = {k:[{} for _ in g.rr] for k in keys}
    for v, p in enumerate(basis):
        P = lambda x: slash(G,p,x)
        I = lambda x: wedge(p,x,True)
        E = lambda x: wedge(p,x)
        for j,m in enumerate(g.rr):
            x = {(m,g.r_spin(0,v,j)):Q(1)}
            t = T(x)
            tt = T(t)
            ys = (P(x),E(t),W(I(x)),W(P(t)),W(W(I(t))),W(W(P(tt))),W(E(tt)))
            for key,y in zip(keys,ys,strict=True):
                for (mask,s),c in y.items():
                    assert s==(g.gx[0]^g.flips[mask])
                    add(rows[key][idx[mask]],55*v+j,c)
    return rows


def projector(g):
    T=lambda x:clifford(g.g,x,False)
    W=lambda x:clifford(g.g,x,True)

    def gamma_symmetric(v):
        y={}
        for (mask,s),c in v.items():
            j=mask.bit_length()-1
            for i,line in enumerate(g.g):
                t,d=line[s]
                add(y,(*sorted((i,j)),t),c*d*(-1 if i==0 else 1)*(2 if i==j else 1))
        return y

    def trace(v):
        y={}
        for (a,b,s),c in v.items():
            for i,j in ((a,b),) if a==b else ((a,b),(b,a)):
                t,d=g.g[i][s]
                add(y,(1<<j,t),c*d)
        return y

    def project(tmp):
        z=trace(tmp)
        axpy(z,W(T(z)),Q(1,2))
        y={k:13*c for k,c in tmp.items()}
        axpy(y,gamma_symmetric(z),-1)
        assert not trace(y)
        return y

    return project, gamma_symmetric


def primitive_symmetric(g):
    pairs=[(a,b) for a in range(11) for b in range(a,11)]
    ids={ab:i for i,ab in enumerate(pairs)}
    rows=[{} for _ in pairs]
    T=lambda x:clifford(g.g,x,False)
    project, _ = projector(g)
    for v in range(11):
        for i,m in enumerate(g.rr):
            x=T({(m,g.r_spin(0,v,i)):Q(1)})
            tmp={}
            for (mask,s),c in x.items():
                j=mask.bit_length()-1
                add(tmp,(*sorted((v,j)),s),c*(2 if v==j else 1))
            y=project(tmp)
            for (a,b,s),c in y.items():
                assert s==(g.gx[0]^g.gx[a]^g.gx[b])
                add(rows[ids[a,b]],v*55+i,c)
    return rows


def combinations_in_span(rows, constraints):
    diffs = [[reduce_row(row,constraints) for row in t] for t in rows.values()]
    equations = {}
    for k,rr in enumerate(diffs):
        for i,r in enumerate(rr):
            for j,c in r.items():
                add(equations.setdefault((i,j),{}),k,c)
    rref = echelon(equations.values())
    out = []
    for f in range(len(rows)):
        if f in rref:
            continue
        v = {f:Q(1)}
        for j in sorted(rref,reverse=True):
            add(v,j,-sum(c*v.get(k,0) for k,c in rref[j].items() if k!=j))
        assert all(sum(c*v.get(j,0) for j,c in r.items())==0 for r in equations.values())
        out.append(v)
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','basis','output'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    g=Global(json.loads(a.fixture.read_text()))
    j=json.loads(a.basis.read_text())
    assert j['tau']==0 and j['fixture_sha256']==sha(a.fixture)
    final=echelon([{k:Q(v,d) for k,v,d in row} for row in j['rows']])
    closure=echelon(g.closure(0))
    assert len(final)==220 and len(closure)==165
    assert all(not reduce_row(row,final) for row in closure.values())
    M=candidates(g)
    names=list(M)
    hits=[]
    out_rows=[]
    for v in combinations_in_span(M,final):
        Y=[]
        for i in range(55):
            y={}
            for k,c in v.items():
                axpy(y,M[names[k]][i],c)
            assert not reduce_row(y,final)
            Y.append(reduce_row(y,closure))
        z=echelon(Y)
        if z:
            hits.append(dict(combination={names[k]:str(c) for k,c in v.items()},rank_mod_closure=len(z)))
            out_rows.extend(Y)
    symmetric=primitive_symmetric(g)
    symmetric_in_span=all(not reduce_row(y,final) for y in symmetric)
    pure_sym_rank=len(echelon([reduce_row(y,closure) for y in symmetric]))
    if symmetric_in_span:
        out_rows.extend(reduce_row(y,closure) for y in symmetric)
    extra=len(echelon(out_rows))
    out=dict(schema='11d-global-descendant-second-prolongation-covariant-identification-v1',
             fixture_sha256=sha(a.fixture),basis_sha256=sha(a.basis),
             exact_second_rank=len(final),exact_closure_rank=len(closure),
             additional_covariant_rank=extra,recovered_full_row_space=(extra+len(closure)==len(final)),
             two_form_covariant_maps=hits, gamma_traceless_symmetric_rows_in_span=symmetric_in_span,
             gamma_traceless_symmetric_rank_mod_closure=pure_sym_rank)
    a.output.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print(json.dumps(out),flush=True)


if __name__=='__main__':
    main()
