#!/usr/bin/env python3
"""Exact one-D right sections of the emitted A3 map in the reduced null Clifford algebra."""
import argparse
from fractions import Fraction as Q
import hashlib
from itertools import combinations
import json
from pathlib import Path

from solve_descendant_prolongations import add, axpy


def xor_shift(gamma):
    delta=[table[0][0] for table in gamma]
    assert all(row==s^delta[a] for a,table in enumerate(gamma) for s,(row,_) in enumerate(table))
    return delta


def shift(label, delta):
    result=0
    for a in label:
        result ^= delta[a]
    return result


def literal_a3(data, quotient=True):
    gamma=data["gamma_columns"]
    delta=xor_shift(gamma)
    original=list(combinations(range(11),3))
    forms=list(combinations(range(1 if quotient else 0,11),3))
    pairs=list(combinations(range(11),2))
    pair_index={p:i for i,p in enumerate(pairs)}
    b=data["D_bracket_imaginary_coefficients"]
    assert all(b[i][j]==0 for i in range(32) for j in range(32) if i!=j)
    active=[a for a in range(32) if b[a][a]]
    assert len(active)==16 and all(abs(b[a][a])==2 for a in active)
    assert delta[0]==delta[1]
    M={f:{d:{} for d in active} for f in forms}
    for f in original:
        if quotient and 0 in f and 1 in f:
            continue
        out=(1,*f[1:]) if quotient and 0 in f else f
        normalization=-1 if quotient and 0 in f else 1
        for j,a in enumerate(f):
            i=pair_index[f[:j]+f[j+1:]]
            for d in active:
                s=d^delta[a]
                assert d==gamma[a][s][0]
                g=gamma[a][s][1]
                lorentz=-1 if a==0 else 1
                sign=(-1)**j
                add(M[out][d],i,-normalization*sign*lorentz*g)
    return M,forms,pairs,delta,b,active


def equations(data, target, quotient=True):
    M,forms,pairs,delta,B,active=literal_a3(data,quotient)
    tau=shift(target,delta)
    base={d:i*55 for i,d in enumerate(active)}
    rows=[]
    for d in active:
        trace={}
        for i,bc in enumerate(pairs):
            s=tau^d^shift(bc,delta)
            k,v=data["T2_twoform_columns"][i*32+s]
            assert k==tau^d
            add(trace,base[d]+i,v)
        rows.append((["trace",d],trace,0))
    for f in forms:
        sigma=shift(f,delta)
        if sigma==tau:
            out={}
            for d in active:
                for i,g in M[f][d].items():
                    add(out,base[d]+i,g*(B[d][d]//2))
            rows.append((["scalar",list(f)],out,int(f==target)))
        for e,d in combinations(active,2):
            if d^e^sigma!=tau:
                continue
            row={}
            for i,g in M[f][d].items():
                add(row,base[e]+i,g)
            for i,g in M[f][e].items():
                add(row,base[d]+i,-g)
            rows.append((["wedge",list(f),d,e],row,0))
    return rows,tau,active,pairs,delta


def solve(rows):
    echelon={}
    for i,(label,a,value) in enumerate(rows):
        q={j:Q(x) for j,x in a.items()}
        rhs=Q(value)
        left={i:Q(1)}
        while q:
            j=min(q)
            if j not in echelon:
                s=1/q[j]
                echelon[j]=({k:x*s for k,x in q.items()},rhs*s,
                            {k:x*s for k,x in left.items()})
                break
            old,y,weights=echelon[j]
            c=-q[j]
            axpy(q,old,c)
            rhs+=c*y
            axpy(left,weights,c)
        else:
            if rhs:
                return None,{i:v/rhs for i,v in left.items()}
    r={}
    for j,(row,y,_) in sorted(echelon.items(),reverse=True):
        add(r,j,y-sum(x*r.get(k,0) for k,x in row.items() if k!=j))
    return r,None


def verify(rows, solution, witness):
    if solution is not None:
        assert all(sum(x*solution.get(i,0) for i,x in row.items())==rhs
                   for _,row,rhs in rows)
    else:
        lhs,rhs={},Q(0)
        for j,c in witness.items():
            _,terms,val=rows[j]
            axpy(lhs,terms,c)
            rhs+=c*val
        assert not lhs and rhs==1


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("fixture",type=Path)
    p.add_argument("receipt",type=Path)
    a=p.parse_args()
    raw=a.fixture.read_bytes()
    data=json.loads(raw)
    results=[]
    for target in [(2,3,4),(1,2,3)]:
        rows,tau,active,pairs,delta=equations(data,target)
        section,obstruction=solve(rows)
        verify(rows,section,obstruction)
        terms=[]
        for j,v in sorted((section or {}).items()):
            d=active[j//55]
            i=j%55
            # Restores the i/16 normalization of A and D_d^2=i B_dd/2.
            coeff=-16*v
            terms.append([d,list(pairs[i]),tau^d^shift(pairs[i],delta),coeff.numerator,coeff.denominator])
        result={"target_A3_quotient_component":list(target),"rational_one_D_section":section is not None,
                "checked_rows":len(rows),"raw_unknowns":len(active)*55,
                "fixture_xor_sector":tau,"section_terms":terms,
                "inconsistency_witness":[[j,rows[j][0],x.numerator,x.denominator]
                                        for j,x in sorted((obstruction or {}).items())]}
        print(json.dumps({k:v for k,v in result.items() if k not in ("section_terms","inconsistency_witness")}),flush=True)
        results.append(result)
    a.receipt.write_text(json.dumps({
        "schema":"11d-trace-compensated-null-clifford-A3-section-v1",
        "source_fixture_sha256":hashlib.sha256(raw).hexdigest(),
        "scope":"D radical acts as zero at the reference nonzero null momentum; A potential recognized modulo p wedge gauge.",
        "targets":results,
    },indent=2)+"\n")


if __name__=="__main__":
    main()
