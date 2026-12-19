#!/usr/bin/env python3
"""Rational one-D sections of the typed metric in the reduced null Clifford algebra."""
import argparse
from fractions import Fraction as Q
import hashlib
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

from solve_descendant_prolongations import add
from solve_trace_compensated_null_section import xor_shift,shift,solve,verify, literal_a3


def equations(fixture, data, target, quotient):
    _,_,_,delta,B,active=literal_a3(fixture)
    raw=[tuple(x) for x in data["h_component_labels"]]
    labels=list(combinations_with_replacement(range(1 if quotient else 0,11),2))
    assert len(data["typed_H_columns"])==320
    phase=set()
    for column in data["typed_H_columns"]:
        for _,_,(rn,rd,im,id) in column:
            if rn:
                phase.add(0)
            if im:
                phase.add(1)
    assert len(phase)==1
    phase=phase.pop()
    m={f:{d:{} for d in active} for f in labels}
    kappa=[]
    for col,terms in enumerate(data["typed_H_columns"]):
        typ={d^shift(raw[row],delta) for d,row,_ in terms}
        assert len(typ)==1
        kappa.append(typ.pop())
        for d,row,(rn,rd,im,id) in terms:
            if d not in active:
                continue
            f=raw[row]
            value=Q(im,id) if phase else Q(rn,rd)
            if quotient:
                reformed=tuple(sorted(1 if a==0 else a for a in f))
                if f[0]!=f[1] and reformed[0]==reformed[1]:
                    value*=2
                value*=(-1)**f.count(0)
            else:
                reformed=f
            assert d^shift(reformed,delta)==kappa[-1]
            add(m[reformed][d],col,value)
    tau=shift(target,delta)
    variables=[(d,t) for d in active for t,k in enumerate(kappa) if k==tau^d]
    index={x:i for i,x in enumerate(variables)}
    rows=[]
    for f in labels:
        twist=shift(f,delta)
        if twist==tau:
            r={}
            for d in active:
                for j,c in m[f][d].items():
                    add(r,index[d,j],c*(B[d][d]//2))
            rows.append((["scalar",list(f)],r,int(f==target)))
        for e,d in combinations(active,2):
            if e^d^twist != tau:
                continue
            r={}
            for j,c in m[f][d].items():
                add(r,index[e,j],c)
            for j,c in m[f][e].items():
                add(r,index[d,j],-c)
            rows.append((["wedge",list(f),d,e],r,0))
    return rows,variables,phase,tau


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("clifford_fixture","metric_fixture","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    read=lambda p:json.loads(p.read_bytes())
    f,d=read(a.clifford_fixture),read(a.metric_fixture)
    cases=[]
    for quotient in [False,True]:
        rows,var,phase,tau=equations(f,d,(2,3),quotient)
        section,witness=solve(rows)
        verify(rows,section,witness)
        # h = i^phase M D(H), and D_d^2 adds a further i.
        terms=[]
        for j,x in sorted((section or {}).items()):
            g,h=var[j]
            terms.append([g,h,-x.numerator,x.denominator,1-phase])
        v={"metric_component":[2,3],"quotient":quotient,
           "rational_one_D_section":section is not None,"rows":len(rows),
           "unknowns":len(var),"target_sector":tau,"H_terms":terms,
           "scale_used":False,
           "obstruction":[[j,rows[j][0],x.numerator,x.denominator]
                          for j,x in sorted((witness or {}).items())]}
        print({k:x for k,x in v.items() if k not in ("H_terms","obstruction")},flush=True)
        cases.append(v)
    a.output.write_text(json.dumps({
        "schema":"11d-typed-metric-reduced-null-Clifford-section-v1",
        "clifford_fixture_sha256":hashlib.sha256(a.clifford_fixture.read_bytes()).hexdigest(),
        "metric_fixture_sha256":hashlib.sha256(a.metric_fixture.read_bytes()).hexdigest(),
        "cases":cases},indent=2)+"\n")


if __name__=="__main__":
    main()
