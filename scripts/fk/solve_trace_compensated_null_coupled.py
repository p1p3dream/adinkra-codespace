#!/usr/bin/env python3
"""Keep DA in the Rarita output when lifting reduced null superfields."""
import argparse
from fractions import Fraction as Q
import hashlib
from itertools import combinations
import json
from pathlib import Path

from solve_descendant_prolongations import add,axpy,shifts
from solve_trace_compensated_null_section import equations,literal_a3,shift,solve,verify
from solve_trace_compensated_null_joint import clifford,j_raw


def quotient_one(values):
    result={}
    for (m,s),v in values.items():
        a=m.bit_length()-1
        assert m==1<<a
        if not a:
            a=1
            v=-v
        add(result,(a,s),v)
    return result


def raw_trace_rows(data, f, derivative):
    a,v=data["C_inverse_columns"][derivative]
    df={(sum(1<<i for i in f),a):v}
    gamma=data["gamma_columns"]
    t2=clifford(gamma,clifford(gamma,df,False),False)
    wtt2=clifford(gamma,clifford(gamma,t2,False),True)
    return t2,wtt2


def actual_physical_a3_section(data,J):
    target=(2,3,4)
    rows,tau,active,pairs,delta=equations(data,target,quotient=False)
    for i,d in enumerate(active):
        t2,wtt2=raw_trace_rows(data,target,d)
        # On a transverse gamma-traceless on-shell psi,
        # T9^2 W9^2=84. The desired psi readout is -T9^2 DA/21.
        difference={k:Q(-5,252)*v for k,v in t2.items()}
        axpy(difference,wtt2,Q(-1,540))
        difference=quotient_one(difference)
        shift_s=tau^d^delta[0]
        assert all(s^delta[a]==shift_s for a,s in difference)
        for a,j in enumerate(J[tau^d],1):
            # Actual source = -16 N in the section equations.
            rhs=Q(-540*275,16)*difference.get((a,shift_s^delta[a]),0)
            rows.append((["J_corrected",d,a],{55*i+k:v for k,v in j.items()},rhs))
    sol,obstruction=solve(rows)
    verify(rows,sol,obstruction)
    terms=[]
    for j,c in sorted((sol or {}).items()):
        d=active[j//55]
        pair=pairs[j%55]
        z=-16*c
        terms.append([d,list(pair),tau^d^shift(pair,delta),z.numerator,z.denominator])
    return {"target_A3":list(target),"coupled_section":sol is not None,"rows":len(rows),
            "terms":terms,"obstruction":[[i,rows[i][0],v.numerator,v.denominator]
                                                  for i,v in sorted((obstruction or {}).items())]}


def actual_psi_sections(data,J,phys,descendant):
    M,forms,pairs,delta,B,active=literal_a3(data,quotient=False)
    A,part_forms,_,_,_,_=literal_a3(data,quotient=True)
    _,_,_,bx=shifts(descendant)
    Cxor=data["C_inverse_columns"][0][0]
    assert all(s==a^Cxor for a,(s,_) in enumerate(data["C_inverse_columns"]))
    assert Cxor==delta[0]
    E={}
    for f in forms:
        for d in active:
            t2,wtt2=raw_trace_rows(data,f,d)
            r={k:15*x for k,x in t2.items()}
            axpy(r,wtt2,-1)
            E[f,d]=quotient_one(r)
    results=[]
    for tau,sector in zip(phys["second_sectors"],phys["second"]):
        basis={}
        for i,vec in enumerate(sector["psi_kernel_coordinate_maps"]):
            for label,n,d in vec:
                add(basis.setdefault(label,{}),i,Q(n,d))
        if not basis:
            continue
        t=tau^bx
        kappa=t^delta[0]
        rows=[]
        trace={}
        for i,pair in enumerate(pairs):
            k,v=data["T2_twoform_columns"][i*32+(kappa^shift(pair,delta))]
            assert k==kappa
            add(trace,i,v)
        rows.append((["trace"],trace,0))
        for f in part_forms:
            d=kappa^shift(f,delta)
            if d in active and A[f][d]:
                rows.append((["A_mod_p",list(f),d],A[f][d],0))
        for e,d in combinations(active,2):
            wedge=[{} for _ in range(10)]
            for f in forms:
                fshift=shift(f,delta)
                if kappa==e^fshift:
                    for (a,s),v in E[f,d].items():
                        assert s^delta[a]==fshift^d^Cxor
                        axpy(wedge[a-1],M[f][e],v)
                if kappa==d^fshift:
                    for (a,s),v in E[f,e].items():
                        assert s^delta[a]==fshift^e^Cxor
                        axpy(wedge[a-1],M[f][d],-v)
            for i,row in enumerate(wedge):
                if row:
                    rows.append((["psi_D2",d,e,i+1],row,0))
        # Units are 540*16*275 times the total algebraic psi.
        scalar=[{j:16*x for j,x in row.items()} for row in J[kappa]]
        for f in forms:
            d=kappa^shift(f,delta)
            if d in active:
                for (a,s),v in E[f,d].items():
                    axpy(scalar[a-1],M[f][d],275*(B[d][d]//2)*v)
        for label,vec in basis.items():
            problem=rows+[(["psi_const",i+1],row,vec.get(i,0))
                           for i,row in enumerate(scalar)]
            sol,obstruction=solve(problem)
            verify(problem,sol,obstruction)
            terms=[]
            for j,v in sorted((sol or {}).items()):
                p=pairs[j]
                x=540*16*275*v
                terms.append([list(p),kappa^shift(p,delta),x.numerator,x.denominator])
            results.append({"psi_tau":tau,"basis_label":label,"algebraic_section":sol is not None,
                            "rows":len(problem),"terms":terms,
                            "obstruction":[[i,problem[i][0],x.numerator,x.denominator]
                                           for i,x in sorted((obstruction or {}).items())]})
    return results


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("fixture","descendant","physical_maps","out"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    read=lambda p:json.loads(p.read_bytes())
    data=read(a.fixture)
    _,_,pairs,delta,_,_=literal_a3(data)
    J=j_raw(data,pairs,delta)
    h=actual_physical_a3_section(data,J)
    print("paired physical A3 scene:",h["coupled_section"],"out of",h["rows"],"exact rows",flush=True)
    psi=actual_psi_sections(data,J,read(a.physical_maps),read(a.descendant))
    n=sum(x["algebraic_section"] for x in psi)
    print("literal total-psi algebraic sections:",n,"of",len(psi),flush=True)
    a.out.write_text(json.dumps({
        "schema":"11d-trace-compensated-reduced-Clifford-coupled-null-v1",
        "input_sha256":{k:hashlib.sha256(p.read_bytes()).hexdigest() for k,p in
            (("PBW",a.fixture),("descendant",a.descendant),("physical_maps",a.physical_maps))},
        "A":h,"psi":psi,"physical_psi_algebraic_section_count":n,
        "scope":"A route matches the Spin9 transverse on-shell partner readout; algebraic psi route keeps literal DA and only quotients the A gauge.",
    },indent=2)+"\n")


if __name__=="__main__":
    main()
