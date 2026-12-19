#!/usr/bin/env python3
"""Exact joint null sections for A3 and the physical Rarita quotient, when present."""
import argparse
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path

from solve_descendant_prolongations import add, axpy, shifts
from solve_trace_compensated_null_section import equations, literal_a3, shift, solve, verify


def clifford(bank, values, wedge):
    result={}
    for (m,s),v in values.items():
        for a in range(11):
            bit=1<<a
            if bool(m&bit)==wedge:
                continue
            t,g=bank[a][s]
            sign=(-1)**((m&(bit-1)).bit_count())
            if wedge and a==0:
                sign=-sign
            add(result,(m^bit,t),sign*g*v)
    return result


def twovalues(pair, s):
    return {((1<<pair[0])|(1<<pair[1]),s):1}


def j_raw(data,pairs,delta):
    # On the trace-free source, 275 Z=(308 I -12 W T) U.
    # The literal one-form inverse on -p wedge Z is
    # (15 I-WT) T^2(p wedge Z)/540. Return 540*275 times
    # its projection to the ordinary null Rarita gauge quotient.
    gamma=data["gamma_columns"]
    J={}
    for kappa in range(32):
        out=[{} for _ in range(10)]
        for i,pair in enumerate(pairs):
            s=kappa^shift(pair,delta)
            u=twovalues(pair,s)
            z={k:308*v for k,v in u.items()}
            axpy(z,clifford(gamma,clifford(gamma,u,False),True),-12)
            q={}
            for (m,spin),v in z.items():
                for a in (0,1):
                    bit=1<<a
                    if not (m&bit):
                        add(q,(m|bit,spin),(-1)**((m&(bit-1)).bit_count())*v)
            t2=clifford(gamma,clifford(gamma,q,False),False)
            x={k:15*v for k,v in t2.items()}
            axpy(x,clifford(gamma,clifford(gamma,t2,False),True),-1)
            for (m,t),v in x.items():
                a=m.bit_length()-1
                assert m==1<<a
                if a==0:
                    a=1
                    v=-v
                assert t^delta[a]==kappa^delta[0]
                add(out[a-1],i,v)
        J[kappa]=out
    return J


def checked_a(data,J,target):
    # Keep the entire A potential literal rather than only its p quotient.
    # Otherwise a p-exact A could re-enter the physical psi through P_psi D A.
    rows,tau,active,pairs,delta=equations(data,target,quotient=False)
    for i,d in enumerate(active):
        for a,j in enumerate(J[tau^d],1):
            rows.append((["J",d,a],{55*i+k:v for k,v in j.items()},0))
    sol,obstruction=solve(rows)
    verify(rows,sol,obstruction)
    terms=[]
    if sol is not None:
        for j,c in sorted(sol.items()):
            d=active[j//55]
            pair=pairs[j%55]
            value=-16*c
            terms.append([d,list(pair),tau^d^shift(pair,delta),value.numerator,value.denominator])
    return {"A3":list(target),"right_section_in_kernel_J":sol is not None,
            "rows":len(rows),"terms":terms,
            "inconsistency_witness":[[i,rows[i][0],v.numerator,v.denominator]
                                     for i,v in sorted((obstruction or {}).items())]}


def checked_psi(data,J,phys,descendant):
    M,forms,pairs,delta,_,active=literal_a3(data,quotient=False)
    _,_,_,bx=shifts(descendant)
    checks=[]
    for tau,sector in zip(phys["second_sectors"],phys["second"]):
        t=tau^bx
        kappa=t^delta[0]
        rows=[]
        trace={}
        for i,p in enumerate(pairs):
            s=kappa^shift(p,delta)
            k,v=data["T2_twoform_columns"][i*32+s]
            assert k==kappa
            add(trace,i,v)
        rows.append((["trace"],trace,0))
        for f in forms:
            d=kappa^shift(f,delta)
            if d in active and M[f][d]:
                rows.append((["A",d,list(f)],M[f][d],0))
        basis={}
        for i,m in enumerate(sector["psi_kernel_coordinate_maps"]):
            for label,n,d in m:
                add(basis.setdefault(label,{}),i,Q(n,d))
        # Every basis vector is one of the independently checked null
        # physical Rarita vectors in the p0=1 quotient.
        for label,vec in sorted(basis.items()):
            assert vec
            problem=rows+[(["J",i+1],row,vec.get(i,0)) for i,row in enumerate(J[kappa])]
            sol,obstruction=solve(problem)
            verify(problem,sol,obstruction)
            terms=[]
            for j,c in sorted((sol or {}).items()):
                p=pairs[j]
                value=c*540*275
                terms.append([list(p),kappa^shift(p,delta),value.numerator,value.denominator])
            checks.append({"psi_tau":tau,"physical_basis_label":label,
                           "algebraic_section_preserving_A3":sol is not None,
                           "rows":len(problem),"terms":terms,
                           "inconsistency_witness":[[i,problem[i][0],v.numerator,v.denominator]
                                                   for i,v in sorted((obstruction or {}).items())]})
    return checks


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("fixture","descendant_fixture","physical_maps","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    read=lambda p:json.loads(p.read_bytes())
    data=read(a.fixture)
    _,_,pairs,delta,_,_=literal_a3(data)
    J=j_raw(data,pairs,delta)
    forms=[checked_a(data,J,target) for target in [(2,3,4),(1,2,3)]]
    print("A / kernel J",[(r["A3"],r["right_section_in_kernel_J"],r["rows"]) for r in forms],flush=True)
    fermions=checked_psi(data,J,read(a.physical_maps),read(a.descendant_fixture))
    results={"schema":"11d-trace-compensated-null-joint-section-v1",
             "A3_kept_literal_not_only_modulo_p":True,
             "input_sha256":{k:hashlib.sha256(p.read_bytes()).hexdigest()
                              for k,p in (("PBW",a.fixture),("descendant",a.descendant_fixture),
                                          ("physical",a.physical_maps))},
             "A3":forms,"psi":fermions,
             "physical_psi_section_count":sum(r["algebraic_section_preserving_A3"] for r in fermions),
             "physical_psi_requested":len(fermions)}
    print("psi",results["physical_psi_section_count"],"of",len(fermions),flush=True)
    a.output.write_text(json.dumps(results,indent=2)+"\n")


if __name__=="__main__":
    main()
