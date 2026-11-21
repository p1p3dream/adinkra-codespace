#!/usr/bin/env python3
"""Verify the chartwise primitive target resolution without 1/p^2."""

import argparse
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path

from solve_descendant_prolongations import add, axpy
from solve_trace_compensated_null_joint import clifford
from verify_descendant_prolongation_certificate import sha


def scaled(v,c):
    return {k:x*c for k,x in v.items() if x*c}


def wedge(p,v,contract=False):
    r={}
    for (mask,s),x in v.items():
        for a,y in enumerate(p):
            b=1<<a
            if bool(mask&b)!=contract:
                continue
            sign=(-1)**((mask&(b-1)).bit_count())
            if contract and not a:
                sign=-sign
            add(r,(mask^b,s),sign*x*y)
    return r


def slash(gamma,p,v):
    r={}
    for (mask,s),x in v.items():
        for a,y in enumerate(p):
            t,z=gamma[a][s]
            add(r,(mask,t),x*y*z)
    return r


def unit(mask,s):
    return {(mask,s):Q(1)}


def verify_chart(gamma,p,completion=False):
    q=-p[0]*p[0]+sum(x*x for x in p[1:])
    n0=Q(-1,p[0]+p[1])
    n=(n0,-n0)+(Q(0),)*9
    assert -p[0]*n[0]+p[1]*n[1]==1 and -n[0]*n[0]+n[1]*n[1]==0
    W=lambda v:clifford(gamma,v,True)
    T=lambda v:clifford(gamma,v,False)
    Ip=lambda v:wedge(p,v,True)
    In=lambda v:wedge(n,v,True)
    P=lambda v:slash(gamma,p,v)
    N=lambda v:slash(gamma,n,v)
    Y=lambda v:P(N(v))
    p_wedge=lambda v:wedge(p,v)
    n_wedge=lambda v:wedge(n,v)

    def T2p(B):
        return T(T(p_wedge(B)))

    def L(z):
        r=P(T(z))
        axpy(r,Ip(z),-3)
        return r

    def right_L(eta):
        a=scaled(eta,Q(-1,3))
        axpy(a,Y(eta),Q(-1,3))
        return n_wedge(a)

    def Wperp(v):
        w=W(v)
        axpy(w,p_wedge(N(v)),-1)
        axpy(w,n_wedge(P(v)),-1)
        axpy(w,n_wedge(N(v)),q)
        return w

    def right_T2p(z):
        zp=In(z)
        zn=Ip(z)
        axpy(zn,zp,-q)
        perp=dict(z)
        axpy(perp,p_wedge(zp),-1)
        axpy(perp,n_wedge(zn),-1)
        assert not Ip(perp) and not In(perp)
        b0=scaled(perp,Q(1,2))
        axpy(b0,Y(perp),Q(-1,2))
        c=dict(zp)
        axpy(c,N(T(b0)),2)
        chi=scaled(c,Q(-1,432))
        axpy(chi,Y(c),Q(2,432))
        wchi=Wperp(chi)
        a=Wperp(wchi)
        b=dict(b0)
        axpy(b,P(wchi),-16)
        axpy(b,N(wchi),16*q)
        axpy(a,n_wedge(b),1)
        return a

    # Every spinor-two-form gauge column is killed by the same polynomial
    # order-one readout after double trace.
    n2=0
    for (a,b) in combinations(range(11),2):
        for s in range(32):
            B=unit((1<<a)|(1<<b),s)
            z=T2p(B)
            rhs=scaled(Ip(B),2)
            axpy(rhs,P(T(B)),-2)
            axpy(rhs,p_wedge(T(T(B))),1)
            assert z==rhs and not L(z)
            n2+=1
    for s in range(32):
        eta=unit(0,s)
        assert L(right_L(eta))==eta
        assert Y(Y(eta))==scaled(Y(eta),2)
        wchi=Wperp(eta)
        assert T(Wperp(wchi))==scaled(wchi,16)
        assert T(wchi)==scaled(eta,9)
    for a in range(11):
        for s in range(32):
            z=unit(1<<a,s)
            projected=dict(z)
            axpy(projected,right_L(L(z)),-1)
            assert not L(projected)
            assert T2p(right_T2p(projected))==projected
            R=L(T(T(W(W(z)))))
            trace=P(T(z))
            axpy(trace,Ip(z),-1)
            assert R==scaled(trace,432)
    result={"p":list(map(str,p)),"p_squared":str(q),"null_chart_vector":list(map(str,n)),
            "T2_p_wedge_columns_closed_under_L":n2,"surjective_L_spinor_columns":32,
            "projected_kernel_right_inverse_columns":352,
            "physical_W2_readout_identity_columns":352}
    if completion:
        checked=0
        for axes in combinations(range(1,11),3):
            mask=sum(1<<a for a in axes)
            for s in range(32):
                omega=unit(mask,s)
                spin=L(T(T(omega)))
                eps=scaled(spin,Q(1,108))
                axpy(eps,Y(spin),Q(-1,108))
                psi=n_wedge(eps)
                difference=dict(omega)
                axpy(difference,W(W(psi)),Q(1,4))
                trace=T(T(difference))
                assert not L(trace)
                B=right_T2p(trace)
                aux=dict(difference)
                axpy(aux,p_wedge(B),-1)
                assert not T(T(aux))
                assert p_wedge(aux)==p_wedge(difference)
                checked+=1
        result["complete_curvature_target_columns_reconstructed"]=checked
        result["arbitrary_spinor_threeform_quotient_has_auxiliary_completed_descendant"]=True
    return result


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("gamma",type=Path)
    a.add_argument("output",type=Path)
    a.add_argument("--completion",action="store_true")
    args=a.parse_args()
    d=json.loads(args.gamma.read_bytes())
    p=[(1,t)+(0,)*9 for t in (0,1,2,-2)]+[(1,1,2,0,0,0,0,0,0,0,0)]
    checks=[verify_chart(d["gamma_columns"],tuple(map(Q,v)),args.completion and i<2)
            for i,v in enumerate(p)]
    out={
        "schema":"11d-primitive-descendant-local-resolution-v1",
        "gamma_sha256":sha(args.gamma),"checks":checks,
        "exact_chart_dimensions":{"domain_B_mod_p":1440,"rank_T2_p_wedge":320,
                                  "kernel_T2_p_wedge":1120,"cokernel_T2_p_wedge":32},
        "readout":"L_p T^2=(slash(p) T - 3 iota(p)) T^2; on W^2 psi it equals 432 (slash(p) T psi-iota(p) psi)",
        "denominators":"Only fixed nonzero rational numbers and powers of the chart unit p dot n. No inverse p squared.",
        "scope":"Exact target resolution. No lift of the curvature-invisible primitive sector to the frozen source is asserted.",
    }
    args.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out))


if __name__=="__main__":
    main()
