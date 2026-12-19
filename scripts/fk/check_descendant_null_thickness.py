#!/usr/bin/env python3
"""Check the null Smith multiplicity of the unchanged four-form descendant."""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from solve_descendant_prolongations import first_equations, residue, shifts
from verify_descendant_prolongation_certificate import sha


def require(ok, why):
    if not ok:
        raise ValueError(why)


def matrix(rows, n, p):
    out = np.zeros((len(rows),n), np.int64)
    for i,r in enumerate(rows):
        for j,x in r.items():
            out[i,j]=residue(x,p)
    return out


def dot(a,b,p):
    # Use chunks of four products, all < 2^60, before reducing.
    require(a.shape[1] == b.shape[0], "matrix product shape")
    out=np.zeros((a.shape[0],b.shape[1]),np.int64)
    for i in range(0,a.shape[1],4):
        out=(out+a[:,i:i+4]@b[i:i+4])%p
    return out


def solve(a,b,p):
    a,b=a.copy(),b.copy()
    n=len(a)
    require(a.shape==(n,n) and b.shape[0]==n,"pivot block shape")
    det=1
    for i in range(n):
        good=np.flatnonzero(a[i:,i])
        require(len(good)>0,"reference minor became singular")
        j=i+int(good[0])
        if j!=i:
            a[[i,j]]=a[[j,i]]
            b[[i,j]]=b[[j,i]]
            det=-det
        x=int(a[i,i])
        det=det*x%p
        inv=pow(x,-1,p)
        a[i,i:]=(a[i,i:]*inv)%p
        b[i]=(b[i]*inv)%p
        f=a[i+1:,i].copy()
        a[i+1:,i:]=(a[i+1:,i:]-f[:,None]*a[i,i:])%p
        b[i+1:]=(b[i+1:]-f[:,None]*b[i])%p
    for i in reversed(range(n)):
        b[:i]=(b[:i]-a[:i,i,None]*b[i])%p
    return b,det


def selected_minor(a,p):
    working=a.copy()
    order=np.arange(len(a))
    for i in range(a.shape[1]):
        good=np.flatnonzero(working[i:,i])
        if not len(good):
            return None
        j=i+int(good[0])
        working[[i,j]]=working[[j,i]]
        order[[i,j]]=order[[j,i]]
        coeff=working[i+1:,i]*pow(int(working[i,i]),-1,p)%p
        working[i+1:,i:]=(working[i+1:,i:]-coeff[:,None]*working[i,i:])%p
    rows=order[:a.shape[1]].tolist()
    vals=a[rows]
    _,d=solve(vals,np.zeros((len(rows),0),np.int64),p)
    return {"rows":rows,"original_entries":vals.tolist(),"det_mod_p":d}


def verify_interpolation(at_zero,at_one,plane=None):
    for k in ("gamma_xor","vectors","forms"):
        require(at_zero[k]==at_one[k],"changed chart basis")
    # Along p=e0+t e1, replacing e0 by -t e1 affects only rows
    # containing e1 in the target three-form. W^2 uses e0 at most once.
    # See the direct gamma-word verification in the proof.
    for mask,u,v in zip(at_zero["forms"],at_zero["w2"],at_one["w2"]):
        if not mask&2:
            require(u==v,"nonlinear quotient chart assumption failed")
    require(shifts(at_zero)[-1]==shifts(at_one)[-1],"changed XOR diagonal")
    if plane is not None:
        require(plane["weights_checked"]==[0,1,2] and plane["reference_plane_degree_bound"]==1,
                "wrong literal plane fixture")
        at_two=plane["at_two"]
        require(all(at_two[k]==at_one[k] for k in ("gamma_xor","vectors","forms")),
                "changed third anchor basis")
        for u,v,w in zip(at_zero["w2"],at_one["w2"],at_two["w2"],strict=True):
            for a,b,c in zip(u,v,w,strict=True):
                d,e,f=map(dict,(a,b,c))
                require(all(d.get(k,0)+f.get(k,0)==2*e.get(k,0) for k in d.keys()|e.keys()|f.keys()),
                        "mismatch with independently emitted third Clifford anchor")
        B=[np.array(x["translation_i_coefficient"],np.int64) for x in (at_zero,at_one,at_two)]
        require(np.array_equal(B[0]+B[2],2*B[1]),
                "mismatch with independently emitted third PBW anchor")


def first_blocks(at_zero,at_one,first,p):
    blocks=[]
    for sector,rec in enumerate(first):
        af,r0=first_equations(at_one,sector)
        af0,rt=first_equations(at_zero,sector)
        require(af==af0==rec["A3"] and af==rec["A3_free"],"first chart is not value-surjective")
        n=320+len(af)
        F0=matrix(r0,n,p)
        F1=(F0-matrix(rt,n,p))%p
        minor=rec["pivot_minor"]
        ir,ic=minor["rows"],minor["columns"]
        free=rec["free_D_psi_columns"]+list(range(320,n))
        require(sorted(ic+free)==list(range(n)),"invalid first pivot complement")
        rank=len(ic)
        f=F0[np.ix_(ir,ic)]
        K0=np.zeros((n,len(free)),np.int64)
        K1=np.zeros_like(K0)
        K0[free]=np.eye(len(free),dtype=np.int64)
        K0[ic],det=solve(f,-F0[np.ix_(ir,free)]%p,p)
        require(det==minor["determinant"],"first pivot determinant changed")
        D=dot(F1,K0,p)
        K1[ic],_=solve(f,-D[ir]%p,p)
        require(not dot(F0,K0,p).any(),"first base residual")
        require(not ((dot(F0,K1,p)+D)%p).any(),"first transverse residual")
        nv=len(free)-len(af)
        blocks.append({"af":af,"nv":nv,"w0":K0[:320],"w1":K1[:320],
                       "rows":len(r0),"rank":rank})
    return blocks


def M_plane(at_zero,at_one,p):
    values=[]
    for row in range(120):
        out=[]
        for d in range(32):
            z=dict(at_zero["w2"][row][d])
            a=dict(at_one["w2"][row][d])
            out.append([(k,a.get(k,0)%p,(a.get(k,0)-z.get(k,0))%p)
                        for k in set(a)|set(z)])
        values.append(out)
    return values


def second_rows(at_zero,at_one,blocks,M,tau,p):
    vectors,_,B0,bx=shifts(at_one)
    _,_,Bt,_=shifts(at_zero)
    cuts=np.cumsum([0]+[blocks[tau^a]["nv"] for a in range(32)])
    nv=int(cuts[-1])
    D0=np.zeros((5280,nv+10),np.int64)
    D1=np.zeros_like(D0)
    i=0
    for a in range(32):
        for b in range(a,32):
            for mu in range(10):
                for d,e in ((a,b),(b,a)):
                    block=blocks[tau^d]
                    j=mu*32+e
                    w0,w1=block["w0"][j],block["w1"][j]
                    n=block["nv"]
                    D0[i,cuts[d]:cuts[d+1]]+=w0[:n]
                    D1[i,cuts[d]:cuts[d+1]]+=w1[:n]
                    for r,val in enumerate(block["af"],n):
                        for k,x,y in M[val][d]:
                            nu,s=divmod(k,32)
                            require(s^vectors[nu]==tau^bx,"broken XOR sector")
                            D0[i,nv+nu]=(D0[i,nv+nu]+int(w0[r])*x)%p
                            D1[i,nv+nu]=(D1[i,nv+nu]+int(w1[r])*x+int(w0[r])*y)%p
                D0[i,nv+mu]-=B0[a][b]
                D1[i,nv+mu]-=B0[a][b]-Bt[a][b]
                i+=1
    require(i==5280,"incomplete second row order")
    return D0%p,D1%p,nv


def certify(at_zero,at_one,evidence,p,plane):
    require(p<1<<30 and p%4==3,"unexpected residue field")
    verify_interpolation(at_zero,at_one,plane)
    require(evidence["second_sectors"]==list(range(32)),"missing sectors")
    blocks=first_blocks(at_zero,at_one,evidence["first"],p)
    M=M_plane(at_zero,at_one,p)
    result=[]
    for tau,rec in enumerate(evidence["second"]):
        S0,S1,nv=second_rows(at_zero,at_one,blocks,M,tau,p)
        require(rec["rows"]==len(S0) and rec["auxiliary_columns"]==nv,"second shape changed")
        minor=rec["pivot_minor"]
        ir,ic=minor["rows"],minor["columns"]
        free=sorted(set(range(S0.shape[1]))-set(ic))
        require(list(range(nv))==ic[:nv],"nonunit auxiliary direction at reference")
        T=S0[np.ix_(ir,ic)]
        if not free:
            _,d=solve(T,np.zeros((len(ic),0),np.int64),p)
            require(d==minor["determinant"],"unit second minor mismatch")
            result.append({"sector":tau,"unit_factors":len(ic),"linear_factors":0})
            continue
        K0=np.zeros((S0.shape[1],len(free)),np.int64)
        K1=np.zeros_like(K0)
        K0[free]=np.eye(len(free),dtype=np.int64)
        K0[ic],d=solve(T,-S0[np.ix_(ir,free)]%p,p)
        require(d==minor["determinant"] and not dot(S0,K0,p).any(),"null pivot replay failed")
        lower=dot(S1,K0,p)
        K1[ic],_=solve(T,-lower[ir]%p,p)
        residual=(dot(S0,K1,p)+lower)%p
        require(not residual[ir].any(),"incomplete transverse quotient")
        witness=selected_minor(residual,p)
        require(witness is not None,f"possible higher Smith factor in sector {tau}")
        result.append({"sector":tau,"unit_factors":len(ic),"linear_factors":len(free),
                       "free_psi_coordinates":[x-nv for x in free],"transverse_minor":witness})
        print("transverse",tau,len(free),witness["det_mod_p"],flush=True)
    return {
        "schema":"11d-unchanged-descendant-null-smith-thickness-v1",
        "slice":"p=e0+t e1 near t=1",
        "prime":p,"first_base_and_transverse_rows":sum(x["rows"] for x in blocks),
        "second_rows":32*5280,"all_second_auxiliary_pivots_units":True,
        "total_second_unit_factors":sum(x["unit_factors"] for x in result),
        "total_second_linear_factors":sum(x["linear_factors"] for x in result),
        "upper_bound_on_Smith_valuation":1,
        "scope":"Necessary unchanged descendant, over the local momentum ring. No action or source gauge kernel claimed.",
        "sectors":result,
    }


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("timelike_fixture","null_fixture","null_maps","output"):
        p.add_argument(name,type=Path)
    p.add_argument("--plane",type=Path)
    a=p.parse_args()
    paths=[a.timelike_fixture,a.null_fixture,a.null_maps]
    t,n,m=(json.loads(f.read_bytes()) for f in paths)
    require(m["fixture_sha256"]==sha(a.null_fixture),"null maps fixture mismatch")
    pp=m["first"][0]["pivot_minor"]["prime"]
    require(all(x["pivot_minor"]["prime"]==pp for x in m["first"]+m["second"]),
            "prime disagreement")
    plane=json.loads(a.plane.read_bytes()) if a.plane else None
    out=certify(t,n,m,pp,plane)
    if a.plane:
        paths.append(a.plane)
        out["third_PBW_and_Clifford_anchor_checked"]=True
    out["sha256"]={f.name:sha(f) for f in paths}
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps({k:v for k,v in out.items() if k!="sectors"}))


if __name__=="__main__":
    main()
