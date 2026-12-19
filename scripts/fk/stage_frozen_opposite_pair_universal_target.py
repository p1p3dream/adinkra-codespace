#!/usr/bin/env python3
"""Compute normalized universal target rows from the independent physical null module."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations
import json
from pathlib import Path

import numpy as np

from check_frozen_pair_fourform_canary import field_matmul, residues
from check_frozen_pair_metric_residual import MOM
from evaluate_frozen_null_next_frame_potentials import action
from seal_frozen_universal_pair_kernels import solve
from solve_trace_compensated_null_joint import clifford
from stage_frozen_Maxwell_top_intertwiners import action_basis, gamma_matrices
from verify_frozen_physical_A3_socle_head import paths, physical_fields


P,I,ROOT_I=257,16,4
ROOT_2=next(a for a in range(P) if a*a%P==2)
NF=256
VOL=(1<<32)-1
ACTIVE=(1<<16)-1


def inv(a):
    return a.conj().T / np.sum(np.abs(a)**2,axis=0).round()[:,None]


def replay_rotor(cl, S, V):
    gamma=gamma_matrices(cl)
    J=1j*gamma[0]@gamma[2]
    r=np.eye(32)-J
    t=np.eye(32)+J
    assert np.array_equal(r@t,2*np.eye(32))
    L=np.eye(11,dtype=np.complex128)
    L[0,0]=L[2,2]=0
    L[2,0]=L[0,2]=-1j
    eta=np.diag([-1]+[1]*10)
    assert np.array_equal(L.T@eta@L,eta)
    ref=np.array(cl["reference_momentum"])
    assert np.array_equal(L@ref,MOM)
    assert np.array_equal(r@gamma@t,2*np.einsum("ab,aij->bij",L,gamma))
    C=np.zeros((32,32),dtype=np.complex128)
    for d,(a,s) in enumerate(cl["C_inverse_columns"]):
        C[a,d]=-s
    assert np.array_equal(r.T@C@r,2*C)
    Bref=np.einsum("a,aij->ij",ref,C@gamma)
    assert np.array_equal(Bref,np.asarray(cl["D_bracket_imaginary_coefficients"]))
    assert np.array_equal(Bref,2*np.diag([1]*16+[0]*16))
    B=1j*np.einsum("a,aij->ij",MOM,C@gamma)/2
    B=S.T@B@S
    ref_from_cartan=t@S
    assert not ref_from_cartan[:16,16:].any() and not B[16:].any() and not B[:,16:].any()
    assert np.array_equal(1j*ref_from_cartan[:16,:16].T@ref_from_cartan[:16,:16],2*B[:16,:16])
    U=inv(V)@eta@L
    W=inv(S)@r
    return (residues(U,P,I),residues(W,P,I)*pow(ROOT_2,-1,P)%P,
            residues(ref_from_cartan[:16,:16],P,I)*pow(ROOT_2,-1,P)%P,
            residues(B[:16,:16],P,I))


def field_vector(bundle, labels):
    def reduce(z):
        v,w=map(Fraction,z)
        return (v.numerator*pow(v.denominator,-1,P)+I*w.numerator*pow(w.denominator,-1,P))%P
    return np.array([[reduce(u[k]) if k in u else 0 for u in bundle] for k in labels],dtype=np.int64)


def cubic_exterior(U, lhs, rhs):
    ans=np.zeros((len(lhs),len(rhs)),dtype=np.int64)
    a,b=np.array(lhs),np.array(rhs)
    for s in permutations(range(3)):
        sign=(-1)**sum(s[i]>s[j] for i,j in combinations(range(3),2))
        q=np.prod([U[a[:,j,None],b[None,:,s[j]]] for j in range(3)],axis=0,dtype=np.int64)
        ans=(ans+sign*q)%P
    return ans


def adjoint_trace(B,A):
    # In this Cartan chart each active spinor has just one opposite-weight
    # bracket partner. This gives a sparse dual basis and exact short
    # factorization of every antisymmetrized word.
    assert all(np.count_nonzero(b)==1 for b in B) and np.array_equal(B,B.T)
    partner=np.argmax(B!=0,axis=1)
    assert all(partner[partner[j]]==j and partner[j]!=j for j in range(16))
    dual=np.zeros_like(B)
    for j,n in enumerate(partner):
        dual[n,j]=pow(int(B[j,n]),-1,P)
    assert np.array_equal((dual@B)%P,np.eye(16,dtype=np.int64))
    raw=np.zeros((16,NF,NF),dtype=np.int64)
    for d in range(16):
        loc,re,im=action((d,))
        raw[d,loc,np.arange(NF)]=(re+I*im)*ROOT_I%P
    a=field_matmul(A.T,raw.reshape(16,-1),P)
    d=field_matmul(dual.T,a,P).reshape(16,NF,NF)
    u=tuple((j,int(k)) for j,k in enumerate(partner) if j<k)
    trace_checks=0
    for j,k in u:
        S=(d[j]@d[k]+d[k]@d[j])%P
        assert np.array_equal(S,(2*dual[j,k]%P)*np.eye(NF,dtype=np.int64))
        trace_checks+=1
    def evaluate(mask,v,transpose=False):
        bits=[j for j in range(16) if mask&(1<<j)]
        factors=[tuple(j for j in x if mask&(1<<j)) for x in u]
        seq=[j for col in factors for j in col]
        s=(-1)**(sum(j>k for j,k in combinations(seq,2))+len(bits)*(len(bits)-1)//2)
        assert sorted(seq)==bits
        w=v
        for q in (factors if transpose else reversed(factors)):
            if len(q)==2:
                j,k=q
                left,right=(d[k].T,d[j].T) if transpose else (d[j],d[k])
                w=(left@(right@w%P)-int(dual[j,k])*w)%P
            elif q:
                a=d[q[0]].T if transpose else d[q[0]]
                w=a@w%P
        return (s*w)%P
    return evaluate, trace_checks


def reference_projection_control(cl,h,A,v):
    """Authenticate the Fock transpose against the literal geometric laws."""
    gamma=cl["gamma_columns"]
    pairs=list(combinations_with_replacement(range(2,11),2))
    f3=[sum(1<<a for a in t) for t in combinations(range(11),3)]
    f4=[sum(1<<a for a in t) for t in combinations(range(11),4)]
    addr={m:j for j,m in enumerate(f3)}
    H,F=field_vector(h,pairs),field_vector(A,f3)
    V=field_vector(v,list(range(320)))*(-2*ROOT_I)%P
    T=np.zeros((len(pairs),32,NF),dtype=np.int64)
    for j,(a,b) in enumerate(pairs):
        for x,y in ((a,b),(b,a)):
            for k,(s,z) in enumerate(gamma[x]):
                T[j,s]+=z*V[32*(y-1)+k]
    W=np.zeros((len(f3),32,NF),dtype=np.int64)
    for k in range(320):
        a,s=divmod(k,32)
        for (mask,b),z in clifford(gamma,clifford(gamma,{(1<<(a+1),s):1},True),True).items():
            W[addr[mask],b]+=z*V[k]
    def read(D,transpose):
        ret=np.zeros((len(D),32,NF),dtype=np.int64)
        for d,(k,c) in enumerate(cl["C_inverse_columns"][:16]):
            loc,re,im=action((d,))
            assert np.array_equal(loc[loc],np.arange(NF))
            factor=re+I*im
            if transpose:
                factor=factor[loc]
            ret[:,k,:]=c*ROOT_I*D[:,loc]*factor[None,:]
        return ret
    def curl(M):
        z=np.zeros((len(f4),32,NF),dtype=np.int64)
        for k,mask in enumerate(f4):
            for j in (0,1):
                if mask&(1<<j):
                    z[k]+=(-1)**(mask&((1<<j)-1)).bit_count()*M[addr[mask^(1<<j)]]
        return z
    assert not np.any((4*read(H,True)+T)%P)
    assert not np.any(curl(4*read(F,True)+W)%P)
    bad_h=int(np.count_nonzero((4*read(H,False)+T)%P))
    bad_f=int(np.count_nonzero(curl(4*read(F,False)+W)%P))
    assert bad_h and bad_f
    return {"metric_reference_cells":int(T.size),"descendant_reference_cells":len(f4)*32*NF,
            "bad_without_transpose_metric":bad_h,"bad_without_transpose_descendant":bad_f}


def run(root, output):
    fs=paths(root)
    data={k:json.loads(v.read_bytes()) for k,v in fs.items()}
    h,A,v=physical_fields(fs,data)
    cl=data["clifford"]
    controls=reference_projection_control(cl,h,A,v)
    sw,vw,_,_,S,V,_=action_basis(cl)
    U,W,C,B=replay_rotor(cl,S,V)
    ev,trace_checks=adjoint_trace(B,C)
    dir=root/"physical-fk-frozen-universal-orthogonal-pair-20261120"
    srcG=dir/"divided-fourform-separating-rows.json"
    srcR=dir/"divided-gravity-separating-rows.json"
    G,R=[json.loads(z.read_bytes()) for z in (srcG,srcR)]
    axes=[i for i in range(11) if not vw[i][0]]
    spin=[i for i in range(32) if sw[i][0]==1]
    hl=list(combinations_with_replacement(axes,2))
    al=list(combinations(axes,3))
    vl=[(a,s) for a in axes for s in spin]
    h0=list(combinations_with_replacement(range(2,11),2))
    a0=list(combinations(range(2,11),3))
    v0=[(a,s) for a in range(1,11) for s in range(32)]
    hmat=np.array([[U[a,j]*U[b,k]+(U[a,k]*U[b,j] if j!=k else 0)
                  for j,k in h0] for a,b in hl],dtype=np.int64)%P
    amat=cubic_exterior(U,al,a0)
    vmat=np.array([[U[a,j]*W[s,k] for j,k in v0] for a,s in vl],dtype=np.int64)%P
    F=[field_matmul(x,y,P) for x,y in (
        (hmat,field_vector(h,h0)),
        (amat,field_vector(A,[sum(1<<j for j in w) for w in a0])),
        (vmat,field_vector(v,[32*(a-1)+s for a,s in v0])*(-2*ROOT_I)%P))]
    labels=[hl,al,vl]
    observed=[]
    for i,c in enumerate(F):
        observed.append(solve(({j:int(v) for j,v in enumerate(row) if v}
                               for row in c),NF,P)["rank"])
    assert observed==[44,84,128]
    volume=np.asarray([ev(ACTIVE,z) for x in F for z in x])
    sections={}
    for sector,typ,highest in (("Einstein",0,(3,3)),("Rarita",2,(3,31))):
        base=sum(len(x) for x in F[:typ])
        ix=base+labels[typ].index(highest)
        rhs=np.zeros(len(volume),dtype=np.int64);rhs[ix]=1
        data_mat=np.column_stack((volume,(-rhs)%P))
        col=solve(({j:int(v) for j,v in enumerate(row) if v} for row in data_mat),NF+1,P)
        assert col["rank"]==NF and col["free_columns"]==[NF]
        cov=np.zeros(NF+1,dtype=np.int64)
        for j,v0 in col["kernel_sparse_columns"][0]:
            cov[j]=v0
        assert np.array_equal((volume@cov[:-1])%P,rhs)
        def entry(mask,op,x):
            assert mask>>16==ACTIVE
            return int(cov[:-1]@ev(mask&ACTIVE,F[op][labels[op].index(x)])%P)
        g=[]
        tested=set()
        for _,b in sorted(G["sectors"][sector]["bands"].items(),key=lambda z:int(z[0])):
            for row in b["literal_rows_on_highest_fibre_contraction"]:
                m=row["PBW_Weyl_mask"]
                g.append(entry(m,1,tuple(row["fourform_Cartan_indices"][1:])))
                tested.add(m&ACTIVE)
        r=[]
        for _,b in sorted(R["sections"][sector]["bands"].items(),key=lambda z:int(z[0])):
            for row in b.get("rarita_full_vector_spinor",{}).get("literal_separating_rows",()):
                m=row["PBW_Weyl_mask"]
                r.append(entry(m,2,tuple(row["external_Cartan_label"][1:])))
                tested.add(m&ACTIVE)
        assert len(g)==(17 if sector=="Einstein" else 42)
        assert len(r)==(36 if sector=="Einstein" else 96)
        mu=(4,0,0,0) if sector=="Einstein" else (3,1,1,1)
        ex1=[tuple(sum(vw[i][j] for i in x) for j in range(1,5)) for x in al]
        ex2=[tuple(vw[a][j]+sw[s][j] for j in range(1,5)) for a,s in vl]
        weight_wrong=0; weight_check=0
        audit={}; bad_examples=[]
        nearby={sum(1<<i for i in t) for k in range(4) for t in combinations(range(16),k)}
        for m in sorted(tested|nearby|{ACTIVE^u for u in nearby}):
            L=ev(m,cov[:-1],transpose=True)
            w=tuple(sum(sw[i][j] for i in range(16) if m&(1<<i)) for j in range(1,5))
            for op,weights in ((1,ex1),(2,ex2)):
                ray=(F[op]@L)%P
                # Compare both directions of evaluating the trace pairing.
                assert ray[0]==int(cov[:-1]@ev(m,F[op][0])%P)
                counts=audit.setdefault(str(m.bit_count()),{"1":[0,0],"2":[0,0]})
                for j in np.flatnonzero(ray):
                    counts[str(op)][0]+=1
                    weight_check+=1
                    if tuple(a+b for a,b in zip(w,weights[j]))!=mu:
                        counts[str(op)][1]+=1
                        weight_wrong+=1
                        if len(bad_examples)<8:
                            bad_examples.append((m.bit_count(),op,w,weights[j]))
        assert weight_wrong==0, (sector,weight_check,weight_wrong,audit,bad_examples)
        sections[sector]={
            "top_ordinary_sector":typ,"top_highest_external_label":highest,
            "metric_matter_packet":[0]*(68 if sector=="Einstein" else 176),
            "fourform_matter_packet":g,"rarita_matter_packet":r,
            "normalized_right_state":[[i,int(v0)] for i,v0 in enumerate(cov[:-1]) if v0],
            "top_volume_output_checked_all_rows":int(len(volume)),
            "nonzero_checked_in_highest_Cartan_weight":weight_check,
            "checked_shape_near_top_and_bottom":audit,
        }
    receipt={
        "schema":"11d-frozen-opposite-pair-independent-universal-target-rows-v1",
        "prime":P,"imaginary_unit":I,"reference_root_i":ROOT_I,"spin_rotation_root_2":ROOT_2,
        "inputs":{**{k:sha256(f.read_bytes()).hexdigest() for k,f in fs.items()},
                  "fourform_labels":sha256(srcG.read_bytes()).hexdigest(),
                  "rarita_labels":sha256(srcR.read_bytes()).hexdigest()},
        "top_volume_ranks":observed,"dual_clifford_pair_checks":trace_checks,
        "reference_phase_and_orientation_controls":controls,
        "sections":sections,"scope":"independent physical target coordinates, not source membership",
    }
    with output.open("x") as acc:
        json.dump(receipt,acc,indent=2,sort_keys=True);acc.write("\n")
    print({k:[sum(bool(v) for v in x["fourform_matter_packet"]),sum(bool(v) for v in x["rarita_matter_packet"])]
           for k,x in sections.items()},flush=True)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("root","output"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.root,a.output)
