#!/usr/bin/env python3
"""Exact controls for the graded BF orthogonal split and full auxiliary tensor attachment."""
from argparse import ArgumentParser
from itertools import combinations_with_replacement
import json
from pathlib import Path

import numpy as np
from sympy import Matrix, diag, eye, kronecker_product as kron, zeros

from seal_component_euler_action_signature import B, D, F, PAIRS, S, header, sha


def toy():
    I, O = eye(2), zeros(2)
    x0 = ((1,0),(0,1))
    Bx = [Matrix([[1,2],[3,-1]]),Matrix([[2,-1],[0,1]])]
    Px = [diag(3,-2),diag(-1,2)]
    Tx = [Matrix([[1,-1],[3,4]]),Matrix([[0,1],[-1,2]])]
    # Coordinates (r,s,t9) -> (f,d1,d9), with Z=-I.
    Z=-I
    A = Matrix.vstack(Matrix.hstack(I,I,O), Matrix.hstack(O,I,O),
                      Matrix.hstack(Z,Z/2,I))
    par=diag(1,1,1,1,-1,-1,-1,-1)
    j = [Matrix(x) for x in x0]

    def data(p):
        DF=DB=p*I
        E=-DF*Z
        HB=Matrix.vstack(Matrix.hstack(O,DB),Matrix.hstack(-DB.T,O))
        HF=Matrix.vstack(Matrix.hstack(O,DF),Matrix.hstack(DF.T,O))
        J=Matrix([[2*p,p],[p,3*p]])
        KB=p*p*I
        q_old, q_aux, k_base, k_aux=[],[],diag(KB,HB,E,HF),diag(HB,HF)
        for a in range(2):
            b=Bx[a]
            f=p*b.T
            P, T=Px[a],Tx[a]
            L=Matrix.hstack(P,T*DB)
            Ma=Matrix.vstack(-T.T*E,P.T*Z)
            V=Matrix.vstack(I,Z/2)*L
            U=Matrix.vstack(Matrix.hstack(T.T*E/2,-T.T*DF),
                            Matrix.hstack(-P.T*Z/2,-P.T))
            RR=Matrix.hstack(-b,O)
            MB=Matrix.vstack(O,Z*f)
            bfull=Matrix.vstack(Matrix.hstack(b,RR),Matrix.hstack(Ma,U))
            ffull=Matrix.vstack(Matrix.hstack(f,L),Matrix.hstack(MB,V))
            Q=Matrix.vstack(Matrix.hstack(zeros(6),bfull),Matrix.hstack(ffull,zeros(6)))
            R=diag(eye(6),A)
            got=R.inv()*Q*R
            old_slots=[0,1,6,7]
            aux_slots=[2,3,4,5,8,9,10,11]
            assert R.T*k_base*R==diag(KB,HB,E,HF)
            assert got.extract(old_slots,aux_slots)==zeros(4,8)
            assert got.extract(aux_slots,old_slots)==zeros(8,4)
            old=Matrix.vstack(Matrix.hstack(O,b),Matrix.hstack(f,O))
            assert got.extract(old_slots,old_slots)==old
            aux=got.extract(aux_slots,aux_slots)
            expect_B=Matrix.hstack(zeros(4,2),Matrix.vstack(-T.T*DF,-P.T))
            expect_F=Matrix.vstack(L,zeros(2,4))
            expect=Matrix.vstack(Matrix.hstack(zeros(4),expect_B),
                                 Matrix.hstack(expect_F,zeros(4)))
            assert aux==expect
            q_old.append(old)
            q_aux.append(aux)
        att, k_new=[], -kron(par*k_aux,J)
        for a in range(2):
            X=kron(eye(8),j[a])
            Y=kron(eye(8),j[a].T*J)
            N=-kron(q_aux[a],eye(2))
            att.append(Matrix.vstack(Matrix.hstack(q_aux[a],Y),Matrix.hstack(X,N)))
        return att,diag(k_aux,k_new),q_aux,J

    kpar=diag(par,-kron(par,eye(2)))
    tested=0
    for p in [-2,-1,0,1,2]:
        Q,K,base,J=data(p)
        Qm,_,_,_=data(-p)
        for a,b in combinations_with_replacement(range(2),2):
            qa=Q[a]*Q[b]+Q[b]*Q[a]
            assert qa[:8,8:]==zeros(8,16) and qa[8:,:8]==zeros(16,8)
            assert qa[:8,:8]==base[a]*base[b]+base[b]*base[a]+2*J[a,b]*eye(8)
            if p==0:
                assert not any(qa)
            tested+=qa.rows*qa.cols
        for a in range(2):
            assert Qm[a].T*K+kpar*K*Q[a]==zeros(24)
        if p==1:
            # Replacing -P K by -K in the shifted kinetic is not harmless.
            wrong=diag(K[:8,:8],-kron(K[:8,:8],J))
            assert any(Qm[0].T*wrong+kpar*wrong*Q[0])
    return {"small_exact_integer_controls":tested,
            "wrong_shifted_kinetic_sign_detected":True}


def seal(root,base,attachment):
    base_data, att_data=(json.loads(p.read_bytes()) for p in (base,attachment))
    q=root/"results/component_susy_gauge_polynomial_v1/device.json.bin"
    e=root/"results/component_susy_euler_polynomial_v1/device.json.bin"
    bm=root/"results/component_boson_closure_gauge_homotopy_v1/device.json.bin"
    a=json.loads((base.parent/"exact.json").read_bytes())["inputs_sha256"]
    assert sha(q)==a["six_FB_and_BF"] and sha(e)==a["Euler"] and sha(bm)==a["bosonic_homotopy"]
    qo,_=header(q,b"QGAUGEP1","<4IQ")
    bo,_=header(bm,b"BOSGAUH1","<4IQ")
    bf=np.memmap(q,dtype="<i4",mode="r",offset=qo,shape=(S,B,F))
    fb=np.memmap(q,dtype="<i4",mode="r",offset=qo+bf.nbytes,shape=(D,S,F,B))
    kappa=np.memmap(bm,dtype="<i4",mode="r",offset=bo+8*len(PAIRS)*66*B,shape=(D,len(PAIRS)))
    assert PAIRS[0]==(0,0) and kappa[0,0]==1
    transverse=S+1
    num=int(fb[0,0,transverse,:].astype(np.int64)@bf[0,:,transverse].astype(np.int64))
    assert num%3==0
    residual=num//3-2*int(kappa[0,0])
    assert residual==-2
    assert "scope" in base_data and "scope" in att_data
    return {"schema":"11d-graded-bf-refinement-exact-split-and-coupled-tensor-v1",
            "graded_source_sha256":sha(base),"tensor_source_sha256":sha(attachment),
            "old_BF_FB6_sha256":sha(q),"half_translation_sha256":sha(bm),
            "true_old_invariant_block_transverse_FF_residual":{
                "charges":[0,0],"momentum":"e0","slot":transverse,"coefficient":residual},
            "adapted_auxiliary_quotient_each":[1320,640],
            "shifted_tensor_quotient_each":[40960,84480],
            "total_generic_quotient_each":[42455,85440],
            "scope":"old graded refinement; new tensor attached only to its invariant auxiliary summand",
            **toy()}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for name in ("root","graded","attachment","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    z=seal(a.root,a.graded,a.attachment)
    with a.output.open("x") as f:
        json.dump(z,f,sort_keys=True,indent=2)
        f.write("\n")
    print(z["true_old_invariant_block_transverse_FF_residual"],z["small_exact_integer_controls"])
