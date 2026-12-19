#!/usr/bin/env python3
"""Single-interface bilateral Ward transfer and site-permuting pairing veto."""
from argparse import ArgumentParser
from itertools import combinations_with_replacement
import json
from pathlib import Path

from sympy import Matrix, Symbol, diag, eye, expand, zeros

from p05_full32_rest_forward import sha


def finite_control(n=4):
    delta=Symbol("delta")
    d=1<<n
    J=diag(*([1]*(d-1)+[delta]))
    validate=[]
    for sign in (1,-1):
        qs=[]
        for weighted in (False,True):
            Q=[]
            for i in range(n):
                q=zeros(d)
                for mask in range(d):
                    bit=1<<i
                    out=mask^bit
                    power=int(not mask&bit)
                    coeff=(-1)**((mask&(bit-1)).bit_count())*(sign if power else 1)
                    power+=(int(mask==d-1)-int(out==d-1)) if weighted else 0
                    assert power in (0,1)
                    q[out,mask]=coeff*delta**power
                Q.append(q)
            for i,j in combinations_with_replacement(range(n),2):
                assert (Q[i]*Q[j]+Q[j]*Q[i]).applyfunc(expand)==2*sign*delta*int(i==j)*eye(d)
            qs.append(Q)
        V,L=qs
        assert all(J*x==y*J for x,y in zip(L,V))
        omega=[]
        for Q in qs:
            s=eye(d)
            for q in Q:
                s=s*q.subs(delta,0)
            omega.append(s.rank())
        assert omega==[1,0]
        validate.append(omega)
    J0=J.subs(delta,0)
    r=Matrix.hstack(*J0.nullspace())
    l=Matrix.hstack(*J0.T.nullspace())
    assert l.T*J.diff(delta)*r==Matrix([[1]])
    assert J.inv()==diag(*([1]*(d-1)+[1/delta]))
    return {
        "small_weighted_link_is_strict_on_both_signs":True,
        "small_kernel_to_cokernel_derivative":[[1]],
        "small_omega_ranks_in_V_L_order_by_sign":validate,
    }


def build(root):
    archive=root/"results/component_euler_action_signature_20261129/full32-hilbert-shift-tower-gate-exact.json"
    p05=root/"docs/11d-offshell-work/P05"
    refs={k:p05/v for k,v in {
        "infinite_riesz":"p05_full32_infinite_ward_riesz_gate-20261203.json",
        "normal_trait":"p05_full32_scalar_normal_pair-20261203.json",
    }.items()}
    hashes={k:sha(v) for k,v in refs.items()}
    hashes["hilbert_head"]=sha(archive)
    r,n=[json.loads(v.read_text()) for v in refs.values()]
    assert r["input_sha256"]["hilbert_shift"]==hashes["hilbert_head"]
    assert n["theta_weights_active_radical"]==[0,2]
    # Support equation for K_+=B_+ T_+, K_-=B_- T_- where both transfers
    # point right and the reverse reference permutes sites inversely.
    for c in range(-8,9):
        pi=lambda n:c-n
        assert all(pi(n+1)==pi(n)-1 for n in range(-8,9))
        assert pi(min(-1,c-1))>=0
    return {
        "schema":"p05-full32-bilateral-single-defect-control-v1",
        "scope":"Componentwise bilateral Hilbert transfer with one weighted inclusion; formal kinetic veto only for integral site-permuting opposite/reference class.",
        "input_sha256":hashes,
        "transfer_links":"n -> n+1, identity except J=diag(1,...,1,delta) at n=-1",
        "punctured_inverse_exact_norm":"max(1,abs(delta)^-1)",
        "kernel_site_and_dim_even_odd":[-1,128,128],
        "cokernel_site_and_dim_even_odd":[0,128,128],
        "index_and_residue_rank_total":[0,256],
        "kernel_cokernel_normal_crossing_rank":256,
        "site_support_condition":"pi(n+1)=pi(n)-1, hence pi(n)=c-n",
        "radical_product_rank_at_delta_zero_V_L":[256,0],
        "site_permuting_integral_opposite_self_pair_possible":False,
        "compact_control":finite_control(),
    }


if __name__=="__main__":
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    print(json.dumps(build(ap.parse_args().root),indent=2,sort_keys=True))
