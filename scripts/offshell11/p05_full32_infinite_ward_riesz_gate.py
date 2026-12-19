#!/usr/bin/env python3
"""Compact controls for the finite Riesz Ward gate and the archived weighted head."""
from argparse import ArgumentParser
import json
from pathlib import Path

from sympy import Symbol, simplify

from p05_full32_rest_forward import sha


def normal_control(n,weighted,wedge):
    top=(1<<n)-1
    def q(m,i):
        bit=1<<i
        if m&bit:
            if weighted and m==top:
                return None
            return m^bit
        if weighted and m.bit_count()==n-1 and wedge:
            return top
        return None
    images={q(m,i) for m in range(1<<n) for i in range(n)}-{None}
    soc={m for m in range(1<<n) if all(q(m,i) is None for i in range(n))}
    prod_image=set()
    for m in range(1<<n):
        v=m
        for i in range(n):
            if v is None:
                break
            v=q(v,i)
        if v is not None:
            prod_image.add(v)
    return [len(soc),len(prod_image),(1<<n)-len(prod_image)-len(images)]


def shift_controls():
    z=Symbol("z",nonzero=True)
    def A(b,n):
        if b==0:
            return {(0,n+1):1}
        return {(0,0):z} if n==0 else {(1,n-1):1}
    def B(b,n):
        if b==1:
            return {(1,n+1):1}
        return {(1,0):1/z} if n==0 else {(0,n-1):1}
    def mul(f,g,b,n):
        out={}
        for pair,val in g(b,n).items():
            for dst,coef in f(*pair).items():
                out[dst]=simplify(out.get(dst,0)+coef*val)
        return {k:v for k,v in out.items() if v}
    for n in range(8):
        for b in range(2):
            assert mul(A,B,b,n)==mul(B,A,b,n)=={(b,n):1}
    return {
        "infinite_model":"A(z)(x,y)=(Sx+z P_0 y,S^*y); inverse on z != 0 verified by shift identities",
        "central_fredholm_index":0,
        "norm_meromorphic_inverse_pole_rank":1,
        "zero_is_isolated_in_reference_identified_spectral_variable":False,
    }


def build(root):
    results=root/"results/component_euler_action_signature_20261129"
    shift=results/"full32-hilbert-shift-tower-gate-exact.json"
    ordinary=root/"docs/11d-offshell-work/P05/p05_full32_ordinary_unramified_smith-20261203.json"
    info=json.loads(shift.read_text())
    old=json.loads(ordinary.read_text())
    assert info["null_physical_parity_counts_and_crossing_ranks"]==[256,256]
    assert old["determinant_order_in_delta"]==256
    reg=normal_control(4,False,False)
    head=normal_control(4,True,True)
    assert reg==[1,1,0] and head==[2,0,4]
    assert 65536%256==0 and 256%65536!=0
    return {
        "schema":"p05-full32-infinite-ward-riesz-gate-v1",
        "scope":"Fixed Hausdorff Hilbert quotients, bounded holomorphic strict charges and kinetic, same-domain perfect Ward reference and finite isolated Riesz cluster in the unramified normal coordinate.",
        "input_sha256":{"hilbert_shift":sha(shift),"ordinary_smith":sha(ordinary)},
        "finite_strict_clifford_simple_dimension":65536,
        "finite_cluster_determinant_order_modulus":65536,
        "ordinary_target_order":256,
        "fredholm_counterexample":shift_controls(),
        "weighted_head_four_radical_control":head,
        "regular_four_radical_control":reg,
        "archived_shift_reduced_socle_quotient_vs_opposite_top_kernel_units":[2,16],
        "gapped_reference_does_not_exist_for_archived_hilbert_shift_domains":True,
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    print(json.dumps(build(p.parse_args().root),indent=2,sort_keys=True))
