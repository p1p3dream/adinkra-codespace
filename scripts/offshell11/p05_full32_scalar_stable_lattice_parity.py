#!/usr/bin/env python3
"""Audit the unramified opposite-index determinant parity test."""
from argparse import ArgumentParser
import json
from pathlib import Path

from sympy import Matrix, Symbol, diag, eye, kronecker_product, simplify

from p05_full32_rest_forward import sha


def local_unpaired_example():
    # A two-mode analogue checks the exact signs. In the full example the
    # active real Clifford simple has size 256 and the radical is Lambda^16.
    d=Symbol("delta")
    a=Matrix([[0,1],[1,0]])
    P=diag(1,-1)
    f=Matrix([[0,d],[1,0]])  # insertion + delta contraction
    Qt=[kronecker_product(a,eye(2)),kronecker_product(P,f)]
    parity=kronecker_product(P,P)
    Qop=[parity*q.T for q in Qt]
    I=eye(4)
    K=I
    for i,(q,r) in enumerate(zip(Qt,Qop)):
        assert (q*q-(1 if i==0 else d)*I).applyfunc(simplify)==Matrix.zeros(4)
        assert (r*r+(1 if i==0 else d)*I).applyfunc(simplify)==Matrix.zeros(4)
        assert (K*q-(parity*r).T*K).applyfunc(simplify)==Matrix.zeros(4)
        assert (parity*r-(parity*q).T*parity).applyfunc(simplify)==Matrix.zeros(4)
    assert (Qt[0]*Qt[1]+Qt[1]*Qt[0]).applyfunc(simplify)==Matrix.zeros(4)
    assert (Qop[0]*Qop[1]+Qop[1]*Qop[0]).applyfunc(simplify)==Matrix.zeros(4)
    U=kronecker_product(eye(2),diag(d,1))  # shrink only plus vacuum summand
    assert all(all(x.is_polynomial(d) for x in (U.inv()*q*U).applyfunc(simplify))
               for q in Qt)
    assert (K*U).det()==d*d
    assert (K*U)*Matrix([0,0,1,0])==Matrix([0,0,d,0])
    return {
        "local_toy_plus_index":-2,"local_toy_minus_index":0,
        "local_toy_determinant_shift":2,
        "full_active_16_analogue_plus_index":-256,
        "full_active_16_analogue_minus_index":0,
        "full_active_16_analogue_simple_delta_zeros":256,
    }


def build(root):
    p05=root/"docs/11d-offshell-work/P05"
    files={
        "cubic_determinant":p05/"p05_full32_scalar_cubic_index-20261203.json",
        "selected_determinant":p05/"p05_full32_scalar_selected_cubic_index-20261203.json",
        "normal_pair":p05/"p05_full32_scalar_normal_pair-20261203.json",
        "physical_simple":p05/"p05_full32_null_wave_simplicity-20261203.json",
    }
    digests={k:sha(v) for k,v in files.items()}
    full,sel,norm,old=(json.loads(p.read_text()) for p in files.values())
    assert sel["pins"]["cubic_index"]==digests["cubic_determinant"]
    assert norm["theta_weights_active_radical"]==[0,2]
    # Active Clifford layers have length multiple 2^8.
    ramification=4
    active=2**8
    target=active
    mod_s=full["determinant_modulus_in_s"]
    offset_s=full["determinant_offset_in_s"]
    assert mod_s==2**16 and offset_s%mod_s==0
    mod_d=mod_s//ramification
    both=2*active
    assert mod_d==16384 and mod_d%both==0 and target%both!=0
    assert full["simple_wave_target_in_s"]==ramification*target
    assert (ramification*target)%(ramification*both)!=0
    assert (ramification*target)%both==0  # s-only stability does not suffice
    return {
        "schema":"p05-full32-stable-lattice-determinant-parity-v1",
        "scope":"Same generic full-32 carrier with strictly charge-stable free lattices, opposite comparison transported from the unramified trait; exact 256 simple physical zeros target.",
        "input_sha256":digests,
        "active_simple_dimension":active,
        "one_lattice_signed_index_multiple_in_delta":active,
        "opposite_transport_equal_indices_paired_shift_multiple_in_delta":both,
        "cubic_reference_det_order_multiple_in_delta":mod_d,
        "required_simple_det_order_in_delta":target,
        "determinant_parity_veto":True,
        "ramification_s_fourth_equals_delta":ramification,
        "descended_paired_shift_multiple_in_s":ramification*both,
        "s_only_stability_paired_shift_multiple_in_s":both,
        "target_order_in_s":ramification*target,
        "asymmetric_index_counterexample":local_unpaired_example(),
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    print(json.dumps(build(p.parse_args().root),indent=2,sort_keys=True))
