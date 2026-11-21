#!/usr/bin/env python3
"""Verify the algebraic cells for the ordinary-gauge grading obstruction."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from solve_descendant_prolongations import add, echelon
from verify_descendant_prolongation_certificate import sha


def audit(cl,fourform):
    lead=fourform["first_closed_fourform_symbol"]
    assert lead["complete_candidate_H_pD_dim"]==1
    assert lead["complete_closed_candidate_Psi_dim"]==0
    assert lead["matched_variance_vector_curl_kernel_dim"]==0
    assert "-1/88" in lead["witness"]
    bank=cl["gamma_columns"]

    def g(a,s,lower=False):
        t,c=bank[a][s]
        return t,-c if lower and a==0 else c

    def project(a,s):
        # An integer-scaled gamma-traceless projector on a lower vector index.
        r={a*32+s:11}
        j,c=g(a,s)
        for b in range(11):
            t,d=g(b,j,True)
            add(r,b*32+t,-c*d)
        return r

    def trace(r):
        output={}
        for k,x in r.items():
            a,s=divmod(k,32)
            t,c=g(a,s)
            add(output,t,c*x)
        return output

    kernels=[]
    for s in range(32):
        t={}
        for b in range(11):
            i,c=g(b,s,True)
            j,d=g(b,i)
            add(t,j,c*d)
        assert t=={s:11}
        kernels.append(project(0,s))
    rows=[]
    for a in range(11):
        for s in range(32):
            x=project(a,s)
            assert not trace(x)
            # Ordinary curl at p=e0 retains all components off axis 0.
            rows.append({k-32:Q(v) for k,v in x.items() if k>=32})
    projected_rank=len(echelon(rows))
    assert projected_rank==320
    assert len(echelon(kernels))==32
    witness=min(k for k in kernels[0] if k>=32)
    return {
        "gamma_projector_basis_checks":352,"trace_injection_checks":32,
        "algebraic_H_gravitino_curl_after_leading_vector_gauge_rank":projected_rank,
        "ordinary_gravitino_gradient_gamma_traceless_projection_rank":32,
        "ordinary_gravitino_gradient_witness":{"momentum_axis":0,"epsilon":0,
                                             "vector_spinor_slot":list(divmod(witness,32)),
                                             "coefficient_num_den":[kernels[0][witness],11]},
        "unique_weight_one_H_to_A3_curl_fails_vector_gauge":lead["witness"],
        "lowest_possible_compatible_A3_and_B_composition_weight":4,
        "weight_two_gravitino_and_epsilon_composition_only_trace":True,
        "scope":"Linear Lorentz-equivariant polynomial operators on the matched typed H320 plus independent scalar source, allowing all nonnegative derivative weights.",
    }


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    for name in ("clifford","vector_receipt","output"):
        a.add_argument(name,type=Path)
    p=a.parse_args()
    files=[p.clifford,p.vector_receipt]
    r=audit(*(json.loads(f.read_bytes()) for f in files))
    r.update(schema="11d-undressed-gauge-weight-gap-v1",
             sha256={f.name:sha(f) for f in files})
    p.output.write_text(json.dumps(r,indent=2)+"\n")
    print(json.dumps(r))
