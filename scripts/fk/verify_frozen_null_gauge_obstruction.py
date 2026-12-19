#!/usr/bin/env python3
"""Check the coefficient witnesses for the frozen ordinary-gauge no-go on q=0."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from solve_descendant_prolongations import add, echelon
from verify_descendant_prolongation_certificate import sha
from verify_primitive_curvature_local_resolution import clifford, scaled, wedge


def check_gamma_rows(bank):
    W = lambda x:clifford(bank,x,True)
    T = lambda x:clifford(bank,x,False)
    pn = (1,1)+(0,)*9

    def project(v):
        trace = W(T(v))
        out = scaled(v,11)
        for key, coeff in trace.items():
            add(out,key,-coeff)
        assert not T(out)
        return out

    gamma_traceless = [project({(1<<mu,s):1}) for mu in range(11) for s in range(32)]
    assert len(echelon(gamma_traceless)) == 320
    curls = [wedge(pn,x) for x in gamma_traceless]
    rk = len(echelon(curls))
    assert rk == 304
    gs = [project(wedge(pn,{(0,s):1})) for s in range(32)]
    grad_rank = len(echelon(gs))
    assert grad_rank == 32
    k = min(k for k in gs[0] if k[0]==4)
    return {"gamma_traceless_projection_rank":320,"null_curl_rank_on_gamma_traceless":rk,
            "gamma_traceless_part_of_literal_null_spinor_gradient_rank":grad_rank,
            "null_gradient_witness":{"parameter_index":0,"vector_axis":2,"spinor_index":k[1],
                                     "coefficient":str(Q(gs[0][k],11))}}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("gamma",type=Path)
    p.add_argument("fourform",type=Path)
    p.add_argument("prior_grading",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    f=json.loads(a.fourform.read_bytes())["first_closed_fourform_symbol"]
    old=json.loads(a.prior_grading.read_bytes())
    assert old["sha256"][a.fourform.name]==sha(a.fourform)
    witness="-1/88 coefficient of p_0 D_16 D_0 Xi^0 in (d P40 K)_0123"
    assert f["witness"]==witness==old["unique_weight_one_H_to_A3_curl_fails_vector_gauge"]
    assert f["complete_candidate_H_pD_dim"]==1 and f["complete_closed_candidate_Psi_dim"]==0
    assert f["matched_variance_vector_curl_kernel_dim"]==0
    assert old["lowest_possible_compatible_A3_and_B_composition_weight"]==4
    assert old["weight_two_gravitino_and_epsilon_composition_only_trace"]
    g=check_gamma_rows(json.loads(a.gamma.read_bytes())["gamma_columns"])
    pn=(1,1)+(0,)*9
    assert -pn[0]**2+sum(v*v for v in pn[1:])==0
    # Symmetric gauge delta h=p⊗xi+xi⊗p drops out of this uncoupled
    # R_(0202) axis readout. Normalize R to p0^2 h22 - 2 p0 p2 h02 + p2^2 h00.
    scale=(-2)*(pn[0]**2+pn[2]**2)
    assert scale==-2
    out={
        "schema":"11d-frozen-ordinary-gauge-no-go-on-null-cone-witnesses-v1",
        "input_sha256":{k.name:sha(k) for k in (a.gamma,a.fourform,a.prior_grading)},
        "null_momentum":pn,"exact_gamma_checks":g,
        "fourform_leading_vector_gauge_witness":witness,
        "fourform_witness_momentum_degree":1,"fourform_witness_exterior_D_degree":2,
        "mass_shell_generator_momentum_degree":2,
        "gravitino_algebraic_inclusion_vector_gauge_curl_PBW_weight":3,
        "ordinary_literal_gauge_output_PBW_weight":2,
        "null_scale_R_0202":scale,
        "scope":"Matched free typed H320 plus independent scale and ordinary undressed target gauge arrows; regular polynomial coefficients reduced modulo q. Does not cover changed sources or singular rational maps.",
    }
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out))


if __name__=="__main__":
    main()
