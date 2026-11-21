#!/usr/bin/env python3
"""Check selected-equation grading, exact block cancellation, and uniform jets."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
import json
from math import comb
from pathlib import Path


INPUTS = {
    "universal": ("physical-fk-frozen-arbitrary-base-universal-test-20261120/exact.json",
                  "4a7eb2451878f2b39477411f68de184f20ba70e4abeb4064771b5e86ce8d3d51"),
    "vertex": ("physical-fk-frozen-global-normal-torsion-filtration-20261120/sealed.json",
               "cc17fac4fc4373db2183a2ed76dce64f74c2036eed4a37d6a8c8bcf2dc3d62b2"),
    "weights": ("physical-dual-typed-first-local-gauge-20261119/frozen-null-generator-line-lifts-20261119.json",
                "53d918ea15faa8ac95dee294e30dad8b976e4b3a76a4d49d9d989b596e58e385"),
    "q_identity": ("physical-fk-selected-equation-q-factorization-20261120/exact.json",
                   "4d2f6944c1de18360e6ae6e2c445aa45701b4d236f0e414f85adcf4f41ec1654"),
    "uniform_image": ("physical-fk-frozen-uniform-curled-image-20261120/sealed.json",
                       "8df7eaad37a052aaf66438ba7d184161a9bf474bc10381a9d0c1a5749629c5c5"),
}


def add(*matrices, signs=None):
    out = defaultdict(int)
    for m,s in zip(matrices,signs or [1]*len(matrices),strict=True):
        for key,x in m.items():
            out[key] += s*x
    return {k:v for k,v in out.items() if v}


def mul(a,b):
    out = defaultdict(int)
    for (r,k,d),v in a.items():
        for (j,c,e),w in b.items():
            if k==j:
                out[r,c,d+e] += v*w
    return {k:v for k,v in out.items() if v}


def exact_control(powers):
    # One pivot in each even weight from 32 down to -2, one survivor
    # of weight 32, and a complement equation of weight -4.
    n = powers
    unit = {(k,k,0):1 for k in range(n)}
    shift = {(k+1,k,1):1 for k in range(n-1)}
    inv, term = unit,unit
    for j in range(1,n):
        term = mul(term,shift)
        assert term
        inv = add(inv,term,signs=[1,(-1)**j])
    assert not mul(term,shift)
    a = add(unit,shift)
    assert mul(a,inv)==mul(inv,a)==unit
    b = {(1,n,1):2}
    c = {(n,n-1,1):3}
    d = {(n,n,n):5}
    e = add(a,b,c,d)
    b_removed = mul(inv,b)
    c_removed = mul(c,inv)
    complement = add(d,mul(c,b_removed),signs=[1,-1])
    bottom_unit = {(n,n,0):1}
    right = add(unit,bottom_unit,b_removed,signs=[1,1,-1])
    left = add(inv,bottom_unit,c_removed,signs=[1,1,-1])
    assert mul(mul(left,e),right)==add(unit,complement)
    injection = add(bottom_unit,b_removed,signs=[1,-1])
    assert mul(e,injection)==complement
    assert set(complement)=={(n,n,n)}
    return {"exact_longest_nonzero_neumann_power":n-1,"exact_schur_complement_coefficient":complement[n,n,n],
            "highest_control_relation_degree":n,"unit_cancelled_globally":True}


def certify(root):
    data = {}
    for key,(name,expected) in INPUTS.items():
        content = (root/name).read_bytes()
        assert sha256(content).hexdigest()==expected
        data[key] = json.loads(content)
    assert "H E = q I" in data["q_identity"]["identities"]
    assert data["weights"]["literal_curvature_weight_increments"]["H"]=={"Maxwell":5,"Rarita":6,"Einstein":5}
    v = data["vertex"]["ambient_selected_vertex"]
    by_weight = {int(k):n for k,n in v["ambient_matter_by_fourform_PBW_degree"].items()}
    by_weight[30] += v["ambient_metric_PBW_32"]
    assert by_weight=={30:2288,31:1408,32:330} and sum(by_weight.values())==v["ambient_kernel_dimension"]==4026
    p_min,p_max = -2,32
    offsets = {"ordinary_four_form_Bianchi_and_Euler":2,"ordinary_Rarita_Bianchi":3,
               "ordinary_Rarita_trace":1,"ordinary_Riemann_Bianchi":4,"ordinary_Riemann_trace":2,
               "unchanged_matter_descendant":1,"metric_selector":3}
    nil = (p_max-p_min)//2+1
    row_degree = (max(by_weight)+max(offsets.values()))//2
    assert nil==row_degree==18
    def s(i):
        return comb(i+10,10) if i>=0 else 0
    prior = dict(data["uniform_image"]["uniform_jet_dimensions"])
    jets = []
    for n in range(1,max(prior)+1):
        ambient = v["ambient_kernel_dimension"] * s(n-1)
        image = 165*s(n-2)-55*s(n-3)+11*s(n-4)-s(n-5)
        assert prior[n]==image
        jets.append({"order":n,"ambient_last_band_kernel":ambient,"reachable":image,"defect":ambient-image})
    assert jets[1]["defect"]==44121
    return {"schema":"11d-frozen-selected-global-central-vertex-compression-v1",
            "input_sha256":{key:x[1] for key,x in INPUTS.items()},"minimal_domain_rank_by_weight":by_weight,
            "minimal_domain_rank":sum(by_weight.values()),"neumann_terms_at_most":nil,
            "central_relation_degree_at_most":row_degree,"equation_relative_offsets":offsets,
            "exact_polynomial_block_control":exact_control(nil),"uniform_jet_dimensions":jets,
            "uniform_defect_annihilated_by_m":True,"nonuniform_universal_exponent_decided":False,
            "actual_reduced_equation_matrix_exported":False,"independent_frozen_K_claim":False}


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("output",type=Path)
    a = p.parse_args()
    z = certify(a.root)
    with a.output.open("x") as out:
        json.dump(z,out,indent=2,sort_keys=True)
        out.write("\n")
