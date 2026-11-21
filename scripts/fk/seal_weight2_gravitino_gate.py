#!/usr/bin/env python3
"""Seal the ten-map gravitino solve and the unique leading vector-lift obstruction."""
import contextlib
import hashlib
import io
import json
import tempfile
from collections import Counter
from itertools import product
from pathlib import Path

from seal_vector_hook_fourform_gate import ROOT, multiplicity, wedge_weights, weight_product
from seal_weight5_fourform_gate import choose_columns, exact_kernel
from weight2_gravitino_gradient_canary import sample, sign, word
from weight2_gravitino_templates import generate

BASE = ROOT / "results/fk_eq40_20261031"
DIR = BASE / "weight2-gravitino-gpu"
CU = ROOT / "cuda/fk_weight2_gravitino_v1.cu"
PRIOR = BASE / "weight5-hookdesc-and-eq25-gravlead.json"
LEADING = BASE / "vector-hook-fourform-gate.json"
METRIC = BASE / "eq40-vector-gradient-leading-obstruction.json"
OUT = BASE / "weight2-gravitino-vector-gauge-kernel.json"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(raw, ignore=0):
    return [list(map(int, line.split())) for line in raw.decode().splitlines()[ignore:]]


def inventory():
    v = [(0,) * 5] + [tuple(2 * s * (i == j) for i in range(5))
                       for j in range(5) for s in (-1, 1)]
    spin = list(product((-1, 1), repeat=5))
    h = weight_product(Counter(v),Counter(spin))-Counter(spin)
    lam2 = wedge_weights(spin,2)
    zero = (0,)*5
    vector = (2,0,0,0,0)
    targets = ((1,1,1,1,1),(3,1,1,1,1))
    h1 = multiplicity(weight_product(h,Counter(spin)),vector)
    s2 = multiplicity(weight_product(Counter(v),lam2),zero)
    sp = multiplicity(weight_product(Counter(v),Counter(v)),zero)
    eps = multiplicity(weight_product(Counter(v),Counter(spin)),targets[0])
    assert (h1,s2,sp,eps)==(1,0,1,1)
    families = [weight_product(h,lam2),weight_product(h,Counter(v)),Counter(spin)]
    assert [[multiplicity(m,t) for t in targets] for m in families] == [[2,5],[1,1],[1,0]]
    hooks = {}
    for degree in (2,5):
        x = (weight_product(Counter(v),wedge_weights(v,degree))
             - wedge_weights(v,degree-1)-wedge_weights(v,degree+1))
        hooks[str(degree)] = [multiplicity(weight_product(x,Counter(spin)),t) for t in targets]
    assert hooks=={"2":[0,1],"5":[0,1]}
    return hooks


def main():
    hooks = inventory()
    prior, lead, metric = [json.loads(p.read_text()) for p in (PRIOR,LEADING,METRIC)]
    assert prior["eq25"]["weight2_alternative_gravitino_hom_dimensions_to_spinor_then_H"] == {
        "H_D2":[2,5],"H_p":[1,1],"Psi_D":[1,0]}
    assert lead["first_closed_fourform_symbol"]["matched_variance_vector_curl_kernel_dim"] == 0
    assert metric["dual_spinor_projector_trial"]["component_metric_gauge_match_all_eleven_columns"]
    assert digest(CU) == "739335894882478ff4077cefb3e397e6b1ad33d6e93c54a1a387f6420d94fd59"
    templates = DIR / "template-index.json"
    with tempfile.TemporaryDirectory() as tmp:
        frame = Path(tmp)/"in.bin"
        stream = io.StringIO()
        with contextlib.redirect_stdout(stream):
            generate(frame)
        assert stream.getvalue() == templates.read_text()
        assert digest(frame) == "b823943e994a5ca7c31298d097f0f29c231fa5eee2c51c0e6a6faf82c4208d7e"

    sk = (DIR/"sketch.txt").read_bytes()
    ga = (DIR/"gauge.txt").read_bytes()
    assert hashlib.sha256(sk).hexdigest()=="e1cb75eeb5699444edae6d7fdd611dbbe063c9411acb6bff358532ad9c6dd340"
    assert hashlib.sha256(ga).hexdigest()=="04e2a20c9d0e49b0d9665d7e9e04d9bdbeefd044cbb02bd3d6c7f6387dd5ba57"
    for prefix,raw,modes in (("sketch",sk,("replay","memcheck")),
                              ("gauge",ga,("replay","memcheck","racecheck","synccheck"))):
        for mode in modes:
            assert (DIR/f"{prefix}-{mode}.txt").read_bytes()==raw
            if mode!="replay":
                log=(DIR/f"{prefix}-{mode}.log").read_text()
                assert ("(0 errors, 0 warnings)" if mode=="racecheck"
                        else "ERROR SUMMARY: 0 errors") in log
    skmat=table(sk)
    assert [row[0] for row in skmat]==list(range(31)) and all(len(r)==65 for r in skmat)
    cols=[0,2,4,5,7,9,10,27,28,30]
    for p in (65521,65537):
        assert choose_columns(skmat[:26],p) == cols[:7]
        assert choose_columns(skmat[26:30],p) == cols[7:9]
        assert choose_columns(skmat[30:],p) == [30]
    _,n,_,*peaks=ga.decode().splitlines()[0].split()
    assert int(n)==11*32*(2*4960+21*32)
    peaks=[int(x) for x in peaks]
    assert len(peaks)==10 and int(n)*max(peaks)**2 < 2**63
    gram=table(ga,1)
    assert gram == list(map(list,zip(*gram)))
    assert gram[-1][-1]==2*11*32==704
    rank,kernel=exact_kernel(gram)
    assert rank==6 and len(kernel)==4
    assert len(choose_columns([[i,*r] for i,r in enumerate(gram)],65521))==rank
    assert len(choose_columns([[i,*r] for i,r in enumerate(gram)],65537))==rank
    mutant=(DIR/"gauge-mutant.txt").read_bytes()
    assert hashlib.sha256(mutant).hexdigest()=="25caa13c8878900efc358569bddd666ceaa4c24780e70036fb35865abee583d5"
    assert any(sum(a*b for a,b in zip(v,r)) for r in table(mutant,1) for v in kernel)

    canaries=[]
    for a,b,p,d in ((1,1,1,0),(0,0,0,0),(1,0,1,0),(1,0,0,0)):
        z=word(1<<b,d)
        candidates=sample(a,b,abs(z)-1,p,d)
        selected=[candidates[j] for j in cols]
        series=[sum(v*w for v,w in zip(x,selected))*sign(z) for x in kernel]
        assert series==([0,64753920,5886720,6475392] if a==p else [0]*4)
        canaries.append(dict(frame=a,vector_parameter=b,momentum=p,D=d,upper_spinor=abs(z)-1,
                             input_row=selected,canonical_gradient_coefficients=series))

    report={
        "schema":"fk-weight2-gravitino-vector-gauge-kernel-v1",
        "passed":True,
        "device":"RTX 4090 / sm_89",
        "compiled_probe_sha256":"8b48f71ece4098d5007b86aa3b03d9bc42c57626cae74e22032a045a4f2c7733",
        "contraction_templates":31,
        "column_ids":cols,
        "column_order":"7 H_D2, 2 H_q, 1 (i/2) Psi_D; q=i*p/2",
        "complete_Hom_dimension":10,
        "exact_formal_rows_per_column":int(n),
        "gauge_coefficient_peaks":peaks,
        "exact_gauge_gram":gram,
        "curl_response_rank":rank,
        "primitive_curl_kernel_basis":kernel,
        "curl_kernel_dimension":4,
        "identically_pure_output_gradient_subspace_on_all_source_jets_dimension":0,
        "old_component_spinor_gauge_induction": {
            "strict_kernel_dimension":3,
            "gradient_response_rank":1,
            "definition":"psi(11 K Xi)_a = q_a times the coefficient times sum_b (Gamma_b C) D Xi^b",
            "gradient_coefficients_on_displayed_kernel_basis":[0,64753920,5886720,6475392],
            "independent_Weyl_contraction_canaries":canaries,
        },
        "hook_generated_gravitino_Hom_upper_bound":hooks,
        "curvature_kernel_classes_modulo_hook_descendants_lower_bound":2,
        "complete_leading_vector_lift_in_free_matched_category": {
            "H_D_vector_Hom_dimension":1,
            "Psi_D2_vector_Hom_dimension":0,
            "Psi_p_vector_Hom_dimension":1,
            "metric_descent_ratio":"a nonzero local vector lift reproducing the metric diffeomorphism must be proportional to P'dXi plus (p dot Xi)/11; changing the ratio gives a conformal term with nonzero Riemann",
            "physical_weight3_closed_fourform_kernel_dimension_under_any_nonzero_metric_compatible_lift_here":0,
            "boundary":"Only the homogeneous weight-1 H and weight-2 independent-scale vector gauge lifts in the relative dual source category and fixed metric extraction. Not all possible physical K."
        },
        "coverage":"Polynomial (01) curl checked across every vector parameter, output spinor and formal momentum/PBW coefficient. Spatial rotations and time-space Lorentz boosts span the bivector index of the equivariant identity. The polynomial Koszul identity turns zero curl into gradient; its unique free degree-one spinor parameter from Xi is fixed using an independent Weyl-contraction evaluation. A pure gradient on the whole H,Psi input would require a weight-zero spinor extractor, which does not exist.",
        "boundary":"Four replacement operators have vector gauge descent at gravitino weight 2. No physical supersymmetry normalization or equations are certified, and the leading four-form obstruction remains. Full physical F, K and decisive physical 77-column solve remain open.",
        "input_sha256":{str(p.relative_to(ROOT)):digest(p) for p in (
            PRIOR,LEADING,METRIC,CU,Path(__file__),Path(__file__).with_name("weight2_gravitino_templates.py"),
            Path(__file__).with_name("weight2_gravitino_gradient_canary.py"), *sorted(DIR.iterdir())
        )},
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":
    main()
