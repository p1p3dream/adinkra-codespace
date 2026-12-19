"""Combine all eight simple infinity branches; retain exceptional parameters."""
import json
from pathlib import Path
from hashlib import sha256
from flint import nmod_poly

P=Path(__file__).resolve().parents[2]/"docs/11d-offshell-work/P05"
base="p05_doublet_carrier_rank4_axis_t0_"
def read(s):
    raw=(P/(base+s+"-20261202.json")).read_bytes()
    return json.loads(raw),sha256(raw).hexdigest()
def run():
    A,ha=read("nonzero_infinity");B,hb=read("zero_poles")
    J=json.loads((P/(base+"parameter_block-20261202.jet.json")).read_bytes())
    assert ha=="0a1e8e518e7f096e62570a132099bb6ed8b1ec5261a443556ba92b10bb89b3b0"
    ans={}
    for k in ("g4","g5"):
        v=B["records"][k]; nz=A["factors"]
        assert A["nonzero_direction_count"]==sum(q["degree"] for q in nz)==7
        assert v["independent_affine_line_check"]
        d=-v["first_exponent"];c=nmod_poly(v["leading_polynomial_in_b"],13)
        for u in nz:
            row=u[k]
            d+=u["degree"]*(row["pole_order"] if k=="g4" else row["first_possible_pole_order"])
            assert row["norm_down"]
            c*=row["norm_down"]
        j=J["outputs"][k]
        assert (d,int(c(9)),int(c.derivative()(9)))==(j["norm_base_degree"],j["norm_base_leading_coefficient"],j["norm_first_b_derivative_leading_coefficient"])
        f,ls=c.factor()
        ans[k]=dict(norm_degree_in_t=d,lc_coefficients_low_to_high=list(map(int,c)),
                    lc_factorization=[int(f),[[list(map(int,q)),r] for q,r in ls]],
                    control_at_b9=[int(c(9)),int(c.derivative()(9))])
    return dict(field="F13(b)",branch_receipt_sha256=[ha,hb],outputs=ans,
                raw_R_g4_length=ans["g4"]["norm_degree_in_t"],
                scope="Unsaturated intermediate algebras only; not joint solutions or irreducibility.")
if __name__=="__main__":print(json.dumps(run(),indent=2))
