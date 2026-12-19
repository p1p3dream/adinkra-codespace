"""A determinant-index test for changing the two-copy scalar lattice (same generic fibre)."""
from pathlib import Path
from hashlib import sha256
import json

P=Path(__file__).resolve().parents[2]/"docs/11d-offshell-work/P05"
def load(name,digest):
    data=(P/name).read_bytes()
    assert sha256(data).hexdigest()==digest
    return json.loads(data)
def run():
    D=load("p05_full32_scalar_trait_degree_bound-20261203.json","8e8b4efab676a24281498d520735367f44f6108dfc782b54fda60d31e10e5f9e")["theta_layer_dimensions"]
    F=load("p05_full32_scalar_ward_family-20261203.json","0d1fc57193c57eb0a30f8ede2837c7501b6a19f788b14597e7ddfebe19f947bf")
    assert F["s_to_is_exponent_classes_mod_4"]=={"a":0,"b":0,"c":2}
    N=sum(D);W=sum(r*d for r,d in enumerate(D));m=N//2
    assert N==2*120*65536
    # Pair determinant has s-order 32N-4W + m ord_s(a^2-b^2+c^2).
    # The determinant of the multiplicity form is invariant under s -> i s.
    L=8*N-W
    num=(L-256)%m
    assert (L%m,num)==(2228224,2227968)
    # X times delta^-5 has multiplicity determinant -delta^-10.
    assert L-10*m==10092544
    return dict(full_rank=N,sum_of_theta_degrees=W,determinant_offset_in_delta=L,
                multiplicity_det_exponent=m,residue_mod_exponent=L%m,
                diagnostic_common_shift_det_order=L-10*m,
                target_if_exactly_256_simple_and_all_other_factors_units=256,
                required_paired_net_enlargement_residue_in_s=4*num,
                index_modulus_in_s=4*m,
                scope="Determinant order on the specified normal trait. Lattice index is the sum on both paired sides. Not a nullity count or a condition on a different generic carrier.")
if __name__=='__main__':print(json.dumps(run(),indent=2))
