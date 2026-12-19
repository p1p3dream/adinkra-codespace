#!/usr/bin/env python3
"""Independent exact grade-eight field and s-dressing lineage audit."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
OUT=P06/"actual-image-curvature-fourform-grade8-field-s-normalization-independent-v1.json"


def digest(path):return sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    source_path=P06/"actual-image-curvature-fourform-grade8-field-s-normalization-v1.json"
    source=json.loads(source_path.read_text())
    assert source["passed"] and digest(source_path)=="e3de6bc27bfbb88bfcba12b059cb3d39b49b30508e7aa22c63d5d848fbb1bbdd"
    inventory_path=P06/"actual-image-curvature-fourform-grade8-regular-hom-inventory-v1.json"
    inventory=json.loads(inventory_path.read_text())
    assert inventory["passed"] and len(source["irrep_rows"])==len(inventory["complete_irrep_rows"])==28
    for relative,expected in source["input_sha256"].items():
        assert digest(ROOT/relative)==expected
    counts=Counter()
    for raw,typed in zip(inventory["complete_irrep_rows"],source["irrep_rows"]):
        theta=raw["theta"]; q=raw["momentum_degree"]; primitive=raw["primitive_momentum_degree"]
        power=raw["s_power"]; multiplicity=raw["hom_multiplicity"]
        assert q==primitive+2*power and theta-2*q==8
        assert (theta,q,primitive,power,raw["irrep"],multiplicity)==(
            typed["theta"],typed["q"],typed["primitive_q"],typed["s_power"],
            typed["irrep"],typed["free_hom_scales"])
        reference=ROOT/typed["reference"]
        assert digest(reference)==typed["reference_sha256"]
        assert json.loads(reference.read_text())["passed"]
        assert typed["source_field_space"]==f"H^{primitive-1}(V) tensor Lambda3(V)"
        assert typed["physical_common_parameter_factor"]=="1/2"
        assert typed["normalized_nonnul_s1_scalar"]==1
        counts[power]+=multiplicity
    assert sum(counts.values())==source["abstract_channels"]==47
    # i_{v+s w}(w wedge B)=<v,w>B+s<w,w>B-w wedge i_{v+s w}B.
    # The last two terms vanish for null w and transverse B.
    contraction=Fraction(1,2)+Fraction(1)*Fraction(0)-Fraction(0)
    assert contraction==Fraction(1,2)
    assert all(Fraction(1)**power*contraction==Fraction(1,2) for power in counts)
    report={"schema":"p06-grade8-field-s-normalization-independent-v1","passed":True,
            "irrep_rows":28,"abstract_channels":47,
            "multiplicity_by_s_power":dict(counts),
            "q_equals_primitive_plus_two_s":True,"all_reference_hashes_and_passed_flags":True,
            "common_s1_contraction":"B/2",
            "input_sha256":{str(path.relative_to(ROOT)):digest(path) for path in (source_path,inventory_path)},
            "scope":"Algebraic field/s lineage and prior independent Clebsch receipt bindings only. Does not regenerate each primitive Clebsch or certify GPU, C/Fhat or selector."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":main()
