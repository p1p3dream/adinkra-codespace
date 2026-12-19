#!/usr/bin/env python3
"""Independent q6 grade-eight highest-to-D5-to-cyclic source replay."""

from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from p06_psi_gamma_traceless_highest import source_step
from p06_grade18_q4_20010_longitudinal_export import fifth
from p06_grade20_q3_20100_cyclic_payload import weight
from p06_grade8_source_manifest_independent_v1 import cyclic_direct,sparse
from p06_grade8_q4_longitudinal_independent_v1 import descend_trie

P06=ROOT/"docs/11d-offshell-work/P06"
OUT=P06/"actual-image-curvature-fourform-grade8-q6-longitudinal-independent-v1.json"


def digest(path):return sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    stage_path=P06/"actual-image-curvature-fourform-grade8-q6-primitive-longitudinal-stage-v1.json"
    stage=json.loads(stage_path.read_text())
    assert stage["passed"] and digest(stage_path)=="8aa2f374ec932ef67f0a98a1c3d80fd5dcf312263afd294a6f5fe2928c6b650f"
    assert stage["q"]==6 and len(stage["entries"])==1
    item=stage["entries"][0]
    for relative,expected in stage["input_sha256"].items():
        assert digest(ROOT/relative)==expected
    manifest_path=P06/"actual-image-curvature-fourform-grade8-complete18-highest-manifest-v1.json"
    manifest=json.loads(manifest_path.read_text())
    source=next(x for x in manifest["entries"] if
                (x["theta"],x["irrep"],x["copy"])==(20,"40010",1))
    highest_path=ROOT/source["highest_payload"]
    highest=sparse(highest_path,b"P06G08H1")
    assert len(highest)==item["highest_terms"]==204
    assert all(not source_step(highest,root,True) for root in range(5))
    recipe_path=P06/"actual-image-curvature-fourform-grade10-q6-theta22-40010-field-pairing-preflight.json"
    recipe=json.loads(recipe_path.read_text())
    assert recipe["passed"]
    paths=[tuple(x) for x in recipe["final_paths"]]
    coefficients=recipe["integer_path_coefficients"]
    assert len(paths)==len(coefficients)==item["D5_path_count"]==182
    state,maximum=descend_trie(highest,paths,coefficients)
    assert maximum==item["D5_max_path_support"]
    assert len(state)==item["D5_support"]==171980
    assert all(mask.bit_count()==20 and weight(mask)==(2,2,2,0,0) for mask in state)
    assert all(not source_step(state,root,True) for root in range(4))
    assert not fifth(state,source_step)
    from math import gcd
    divisor=gcd(*state.values())
    assert divisor==item["D5_gcd_divisor"]==64
    state={mask:value//divisor for mask,value in state.items()}
    cyclic,phase=cyclic_direct(state,20)
    assert phase==[-1] and len(cyclic)==item["cyclic_terms"]
    payload=ROOT/item["payload"]
    assert digest(payload)==item["payload_sha256"]
    assert cyclic==sparse(payload,b"P06PSGH1")
    absolute=sum(map(abs,cyclic.values()))
    assert absolute==item["cyclic_absolute_sum"]==13900944
    assert absolute*14400==item["conditional_i64_bound_14400"]<2**63
    report={"schema":"p06-grade8-q6-longitudinal-independent-v1","passed":True,
            "highest_terms":len(highest),"D5_paths":len(paths),"D5_terms":len(state),
            "gcd_divisor":divisor,"cyclic_terms":len(cyclic),"cyclic_phase":phase,
            "all_mask_payload_equality":True,"conditional_i64_bound_checked":True,
            "input_sha256":{str(path.relative_to(ROOT)):digest(path) for path in
                            (stage_path,manifest_path,recipe_path,highest_path,payload)},
            "scope":"One primitive q6 highest-to-D5-to-cyclic source independently replayed. Field Clebsch is inherited separately; full47 GPU/C/Fhat/selector remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":main()
