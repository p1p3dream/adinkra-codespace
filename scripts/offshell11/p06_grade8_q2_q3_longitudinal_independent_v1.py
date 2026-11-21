#!/usr/bin/env python3
"""Independent q2/q3 grade-eight highest-to-D5-to-cyclic source replay."""

from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import struct
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from p06_psi_gamma_traceless_highest import source_step
from p06_grade18_q4_20010_longitudinal_export import fifth
from p06_grade20_q3_20100_cyclic_payload import weight
from p06_grade8_source_manifest_independent_v1 import cyclic_direct,sparse

P06=ROOT/"docs/11d-offshell-work/P06"
OUT=P06/"actual-image-curvature-fourform-grade8-q2-q3-longitudinal-independent-v1.json"


def digest(path):return sha256(path.read_bytes()).hexdigest()


def read(name):return json.loads((P06/name).read_text())


def recipe(label):
    if label=="00010":
        return [(3,4)],[1],[P06/"actual-image-curvature-fourform-grade10-q2-theta14-primitive-sources.json"]
    if label=="10010":
        path=P06/"actual-image-curvature-fourform-grade12-q3-theta18-10010-hook.json"
        data=json.loads(path.read_text())
        return [tuple(x) for x in data["D5_paths"]],data["integer_path_coefficients"],[path]
    assert label=="20100"
    primary=P06/"actual-image-curvature-fourform-grade20-q3-20100-longitudinal.json"
    basis=P06/"actual-image-curvature-fourform-grade20-q3-20100-pbw-path-basis.json"
    return [tuple(x) for x in json.loads(basis.read_text())["final_paths"]],json.loads(primary.read_text())["integer_path_coefficients"],[primary,basis]


def descend_fresh(seed,paths,coefficients):
    result=defaultdict(int)
    maximum=0
    for path,coefficient in zip(paths,coefficients):
        state=seed
        for root in path:
            state=source_step(state,root,False)
        maximum=max(maximum,len(state))
        for mask,value in state.items():
            result[mask]+=coefficient*value
    return {mask:value for mask,value in result.items() if value},maximum


def main():
    assert not OUT.exists()
    manifest_path=P06/"actual-image-curvature-fourform-grade8-complete18-highest-manifest-v1.json"
    manifest=json.loads(manifest_path.read_text())
    assert manifest["passed"]
    hashes={str(manifest_path.relative_to(ROOT)):digest(manifest_path)}
    checks=[]
    for channel in (2,3):
        path=P06/f"actual-image-curvature-fourform-grade8-q{channel}-primitive-longitudinal-stage-v1.json"
        receipt=json.loads(path.read_text())
        assert receipt["passed"] and receipt["q"]==channel
        hashes[str(path.relative_to(ROOT))]=digest(path)
        for relative,expected in receipt["input_sha256"].items():
            assert digest(ROOT/relative)==expected
        highest={(item["theta"],item["irrep"],item["copy"]):item
                 for item in manifest["entries"]}
        for item in receipt["entries"]:
            label=(item["theta"],item["irrep"],item["copy"])
            h=highest[label]
            seed=sparse(ROOT/h["highest_payload"],b"P06G08H1")
            assert len(seed)==item["highest_terms"]
            assert all(not source_step(seed,root,True) for root in range(5))
            paths,coefficient,recipe_paths=recipe(item["irrep"])
            assert len(paths)==item["D5_path_count"]
            for recipe_path in recipe_paths:
                hashes[str(recipe_path.relative_to(ROOT))]=digest(recipe_path)
            state,maximum=descend_fresh(seed,paths,coefficient)
            assert maximum==item["D5_max_path_support"]
            assert len(state)==item["D5_support"]
            assert all(mask.bit_count()==item["theta"] and weight(mask)==(2,2,2,0,0)
                       for mask in state)
            assert all(not source_step(state,root,True) for root in range(4))
            assert not fifth(state,source_step)
            from math import gcd
            divisor=gcd(*state.values())
            assert divisor==item["D5_gcd_divisor"]
            state={mask:value//divisor for mask,value in state.items()}
            cyclic,phases=cyclic_direct(state,item["theta"])
            assert phases==[-1] and len(cyclic)==item["cyclic_terms"]
            payload=ROOT/item["payload"]
            assert digest(payload)==item["payload_sha256"]
            assert cyclic==sparse(payload,b"P06PSGH1")
            absolute=sum(map(abs,cyclic.values()))
            assert absolute==item["cyclic_absolute_sum"]
            assert absolute*14400==item["conditional_i64_bound_14400"]<2**63
            checks.append({"q":channel,"theta":item["theta"],"irrep":item["irrep"],
                           "copy":item["copy"],"highest_terms":len(seed),
                           "D5_terms":len(state),"cyclic_terms":len(cyclic),
                           "cyclic_phase":phases,"payload_sha256":digest(payload)})
            hashes[str((ROOT/h["highest_payload"]).relative_to(ROOT))]=digest(ROOT/h["highest_payload"])
            hashes[str(payload.relative_to(ROOT))]=digest(payload)
    assert len(checks)==5
    report={"schema":"p06-grade8-q2-q3-longitudinal-independent-v1","passed":True,
            "channels":checks,"fresh_per_path_D5_replay":True,
            "highest_and_D5_raising_residuals_zero":True,"fifth_root_zero":True,
            "cyclic_phase_all_minus_one":True,"all_mask_payload_equality":True,
            "conditional_i64_bound_checked":True,"input_sha256":hashes,
            "scope":"Five q2/q3 primitive highest-to-D5-to-cyclic sources independently replayed. Physical field Clebsch, other channels, GPU, C/Fhat and selector remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":main()
