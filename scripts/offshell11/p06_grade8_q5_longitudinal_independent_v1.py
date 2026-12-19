#!/usr/bin/env python3
"""Independent q5 grade-eight primitive D5 and cyclic source audit."""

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
OUT=P06/"actual-image-curvature-fourform-grade8-q5-longitudinal-independent-v1.json"


def digest(path):return sha256(path.read_bytes()).hexdigest()


def recipe(label):
    if label=="30010":
        path=P06/"actual-image-curvature-fourform-grade14-q5-theta24-30010-source.json"
        value=json.loads(path.read_text())
        return [tuple(x) for x in value["D5_paths"]],value["integer_path_coefficients"],path
    assert label=="40100"
    path=P06/"actual-image-curvature-fourform-grade12-q5-theta22-40100-aux-field-seed.json"
    value=json.loads(path.read_text())
    return [tuple(x) for x in value["field_D5_paths"]],value["field_D5_path_coefficients"],path


def main():
    assert not OUT.exists()
    stage_path=P06/"actual-image-curvature-fourform-grade8-q5-primitive-longitudinal-stage-v1.json"
    stage=json.loads(stage_path.read_text())
    assert digest(stage_path)=="35ed9d21d78d19a925773010c70c8848eede28d35afb89fca94349a022d16de9"
    assert stage["passed"] and stage["q"]==5 and len(stage["entries"])==5
    manifest_path=P06/"actual-image-curvature-fourform-grade8-complete18-highest-manifest-v1.json"
    manifest=json.loads(manifest_path.read_text())
    highest={(item["theta"],item["irrep"],item["copy"]):item for item in manifest["entries"]}
    hashes={str(stage_path.relative_to(ROOT)):digest(stage_path)}
    for relative,expected in stage["input_sha256"].items():
        assert digest(ROOT/relative)==expected
        hashes[relative]=expected
    checks=[]
    for item in stage["entries"]:
        key=(item["theta"],item["irrep"],item["copy"])
        h=highest[key]
        highest_path=ROOT/h["highest_payload"]
        seed=sparse(highest_path,b"P06G08H1")
        assert len(seed)==item["highest_terms"]
        assert all(not source_step(seed,root,True) for root in range(5))
        paths,coefficients,recipe_path=recipe(item["irrep"])
        assert len(paths)==len(coefficients)==item["D5_path_count"]
        state,maximum=descend_trie(seed,paths,coefficients)
        assert maximum==item["D5_max_path_support"]
        assert len(state)==item["D5_support"]<2_000_000
        assert all(mask.bit_count()==item["theta"] and weight(mask)==(2,2,2,0,0)
                   for mask in state)
        assert all(not source_step(state,root,True) for root in range(4))
        assert not fifth(state,source_step)
        from math import gcd
        divisor=gcd(*state.values())
        assert divisor==item["D5_gcd_divisor"]
        state={mask:value//divisor for mask,value in state.items()}
        cyclic,phase=cyclic_direct(state,item["theta"])
        assert phase==[-1] and len(cyclic)==item["cyclic_terms"]
        payload=ROOT/item["payload"]
        assert digest(payload)==item["payload_sha256"]
        assert cyclic==sparse(payload,b"P06PSGH1")
        absolute=sum(map(abs,cyclic.values()))
        assert absolute==item["cyclic_absolute_sum"]
        assert 14400*absolute==item["conditional_i64_bound_14400"]<2**63
        checks.append({"theta":item["theta"],"irrep":item["irrep"],"copy":item["copy"],
                       "highest_terms":len(seed),"D5_terms":len(state),
                       "D5_paths":len(paths),"gcd_divisor":divisor,
                       "cyclic_terms":len(cyclic),"payload_sha256":digest(payload)})
        hashes[str(recipe_path.relative_to(ROOT))]=digest(recipe_path)
        hashes[str(highest_path.relative_to(ROOT))]=digest(highest_path)
        hashes[str(payload.relative_to(ROOT))]=digest(payload)
    assert len(checks)==5
    report={"schema":"p06-grade8-q5-longitudinal-independent-v1","passed":True,
            "channels":checks,"trie_D5_replay":True,"all_raising_and_fifth_root_checks":True,
            "all_cyclic_phases_minus_one":True,"all_payload_cells_equal":True,
            "conditional_i64_bound_checked":True,"input_sha256":hashes,
            "scope":"Five primitive q5 highest-to-D5-to-cyclic sources independently replayed. Physical field Clebsch is separate; full47 GPU, C/Fhat and selector remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":main()
