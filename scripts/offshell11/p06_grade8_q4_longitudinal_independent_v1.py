#!/usr/bin/env python3
"""Independent six-channel q4 highest-to-D5-to-cyclic source replay."""

from collections import defaultdict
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

P06=ROOT/"docs/11d-offshell-work/P06"
OUT=P06/"actual-image-curvature-fourform-grade8-q4-longitudinal-independent-v1.json"


def digest(path):return sha256(path.read_bytes()).hexdigest()


def paths_for(label):
    if label=="20010":
        path=P06/"actual-image-curvature-fourform-grade18-q4-theta26-20010-longitudinal.json"
        source=json.loads(path.read_text())
        return [tuple(x) for x in source["final_paths"]],source["integer_path_coefficients"],[path]
    assert label=="30100"
    path=P06/"actual-image-curvature-fourform-grade14-q4-theta22-30100-source.json"
    source=json.loads(path.read_text())
    return [tuple(x) for x in source["D5_paths"]],source["integer_path_coefficients"],[path]


def descend_trie(seed,paths,coefficients):
    root={}
    for path,coefficient in zip(paths,coefficients):
        node=root
        for step in path:
            node=node.setdefault(step,{})
        node[None]=node.get(None,0)+coefficient
    result=defaultdict(int)
    maximum=0
    def visit(node,state):
        nonlocal maximum
        if None in node:
            maximum=max(maximum,len(state))
            factor=node[None]
            for mask,value in state.items():
                result[mask]+=factor*value
        for step,child in node.items():
            if step is not None:
                visit(child,source_step(state,step,False))
    visit(root,seed)
    return {mask:value for mask,value in result.items() if value},maximum


def main():
    assert not OUT.exists()
    receipt_path=P06/"actual-image-curvature-fourform-grade8-q4-primitive-longitudinal-stage-v1.json"
    receipt=json.loads(receipt_path.read_text())
    assert receipt["passed"] and receipt["q"]==4
    assert digest(receipt_path)=="514d34a541dbc98784cea3496c92e25725443d1402f3f476a6a8a98c73e34d23"
    manifest_path=P06/"actual-image-curvature-fourform-grade8-complete18-highest-manifest-v1.json"
    manifest=json.loads(manifest_path.read_text())
    highest={(item["theta"],item["irrep"],item["copy"]):item for item in manifest["entries"]}
    assert len(receipt["entries"])==6
    hashes={}
    for relative,expected in receipt["input_sha256"].items():
        path=ROOT/relative
        assert digest(path)==expected
        hashes[relative]=expected
    checks=[]
    for item in receipt["entries"]:
        label=(item["theta"],item["irrep"],item["copy"])
        h=highest[label]
        highest_path=ROOT/h["highest_payload"]
        seed=sparse(highest_path,b"P06G08H1")
        assert len(seed)==item["highest_terms"]
        assert all(not source_step(seed,root,True) for root in range(5))
        paths,coefficients,recipe_paths=paths_for(item["irrep"])
        assert len(paths)==item["D5_path_count"]
        for path in recipe_paths:hashes[str(path.relative_to(ROOT))]=digest(path)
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
        cyclic,phases=cyclic_direct(state,item["theta"])
        assert phases==[-1] and len(cyclic)==item["cyclic_terms"]
        payload=ROOT/item["payload"]
        assert digest(payload)==item["payload_sha256"]
        assert cyclic==sparse(payload,b"P06PSGH1")
        absolute=sum(map(abs,cyclic.values()))
        assert absolute==item["cyclic_absolute_sum"]
        assert 14400*absolute==item["conditional_i64_bound_14400"]<2**63
        checks.append({"theta":item["theta"],"irrep":item["irrep"],"copy":item["copy"],
                       "highest_terms":len(seed),"D5_terms":len(state),
                       "cyclic_terms":len(cyclic),"payload_sha256":digest(payload)})
        hashes[str(highest_path.relative_to(ROOT))]=digest(highest_path)
        hashes[str(payload.relative_to(ROOT))]=digest(payload)
    assert len(checks)==6
    report={"schema":"p06-grade8-q4-longitudinal-independent-v1","passed":True,
            "channels":checks,"trie_D5_replay":True,"all_raising_and_fifth_root_checks":True,
            "all_cyclic_phases_minus_one":True,"all_payload_cells_equal":True,
            "conditional_i64_bound_checked":True,"input_sha256":hashes,
            "scope":"Six primitive q4 highest-to-D5-to-cyclic sources independently replayed. Physical field Clebsch, other channels, GPU, C/Fhat and selector remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":main()
