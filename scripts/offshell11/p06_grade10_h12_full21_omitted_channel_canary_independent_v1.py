#!/usr/bin/env python3
"""Direct-Chevalley physical replay of omitted h12 channels in the counterexample."""

import gc
import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import transform
from p06_grade10_h12_selected11_input0_global_rank_independent_v1 import read_formal


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
CACHE = BASE / "actual-image-curvature-fourform-grade10-h12-formal-source-cache-v1.json"
FULL = BASE / "actual-image-curvature-fourform-grade10-h12-full21-row0-2-dual-independent-v1.json"
PIVOT = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-input0-module-rank-v1.json"
BASIS = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-full21-omitted-channel-canary-independent-v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    assert not OUT.exists()
    cache,full,pivot,basis = [json.loads(path.read_text()) for path in (CACHE,FULL,PIVOT,BASIS)]
    assert all(item["passed"] for item in (cache,full,pivot,basis))
    entries = {item["index"]: item for item in cache["entries"]}
    expected = {item["index"]: item["raw_row_value"] for item in full["source_rows"]}
    gamma = np.frombuffer(GAMMA.read_bytes(), dtype="<i2", count=11*32*32,
                          offset=72).astype(np.int64).reshape(11,32,32)
    h = np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    local = [(int(h[i,i]),int(h[i,16+i]),int(h[16+i,i]),int(h[16+i,16+i]))
             for i in range(16)]
    assert all(a*d-b*c==2 for a,b,c,d in local)
    inverse = [(a,c,b,d) for a,b,c,d in local]
    controls = []
    values = {}
    for index in (13,16,18):
        entry = entries[index]
        path = ROOT/entry["path"]
        assert sha(path)==entry["sha256"]
        formal = read_formal(path,entry["formal_support"])
        split_num = transform(formal,inverse,entry["radical_degree"])
        assert all(value%2==0 for value in split_num.values())
        split = {mask:value//2 for mask,value in split_num.items() if value}
        expanded = transform(split,local)
        divisor = 1<<(entry["formal_degree"]//2)
        assert all(value%divisor==0 for value in expanded.values())
        unit = {mask:value//divisor for mask,value in expanded.items() if value}
        total=hits=0
        mutation_delta=None
        for mask,coefficient in unit.items():
            action,state=fock.direct_term_action(mask,32768)
            if state==2 and action:
                total-=660*coefficient*action
                hits+=1
                if mutation_delta is None:
                    mutation_delta=-660*coefficient*action
        assert total==expected[index] and hits and mutation_delta
        values[index]=total
        controls.append({"source_index":index,"formal_support":len(formal),
                         "split_support":len(split),"unit_support":len(unit),
                         "direct_chevalley_row_hits":hits,"input_output":[0,2],
                         "exact_full_pbw_value":total,
                         "one_record_doubling_delta":mutation_delta})
        del formal,split_num,split,expanded,unit
        gc.collect()
    pivot_row={i:v for i,v in zip(pivot["source_pivot_indices"],pivot["pivot_channel_rows"][0])}
    all21={i:expected[i] for i in expected}
    assert len(all21)==21
    assert all21[13]==values[13] and all21[16]==values[16] and all21[18]==values[18]
    branches={}
    for sign in ("plus","minus"):
        vector=[Fraction(value) for value in basis["branches"][sign]["remaining_full38_source_basis"][1]]
        nonzero=[i for i in all21 if vector[i]]
        assert set(nonzero)==set(pivot_row)|{13,16,18}
        nine=sum(Fraction(pivot_row[i])*vector[i] for i in pivot_row)
        omitted=sum(Fraction(values[i])*vector[i] for i in values)
        assert nine==Fraction(334098631184969830400000,743771309057)
        assert omitted==-nine
        assert sum(Fraction(all21[i])*vector[i] for i in all21)==0
        branches[sign]={"selected11_source_basis_column":1,
                        "all21_source_channels_accounted_for":True,
                        "nonzero_source_channel_indices":sorted(nonzero),
                        "nine_pivot_physical_contribution":str(nine),
                        "three_omitted_direct_physical_contribution":str(omitted),
                        "complete_input0_output2_response":"0"}
    report={"schema":"p06-grade10-h12-full21-omitted-channel-canary-independent-v1",
            "passed":True,"omitted_channel_replays":controls,"branches":branches,
            "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in
                            (CACHE,FULL,PIVOT,BASIS,GAMMA,fock.PBW,
                             *(ROOT/entries[i]["path"] for i in (13,16,18)))},
            "scope":"Direct formal-to-split-to-unit transport and direct Chevalley physical input0 to output2 replay for omitted h12 channels13,16,18, with a one-record mutation. Together with the previously independently replayed nine pivot channels and exact selected11 basis coefficients, this reconstructs the complete21-channel response on one selected11 source basis vector and confirms cancellation. Other ten source basis vectors and full operator rank remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":
    main()
