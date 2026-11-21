#!/usr/bin/env python3
"""Exact type768 N0 ambient quotient on the unique grade-eight h1 input-zero jet."""

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_type768_physical_source as physical
import p06_selector_n1_84_left16_right84_unit_rows as wedge
from p06_grade10_full38_post_h4_intersection import rank


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
MODULE = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-type768-target-weight-module-v2.json"
RAW = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-input0-n0-raw-response-matrix-v2.json"
SOURCE = P06 / "actual-image-selector-n0-total768-highest-physical-sources.json"
PHASE = P06 / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-type768-input0-quotient-v2.json"
PRIMES = (1000003,1000033,2147483647)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def records(state, sector, phase, inverse, triples):
    result = defaultdict(complex)
    for t0,t1,t2,v,a,c in state:
        for form,w in wedge.wedge_records((t0,t1,t2),triples).items():
            for j,z in physical.vector_numerators(v):
                if j >= 8: continue
                for alpha in range(16):
                    spinor = inverse[16+alpha,a]
                    if not spinor: continue
                    value = c*phase[a]*w*z*spinor
                    key = (form,128+16*j+alpha) if sector == "84x128" else (128+16*j+alpha,form)
                    result[key] += value
    return {key:physical.gaussian(value) for key,value in result.items() if value}


def main():
    assert not OUT.exists()
    module,raw,source,phases = [json.loads(path.read_text()) for path in (MODULE,RAW,SOURCE,PHASE)]
    assert all(x["passed"] for x in (module,raw,source))
    assert phases["physical_type768_multiplicity"] == 2
    assert module["dimension_per_sector"] == 768
    assert module["target_weight"] == [-1,-1,-1,1]
    assert module["target_weight_multiplicity_per_sector"] == 12
    assert len(raw["source_output_states"]) == 36
    phase = phases["abstract_spinor_phase_from_physical"]
    joined = np.frombuffer(physical.JOIN.read_bytes(),dtype="<i8",count=2048,offset=176).reshape(32,32,2)
    inverse = joined[:,:,0]+1j*joined[:,:,1]
    triples = {t:i for i,t in enumerate(itertools.combinations(range(9),3))}
    highest = [[*t,v,a,c] for t,v,a,c in source["entries"][0]["highest_seed"]]
    for entry in source["entries"]:
        actual = records(highest,entry["sector"],phase,inverse,triples)
        expected = {(l,r):(re,im) for l,r,re,im in entry["typed_free_records"]}
        assert actual == expected
    matrix_path = ROOT / raw["raw_response_matrix_payload"]
    assert sha(matrix_path) == raw["raw_response_matrix_sha256"]
    blob = matrix_path.read_bytes()
    assert blob[:8] == b"P06N0M02"
    count = struct.unpack_from("<I",blob,8)[0]
    assert len(blob) == 12+count*(4+72*8)
    matrix = {}
    for i in range(count):
        record = struct.unpack_from("<HH"+"q"*72,blob,12+i*(4+72*8))
        matrix[(record[0],record[1])] = record[2:]
    assert len(matrix) == raw["nonzero_raw_physical_tensor_columns"] == 2688
    ambient = []
    details = []
    for sector in ("84x128","128x84"):
        for index,state in enumerate(module["target_weight_states"]):
            physical_records = records(state,sector,phase,inverse,triples)
            vector = [0]*72
            for pair,(re,im) in physical_records.items():
                response = matrix.get(pair)
                if response is None: continue
                for j in range(36):
                    vector[j] += re*response[j]-im*response[36+j]
                    vector[36+j] += re*response[36+j]+im*response[j]
            assert any(vector)
            ambient.append(vector)
            ambient.append([-vector[36+j] for j in range(36)]+vector[:36])
            details.append({"sector":sector,"weight_basis_index":index,
                            "physical_free_records":len(physical_records),
                            "response_nonzero_coordinates":sum(bool(x) for x in vector)})
    assert len(ambient) == 48
    zero_literal_outputs = [raw["source_output_states"][j] for j in range(36)
                            if all(vector[j] == vector[36+j] == 0 for vector in ambient)]
    print("type768-clean literal outputs",zero_literal_outputs,flush=True)
    source_vector = raw["source_output_normalized_values"]+[0]*36
    exact_ambient_rank = rank(ambient,72)
    exact_joint_rank = rank(ambient+[source_vector],72)
    assert exact_joint_rank in (exact_ambient_rank,exact_ambient_rank+1)
    result = {
        "schema":"p06-grade8-q6-h1-n0-type768-input0-quotient-v2",
        "passed":True,
        "source_index":28,
        "literal_input":0,
        "source_output_states":raw["source_output_states"],
        "source_output_weight":[1,1,1,-1],
        "ambient_abstract_weight":[-1,-1,-1,1],
        "ambient_type768_complex_columns":24,
        "ambient_type768_real_columns":48,
        "ambient_exact_rank_on_36_complex_outputs":exact_ambient_rank,
        "with_source_exact_rank":exact_joint_rank,
        "source_outside_type768_input0_image":exact_joint_rank > exact_ambient_rank,
        "column_details":details,
        "type768_clean_literal_outputs":zero_literal_outputs,
        "highest_record_calibration_both_sectors":True,
        "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in
                         (MODULE,RAW,matrix_path,SOURCE,PHASE,physical.JOIN,physical.PHYS,physical.REPS)},
        "scope":"Exact real-linear rank of the complete target-weight N0 type768 ambient image on all 36 input-zero full-PBW output coordinates of the unique h1 source. Two physical sector copies and both complex coefficient directions are included. A rank increase gives a necessary h1 obstruction; equal rank is input-zero inconclusive. C-sigma projection and other inputs remain separate.",
    }
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),exact_ambient_rank,exact_joint_rank,flush=True)


if __name__ == "__main__":main()
