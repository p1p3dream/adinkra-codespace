#!/usr/bin/env python3
"""Full literal-input-zero height-two source response preflight."""

import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import transform
from p06_grade10_h14_idx4_full_output_stream_v1 import full_pbw
from p06_grade14_h8_q1_dual_target_probe import read
from p06_grade6_full56_allcharge_remote_rank_v1 import modular_add

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
JETS = P06 / "actual-image-curvature-fourform-grade6-h2-first-jets-v2.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-h2-input0-full-output-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    jets = json.loads(JETS.read_text())
    assert jets["passed"] and jets["h2_possible_indices"] == [25,26,27,43]
    blob = fock.GAMMA.read_bytes()
    assert blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(blob,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    h = np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    local = [(int(h[i,i]),int(h[i,16+i]),int(h[16+i,i]),int(h[16+i,16+i]))
             for i in range(16)]
    pbw = fock.load_pbw()
    inverse = {state:i for i,state in enumerate(pbw[0])}
    right = right_q.right_charge_input(0)
    assert right == {32768:-1}
    responses, records = {}, []
    bindings = {str(path.relative_to(ROOT)):sha(path)
                for path in (JETS,fock.GAMMA,fock.PBW)}
    for item in jets["records"]:
        index = item["index"]
        path = ROOT / item["jet_payload"]
        assert sha(path) == item["jet_payload_sha256"]
        split = read(path,b"P06H06J1")
        unit = transform(split,local)
        assert unit
        prepared = fock.terms(sorted(unit.items()))
        after = defaultdict(int)
        for state,factor in right.items():
            for output,value in fock.source_action(state,prepared).items():
                after[output] += factor*value
        after = {state:value for state,value in after.items() if value}
        full = full_pbw(after,pbw,inverse)
        degree = 32-item["theta"]
        denominator = 1<<(degree//2)
        response = full
        responses[index] = response
        records.append({"index":index,"formal_degree":degree,
                        "radical_degree":item["radical_degree"],
                        "unit_numerator_terms":len(unit),
                        "after_source_terms":len(after),
                        "full_output_terms":len(response),
                        "denominator":denominator,
                        "full_output_gcd":math.gcd(*response.values()) if response else 0,
                        "full_output":[[state,value] for state,value in sorted(response.items())]})
        bindings[str(path.relative_to(ROOT))] = sha(path)
        print(index,len(unit),len(response),flush=True)
    basis = {prime:{} for prime in (1000000007,2147483647)}
    witnesses = []
    for output in sorted(set().union(*(set(response) for response in responses.values()))):
        row = [responses[index].get(output,0) for index in (25,26,27,43)]
        changes = [modular_add(row,basis[prime],prime) for prime in basis]
        assert changes[0] == changes[1]
        if changes[0]:
            witnesses.append({"input":0,"output":output,"four_source_values":row})
    assert all(len(value)==len(witnesses) for value in basis.values())
    report = {"schema":"p06-grade6-h2-input0-full-output-v1","passed":True,
              "source_indices":[25,26,27,43],"literal_input":0,
              "right_q":{str(key):value for key,value in right.items()},
              "input0_source_rank_two_primes":{str(prime):len(value)
                                               for prime,value in basis.items()},
              "rank_witnesses":witnesses,"records":records,
              "input_sha256":bindings,
              "scope":"Exact full-charge input-zero height-two Fhat source numerators for the four first-height channels. Each column carries its recorded rotor denominator; column rescaling does not change rank. These are not necessary selector equations until the preceding N1 ambient response is excluded or quotiented."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),len(witnesses),witnesses,flush=True)


if __name__ == "__main__":
    main()
