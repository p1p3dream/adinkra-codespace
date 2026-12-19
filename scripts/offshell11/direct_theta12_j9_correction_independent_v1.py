#!/usr/bin/env python3
"""Independent signed-complement j9 correction rank and forward cell."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
from direct_theta12_j6_fixed2_backspill_independent_v1 import forward_cell,rat

BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
OUT=BASE/"theta12_j9_correction_independent_v1.json"


def digest(path):return sha256(path.read_bytes()).hexdigest()
def read(name):return json.loads((BASE/name).read_text())


def rank_mod(rows,prime):
    pivots={}
    for row in rows:
        vector={i:rat(value).numerator*pow(rat(value).denominator,-1,prime)%prime
                for i,value in enumerate(row) if rat(value)}
        while vector:
            index=min(vector)
            if index not in pivots:
                inv=pow(vector[index],-1,prime)
                pivots[index]={i:value*inv%prime for i,value in vector.items()}
                break
            factor=vector[index]
            for i,value in pivots[index].items():
                updated=(vector.get(i,0)-factor*value)%prime
                if updated:vector[i]=updated
                else:vector.pop(i,None)
    return len(pivots)


def main():
    assert not OUT.exists()
    preflight_path=BASE/"theta12_j9_correction_preflight_v1.json"
    preflight=read(preflight_path.name)
    assert preflight["passed"] and digest(preflight_path)=="a86fd877810210226485abf53c386839d6de1f530cface7503197d4db40a64dc"
    for relative,expected in preflight["bindings"].items():
        assert digest(ROOT/relative)==expected
    labels=[tuple(item) for item in preflight["source_labels"]]
    assert len(labels)==len(set(labels))==110
    assert all(label[0] in (9,10) for label in labels)
    assert len(preflight["rows"])==120 and all(len(row)==110 for row in preflight["rows"])
    assert all(not any(rat(value) for value in preflight["rows"][index])
               for index in range(1,120,2))
    ranks={str(prime):rank_mod(preflight["rows"],prime)
           for prime in (65521,65537,65539)}
    assert ranks==preflight["modular_ranks"]=={"65521":60,"65537":60,"65539":60}
    original=read("theta12_source_highest_fast_k3_84.json")["basis"][0]
    seed=[[active,radical,-rat(coefficient)] for radical,active,coefficient in original]
    assert len(seed)==1386
    spinor,_=old.source_maps()
    w=json.loads(batch.W.read_text())
    _,action=batch.probe.actions()
    paction={rho:(beta,sign) for beta,rho,sign in
             read("theta12_lift_preflight.json")["momentum_active_spinor_entries"]}
    target=preflight["target_rows"][0]
    response,records,hits,first=forward_cell(seed,"84","84n",9,"d0",
                                              target,spinor,action,w,paction)
    index=labels.index((9,"84","84n",0))
    expected=[rat(value) for value in (preflight["rows"][0][index],
                                        preflight["rows"][1][index])]
    assert response==expected==[Fraction(38720),Fraction(0)]
    assert first and any(Fraction(value) for value in first["one_record_doubling_delta"])
    report={"schema":"direct-theta12-j9-correction-independent-v1","passed":True,
            "target_real_rows":120,"correction_channels":110,
            "modular_ranks":ranks,"odd_imaginary_rows_zero":True,
            "signed_k3_to_k9_complement_seed_terms":len(seed),
            "original_forward_k9_84n_copy0_j9_row0_response":[str(x) for x in response],
            "physical_transport_records":records,"action_hits":hits,
            "positive_one_record_mutation":first,
            "input_sha256":{str(path.relative_to(ROOT)):digest(path) for path in
                            (preflight_path,BASE/"theta12_source_highest_fast_k3_84.json",
                             BASE/"theta11_pair_j2_16.json",batch.W,batch.PHASE,batch.probe.ACTIONS)},
            "scope":"Full selected invariant j9 correction rank lower bound at three primes and one original-forward signed-complement physical cell. No prior j<=8 preservation, j10/j11 spill resolution, or full lift claim."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":main()
