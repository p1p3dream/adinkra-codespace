#!/usr/bin/env python3
"""Bounded raw N0 ambient image quotient on all h1 input-zero source outputs."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as join_api
from p06_grade10_h14_idx4_full_output_stream_v1 import full_pbw, output_hash


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
TARGET = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-input0-full-output-v1.json"
UNIT = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-unit-numerator-v1.bin"
SOURCE = P06 / "actual-image-selector-n0-total768-highest-physical-sources.json"
CHARACTER = P06 / "actual-image-selector-n0-ambient-total768-independent-character.json"
OUT = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-input0-n0-raw-response-matrix-v2.json"
MATRIX = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-input0-n0-raw-response-matrix-v2.bin"
PRIMES = (1000003, 1000033)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mul(x, y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def modular_rank(columns, p):
    pivots = {}
    for column in columns:
        row = [x % p for x in column]
        for pivot, vector in pivots.items():
            factor = row[pivot]
            if factor:
                row = [(x-factor*y) % p for x,y in zip(row,vector)]
        pivot = next((i for i,value in enumerate(row) if value), None)
        if pivot is not None:
            scale = pow(row[pivot], -1, p)
            pivots[pivot] = [(x*scale) % p for x in row]
    return len(pivots), sorted(pivots)


def main():
    assert not OUT.exists() and not MATRIX.exists()
    target, source, character = [json.loads(path.read_text()) for path in (TARGET,SOURCE,CHARACTER)]
    assert all(x["passed"] for x in (target,source,character))
    assert character["total_multiplicity"] == 2
    assert {x["sector"] for x in source["entries"]} == {"84x128","128x84"}
    blob = UNIT.read_bytes()
    assert blob[:8] == b"P06H8U01"
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12+12*n and n == target["unit_numerator_support"]
    unit = dict(struct.iter_unpack("<Iq",blob[12:]))
    pbw = fock.load_pbw()
    right = right_q.right_charge_input(0)
    assert right == {32768:-1}
    prepared = fock.terms(sorted(unit.items()))
    after = defaultdict(int)
    for state,factor in right.items():
        for output,value in fock.source_action(state,prepared).items():
            after[output] += factor*value
    full = full_pbw({k:v for k,v in after.items() if v},pbw,{s:i for i,s in enumerate(pbw[0])})
    assert len(full) == target["full_output_support"] == 36
    assert output_hash(full) == target["full_output_numerator_sha256"]
    assert all(v % target["full_output_denominator"] == 0 for v in full.values())
    states = sorted(full)
    h = rotor_api.load_h()
    split_input = inverse_api.inverse_phys(0,h)
    denominator = {w.denominator for w in split_input.values()}
    assert denominator == {65536} and len(split_input) == 256
    input_integer = {(a,r):int(w*65536) for (a,r),w in split_input.items()}
    _,join = join_api.read_join()
    physical_left = range(44,256)
    right_by_active = {}
    for a,r in input_integer:
        if a in right_by_active: continue
        right_by_active[a] = [(index,value) for index in physical_left
                              if (value:=join[index].get(a^255))]
    cols = {}
    reverse_supports = []
    for j,output in enumerate(states):
        index = {s:i for i,s in enumerate(pbw[0])}[output]
        reverse = []
        for i,state in enumerate(pbw[0]):
            pos = index-pbw[1][i]
            if not 0 <= pos < pbw[2][i]: continue
            raw = pbw[4][pbw[3][i]+pos]
            assert raw % 256 == 0
            factor = raw//256+(660 if i==index else 0)
            if factor: reverse.append((state,factor))
        assert reverse == [(output,660)]
        reverse_supports.append(len(reverse))
        output_basis = {}
        for label in rotor_api.candidate_split_labels(output):
            value = physical.physical_basis(*label,h).get(output,0)
            if value: output_basis[label] = 660*value
        left_by_radical = defaultdict(dict)
        for (active,radical),value in output_basis.items():
            for l in physical_left:
                z = join[l].get(active)
                if z:
                    old = left_by_radical[radical].get(l,(0,0))
                    left_by_radical[radical][l] = (old[0]+value*z[0],old[1]+value*z[1])
        for (active,radical),weight in input_integer.items():
            left = left_by_radical.get(radical,{})
            if not left: continue
            right = right_by_active[active]
            phase = -1 if (active&0xaa).bit_count()%2 else 1
            for l,L in left.items():
                for r,R in right:
                    if not ((44<=l<128<=r<256) or (44<=r<128<=l<256)):
                        continue
                    re,im = mul(L,R)
                    vector = cols.setdefault((l,r),[0]*72)
                    vector[j] += weight*phase*re
                    vector[36+j] += weight*phase*im
        print(j+1,len(states),output,len(cols),flush=True)
    assert len(cols) <= 2*84*128
    nonzero = [(l,r,v) for (l,r),v in sorted(cols.items()) if any(v)]
    with MATRIX.open("wb") as output:
        output.write(b"P06N0M02"+struct.pack("<I",len(nonzero)))
        for l,r,v in nonzero:
            assert all(-(1<<63)<=x<(1<<63) for x in v)
            output.write(struct.pack("<HH"+"q"*72,l,r,*v))
    columns = [v for _,_,v in nonzero]
    complex_columns = columns + [[-v[36+i] for i in range(36)]+v[:36] for v in columns]
    source_vector = [full[state]//target["full_output_denominator"] for state in states]+[0]*36
    ranks = {}
    for prime in PRIMES:
        ambient,pivots = modular_rank(complex_columns,prime)
        joint,joint_pivots = modular_rank(complex_columns+[source_vector],prime)
        ranks[str(prime)] = {"ambient_raw_rank":ambient,"with_source_rank":joint,
                             "ambient_pivots":pivots,"joint_pivots":joint_pivots}
    result = {
        "schema":"p06-grade8-q6-theta20-40010-h1-input0-n0-raw-response-matrix-v2",
        "passed":True,
        "source_index":28,
        "literal_input":0,
        "source_output_states":states,
        "source_output_normalized_values":source_vector[:36],
        "pbw_reverse_supports":reverse_supports,
        "raw_physical_sector_dimensions":{"84x128":84*128,"128x84":128*84},
        "nonzero_raw_physical_tensor_columns":len(columns),
        "complex_coefficient_columns":len(complex_columns),
        "raw_response_matrix_payload":str(MATRIX.relative_to(ROOT)),
        "raw_response_matrix_sha256":sha(MATRIX),
        "modular_ranks":ranks,
        "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in
                         (TARGET,UNIT,SOURCE,CHARACTER,fock.PBW,join_api.JOIN,rotor_api.GAMMA)},
        "scope":"Read-only-style source-guided preflight saved as a receipt. It spans the entire raw physical 84x128 plus128x84 tensor sectors on the 36 input-zero source-output coordinates, broader than the type768 ambient correction. If the source adds rank it is outside the true correction image; equal rank is inconclusive. No selector reduction or family verdict follows solely from modular equality.",
    }
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),ranks,flush=True)


if __name__ == "__main__":main()
