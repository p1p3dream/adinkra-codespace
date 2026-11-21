#!/usr/bin/env python3
"""Independent direct-monomial seven-source h6 row0-to872 replay."""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import struct

import numpy as np

import p06_grade24_h3_f1_probe as fock
from p06_grade14_h8_q1_dual_target_probe import read
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step
from p06_grade12_h15_h17_pair_rotor_independent_audit import selected_radical
from p06_grade10_selected8_h4_fulloutput_independent_v1 import factorized_unit_numerator
from p06_grade20_q3_h3_selector_span import exterior_transform

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade10-h6-row0-872-source-independent-v1.json"
assert not OUT.exists()

def sha(path):
    return sha256(path.read_bytes()).hexdigest()

def load(path, magic):
    blob = path.read_bytes()
    assert blob[:8] == magic
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * k) for k in range(count))

source_path = BASE / "actual-image-curvature-fourform-grade10-q3-theta16-primitive-sources.json"
source = json.loads(source_path.read_text())
primitive_path = BASE / "actual-image-curvature-fourform-grade10-h6-q3-four-input0-allcharge-v2.json"
primitive = json.loads(primitive_path.read_text())
dressed_path = BASE / "actual-image-curvature-fourform-grade10-h6-input0-dressed-three-allcharge-v1.json"
dressed = json.loads(dressed_path.read_text())
baseline_path = BASE / "actual-image-curvature-fourform-grade10-h6-h8-corrected-joint-six-row-binder-v1.json"
baseline = json.loads(baseline_path.read_text())
assert all(item["passed"] for item in (source, primitive, dressed, baseline))

gb = fock.GAMMA.read_bytes()
assert gb[:8] == b"SQPGATE1"
gamma = np.frombuffer(gb, dtype="<i2", count=11*32*32, offset=72).astype(np.int64).reshape(11,32,32)
rotor = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
local = [(int(rotor[i,i]), int(rotor[i,16+i]), int(rotor[16+i,i]), int(rotor[16+i,16+i])) for i in range(16)]
signs = [int(rotor[16+i,i]) for i in range(16)]
assert all(a == d == 1 and b == -c and abs(c) == 1 for a,b,c,d in local)

states, starts, sizes, offsets, matrix = fock.load_pbw()
inverse = {state:i for i,state in enumerate(states)}
target = 872
pbw_reverse = {}
column = inverse[target]
for row,state in enumerate(states):
    j = column-starts[row]
    if 0 <= j < sizes[row]:
        raw = matrix[offsets[row]+j]
        assert raw % 256 == 0
        factor = raw//256 + (660 if row == column else 0)
        if factor:
            pbw_reverse[state] = factor
assert pbw_reverse == {872:660}

paths = [source_path, primitive_path, dressed_path, baseline_path, fock.GAMMA, fock.PBW]
unit_sources = []
provenance = []
for index, entry in enumerate(source["entries"], start=4):
    path = ROOT / entry["payload"]
    assert sha(path) == entry["payload_sha256"]
    theta = reconstruct(read(path, b"P06PSGH1"), 16, -1)
    for root in (2,1,0):
        theta = source_step(theta, root, False)
    formal = formal_from_theta(theta, 16)
    meta, numerator = selected_radical(formal, 6, signs, materialize=True)
    assert numerator and all(value % 2 == 0 for value in numerator.values())
    split = {m:v//2 for m,v in numerator.items() if v}
    unit, groups = factorized_unit_numerator(split, local)
    unit_sources.append((unit,256))
    provenance.append({"source_index":index,"formal_terms":len(formal),"split_terms":len(split),"unit_terms":len(unit),"source_sha256":sha(path),"pair_groups":groups})
    paths.append(path)

for index,copy in ((22,1),(23,3)):
    path = BASE / f"actual-image-curvature-fourform-grade14-q3-20100-copy{copy}-common-h4-forward-numerator.bin"
    numerator = load(path,b"P06F14O1")
    assert all(v%64==0 for v in numerator.values())
    unit = {m:v//64 for m,v in numerator.items()}
    unit_sources.append((unit,1))
    provenance.append({"source_index":index,"unit_terms":len(unit),"source_sha256":sha(path),"unit_divisor":64})
    paths.append(path)

split_path = BASE / "actual-image-curvature-fourform-grade18-q3-20100-common-h2-split.bin"
split = load(split_path,b"P06H18J1")
unit = exterior_transform(split,rotor,16)
unit_sources.append((unit,1))
provenance.append({"source_index":32,"split_terms":len(split),"unit_terms":len(unit),"source_sha256":sha(split_path)})
paths.append(split_path)

values=[]; hits=[]
for unit, divisor in unit_sources:
    total=0; count=0
    for mask, coefficient in unit.items():
        step, intermediate = fock.direct_term_action(mask,32768)
        if step and intermediate in pbw_reverse:
            total -= coefficient*step*pbw_reverse[intermediate]
            count += 1
    assert total % divisor == 0
    values.append(total//divisor)
    hits.append(count)
assert values == [0,0,0,0,3294720,-26357760,-6589440]
assert [dict(channel["full_fhat_outputs"]).get(target,0) for channel in primitive["source_channels"]] == values[:4]
assert next(row[1:] for row in dressed["output_rows"] if row[0]==target) == values[4:]
indices=[4,5,6,7,22,23,32]
branches={}
for sign in ("plus","minus"):
    basis=[[Fraction(x) for x in row] for row in baseline["branches"][sign]["corrected_full38_source_basis"]]
    assert len(basis)==16 and all(len(row)==38 for row in basis)
    response=[sum(values[k]*vector[indices[k]] for k in range(7)) for vector in basis]
    assert any(response)
    branches[sign]={"response_on_corrected16":[str(x) for x in response],"rank":1}

receipt={"schema":"p06-grade10-h6-row0-872-source-independent-v1","passed":True,
         "literal_row":[0,872],"source_indices":indices,"seven_source_values":values,
         "direct_monomial_pbw_hits":hits,"pbw_reverse":pbw_reverse,
         "source_provenance":provenance,"branches":branches,
         "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in paths},
         "scope":"Independent formal-to-filtered split and split-to-unit two-rotor reconstruction of all four primitive sources, archived dressed source reconstruction, direct monomial right-Q and full PBW reverse for the literal row. Raw source rank only; h5 ambient corrections are separate."}
OUT.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
print(OUT,sha(OUT),values,hits)
