#!/usr/bin/env python3
"""Bounded all-output-charge h14 target stream from one source-guided channel."""

import hashlib
import json
import struct
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
JET = BASE / "actual-image-curvature-fourform-grade10-h14-actual-source-jets-on-h12-kernel-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
PBW = fock.PBW
OPTIONS = BASE / "actual-image-curvature-fourform-grade14-h6-forward-options.bin"
ROTOR = ROOT / "results/p06_grade14_filtered_rotor_generic"
OUT = BASE / "actual-image-curvature-fourform-grade10-h14-idx4-full-output-stream-v1.json"
UNIT = BASE / "actual-image-curvature-fourform-grade10-h14-idx4-unit-v1.bin"
INPUTS = (0, 1, 2452, 27031, 54817)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, magic, records):
    path.write_bytes(magic + struct.pack("<I", len(records)) + b"".join(
        struct.pack("<Iq", mask, value) for mask, value in sorted(records.items())))


def read(path):
    blob = path.read_bytes()
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))


def full_pbw(after, pbw, inverse):
    states, starts, sizes, offsets, matrix = pbw
    out = defaultdict(int)
    for state, coefficient in after.items():
        index = inverse[state]
        for j in range(sizes[index]):
            output_index = starts[index] + j
            raw = matrix[offsets[index] + j]
            assert raw % 256 == 0
            value = raw // 256 + (660 if output_index == index else 0)
            if value:
                out[states[output_index]] += coefficient * value
    return {state: value for state, value in out.items() if value}


def output_hash(records):
    digest = hashlib.sha256()
    for state, value in sorted(records.items()):
        digest.update(str(state).encode() + b":" + str(value).encode() + b"\n")
    return digest.hexdigest()


def main():
    assert not OUT.exists() and not UNIT.exists()
    manifest = json.loads(MANIFEST.read_text())
    jet = json.loads(JET.read_text())
    assert manifest["passed"] and jet["passed"]
    item = manifest["ordered_columns"][4]
    degree = item["formal_degree"]
    entry = next(x for x in jet["active_h14_sources"] if x["source_index"] == 4)
    assert entry["radical_degree"] == 10
    gamma_blob = GAMMA.read_bytes()
    gamma = np.frombuffer(gamma_blob, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    local = [(int(h[i, i]), int(h[16 + i, i]), int(h[i, 16 + i]), int(h[16 + i, 16 + i]))
             for i in range(16)]
    formal = formal_source(item)
    split = transform(formal, local, 10)
    assert all(value % 2 == 0 for value in split.values())
    split = {mask: value // 2 for mask, value in split.items() if value}
    assert len(split) == entry["filtered_split_support"] == 155196
    digest = hashlib.sha256()
    for mask, value in sorted(split.items()):
        digest.update(struct.pack("<Iq", mask, value))
    assert digest.hexdigest() == entry["split_sha256"]
    with tempfile.TemporaryDirectory(prefix="p06-g10-h14-forward-") as temp:
        source = Path(temp) / "split.bin"
        numerator = Path(temp) / "unit-numerator.bin"
        write(source, b"P06H14J1", split)
        subprocess.run([str(ROTOR), str(source), str(OPTIONS), str(numerator), "-1"],
                       check=True, capture_output=True, text=True)
        expanded = read(numerator)
    divisor = 1 << (degree // 2)
    assert all(value % divisor == 0 for value in expanded.values())
    unit = {mask: value // divisor for mask, value in expanded.items() if value}
    write(UNIT, b"P06F14O1", unit)
    prepared = fock.terms(sorted(unit.items()))
    pbw = fock.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    assert len(inverse) == 65536
    entries = []
    for input_state in INPUTS:
        right = right_q.right_charge_input(input_state)
        after = defaultdict(int)
        for state, factor in right.items():
            for output_state, value in fock.source_action(state, prepared).items():
                after[output_state] += factor * value
        after = {state: value for state, value in after.items() if value}
        full = full_pbw(after, pbw, inverse)
        charges = Counter(abs(fock.charge(state)) for state in full)
        entry_out = {
            "input": input_state,
            "right_q": sorted(right.items()),
            "after_t_nonzero": len(after),
            "all_output_nonzero": len(full),
            "all_output_sha256": output_hash(full),
            "absolute_charge_histogram": {str(key): value for key, value in sorted(charges.items())},
            "largest_output_cells": [[state, value] for state, value in sorted(full.items(),
                                                                                key=lambda kv: (-abs(kv[1]), kv[0]))[:24]],
        }
        entries.append(entry_out)
        print(input_state, len(after), len(full), entry_out["absolute_charge_histogram"], flush=True)
    report = {
        "schema": "p06-grade10-h14-idx4-full-output-stream-v1",
        "passed": True,
        "source_index": 4,
        "split_support": len(split),
        "unit_support": len(unit),
        "unit_payload": str(UNIT.relative_to(ROOT)),
        "unit_payload_sha256": sha(UNIT),
        "sampled_inputs": list(INPUTS),
        "entries": entries,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (MANIFEST, JET, GAMMA, PBW, OPTIONS, ROTOR)},
        "scope": "Exact unfiltered all-output-charge Fhat*T*right-Q stream on five literal inputs for the h14 source index4. This is one source channel only, not the selected11 source basis, full all-input target, ambient correction quotient, or selector gate. Sorted full-output hashes and charge histograms include every nonzero Fock output without the charge-six filter.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
