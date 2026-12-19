#!/usr/bin/env python3
"""Independent sparse dual-rotor rows for both q1 theta16 h8 sources."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
from p06_grade14_h4_three_source_independent_audit import right_charge, word_action

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = BASE / "actual-image-curvature-fourform-grade14-h8-q1-dual-target-probe.json"
JETS = BASE / "actual-image-curvature-fourform-grade14-q1-h8-filtered-jets.json"
CPP = ROOT / "scripts/offshell11/p06_grade14_h8_q1_dual_selected_independent.cpp"
OUT = BASE / "actual-image-curvature-fourform-grade14-h8-q1-dual-selected-independent-audit.json"
ROWS = ((2452, 1641), (5737, 5739), (54817, 26898))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, magic, values):
    path.write_bytes(magic + struct.pack("<I", len(values)) + b"".join(
        struct.pack("<Iq", mask, coeff) for mask, coeff in sorted(values.items())))


def allowed_masks(source, target):
    difference = source ^ target
    changed = difference.bit_count()
    if changed > 16 or (16 - changed) % 2:
        return
    fixed = 0
    equal = []
    for mode in range(16):
        bit = 1 << mode
        if difference & bit:
            fixed |= 1 << (mode if source & bit else 31 - mode)
        else:
            equal.append(mode)
    for chosen in itertools.combinations(equal, (16 - changed) // 2):
        mask = fixed
        for mode in chosen:
            mask |= (1 << mode) | (1 << (31 - mode))
        yield mask


def main():
    primary = json.loads(PRIMARY.read_text())
    jets = json.loads(JETS.read_text())
    assert primary["passed"] and jets["passed"]
    source_paths = [ROOT / entry["payload"] for entry in jets["entries"]]
    assert all(sha(path) == entry["payload_sha256"] for path, entry in zip(source_paths, jets["entries"]))
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    reverse = {out: [] for _, out in ROWS}
    for index, state in enumerate(states):
        for j in range(sizes[index]):
            position = starts[index] + j
            output = states[position]
            if output not in reverse:
                continue
            raw = matrix[offsets[index] + j]
            assert raw % 256 == 0
            coefficient = raw // 256 + (660 if index == position else 0)
            if coefficient:
                reverse[output].append((state, coefficient))
    for values in reverse.values():
        values.sort()
        assert len(values) == 2

    gamma_blob = fock.GAMMA.read_bytes()
    gamma = np.frombuffer(gamma_blob, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    transpose = h.T
    options = []
    for j in range(32):
        entries = [(i, int(transpose[i, j])) for i in range(32) if transpose[i, j]]
        assert len(entries) == 2 and entries[0][0] < 16 <= entries[1][0]
        options.extend((*entries[0], *entries[1]))

    entries = []
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        exe = tmp / "independent_dual"
        subprocess.run(["c++", "-O3", "-std=c++17", str(CPP), "-o", str(exe)], check=True)
        options_path = tmp / "options.bin"
        options_path.write_bytes(struct.pack("<128i", *options))
        for inp, out in ROWS:
            functional = defaultdict(int)
            for source, right in right_charge(inp).items():
                for target, left in reverse[out]:
                    for mask in allowed_masks(source, target):
                        factor, produced = word_action(mask, source)
                        if factor and produced == target:
                            functional[mask] += right * left * factor
            functional = {mask: value for mask, value in functional.items() if value}
            input_path = tmp / f"row_{inp}.bin"
            write(input_path, b"P06F14I1", functional)
            result = subprocess.run([str(exe), str(input_path), str(options_path),
                                     *(str(path) for path in source_paths)],
                                    check=True, capture_output=True, text=True)
            values = [int(x) for x in result.stdout.split()]
            assert len(values) == 2
            saved = next(row for row in primary["rows"] if row["input"] == inp and row["output"] == out)
            assert sha(input_path) == saved["functional_sha256"]
            assert saved["values"] == values
            assert saved["unit_mask_functional_support"] == len(functional)
            entries.append({"input": inp, "output": out, "values": values,
                            "reverse_row": reverse[out],
                            "unit_mask_functional_support": len(functional),
                            "functional_sha256": sha(input_path)})
            print(inp, out, values, flush=True)
    report = {
        "schema": "p06-grade14-h8-q1-dual-selected-independent-audit-v1",
        "passed": True,
        "rows": entries,
        "method": "Independent right-Q and full PBW reverse-row construction, literal Clifford-word functional, and separate C++ 16-mode exterior transpose rotor with N8 filter; exact /256 division.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRIMARY, JETS, CPP, fock.PBW, fock.GAMMA, *source_paths)},
        "scope": "Three selected q1 h8 target rows only. Geometric global rank and h7 correction require separate certificates.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
