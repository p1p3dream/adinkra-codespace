#!/usr/bin/env python3
"""Selected split-cell witnesses for full h12 source-jet rank on 14D."""

import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path

import numpy as np

from p06_grade10_full38_post_h4_intersection import rank
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
CACHE = BASE / "actual-image-curvature-fourform-grade10-h12-formal-source-cache-v1.json"
BINDER = BASE / "actual-image-curvature-fourform-grade10-h12-row0-2-necessary-binder-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-actual-jet-rank-selected14-v1.json"
PIVOTS = ((37, 2), (34, 4), (35, 4), (26, 6), (27, 6),
          (28, 6), (29, 6), (30, 6), (10, 8))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def payload_hash(records):
    digest = hashlib.sha256()
    for mask, value in sorted(records.items()):
        digest.update(struct.pack("<Iq", mask, value))
    return digest.hexdigest()


def main():
    assert not OUT.exists()
    manifest, cache, binder = [json.loads(p.read_text()) for p in
                               (MANIFEST, CACHE, BINDER)]
    assert all(x["passed"] for x in (manifest, cache, binder))
    assert set(PIVOTS) <= {(x["index"], x["radical_degree"]) for x in cache["entries"]}
    gamma_blob = GAMMA.read_bytes()
    assert gamma_blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gamma_blob, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    h_inv = np.eye(32, dtype=np.int64) - gamma[0] @ (gamma[1] + gamma[6])
    local = [(int(h_inv[i, i]), int(h_inv[i, 16 + i]),
              int(h_inv[16 + i, i]), int(h_inv[16 + i, 16 + i]))
             for i in range(16)]
    jets = {}
    source_rows = []
    for index, n in PIVOTS:
        formal = formal_source(manifest["ordered_columns"][index])
        split_num = transform(formal, local, n)
        assert all(value % 2 == 0 for value in split_num.values())
        split = {mask: value // 2 for mask, value in split_num.items() if value}
        assert split
        jets[index] = split
        source_rows.append({"index": index, "radical_degree": n,
                            "formal_support": len(formal), "split_support": len(split),
                            "split_sha256": payload_hash(split)})
        print("source", index, len(formal), len(split), flush=True)
    branches = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(x) for x in v]
                 for v in binder["branches"][sign]["remaining_source_basis"]]
        assert len(basis) == 14 and rank(basis, 38) == 14
        selected = []
        witness = []
        seen = set()
        for index, n in PIVOTS:
            same = [j for j, degree in PIVOTS if degree == n]
            for mask in sorted(jets[index]):
                if (n, mask) in seen:
                    continue
                seen.add((n, mask))
                row = [sum(jets[j].get(mask, 0) * vector[j] for j in same)
                       for vector in basis]
                if rank(selected + [row], 14) > len(selected):
                    selected.append(row)
                    witness.append({"radical_degree": n, "mask": mask,
                                    "row": [str(x) for x in row]})
                if len(selected) == 9:
                    break
            if len(selected) == 9:
                break
        assert rank(selected, 14) == 9
        branches[sign] = {"witness_rank": 9,
                          "full_h12_coordinate_upper_rank": 9,
                          "actual_h12_source_jet_rank_on_selected14": 9,
                          "actual_h12_jet_kernel_dimension": 5,
                          "witness_rows": witness}
        print(sign, "rank", rank(selected, 14), flush=True)
    result = {"schema": "p06-grade10-h12-actual-jet-rank-selected14-v1",
              "passed": True, "source_pivot_jets": source_rows, "branches": branches,
              "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                               (MANIFEST, CACHE, BINDER, GAMMA)},
              "scope": "Nine exact nonzero filtered split-cell witnesses prove actual h12 source-jet rank at least nine on the selected14D. The complete 21-channel formal coordinate map has rank nine, so actual rank is exactly nine and its kernel equals the five-dimensional coordinate kernel. This is source-only, not full Fhat target or ambient-correction quotient."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
