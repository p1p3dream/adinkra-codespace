#!/usr/bin/env python3
"""Bounded full-PBW h12 raw rows reachable from the nonnull-image A-line."""

import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_h8_q1_dual_target_probe import allowed_masks
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import transform
from p06_grade10_full38_post_h4_intersection import rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
CACHE = BASE / "actual-image-curvature-fourform-grade10-h12-formal-source-cache-v1.json"
DECODE = BASE / "actual-image-curvature-fourform-grade10-nonnull-witness-rectangular-decode-v1.json"
BINDER = BASE / "actual-image-curvature-fourform-grade10-h12-row0-2-necessary-binder-v1.json"
SOURCE = BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-a-line-reachable-raw-rows-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06F14I1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))


def main():
    assert not OUT.exists()
    cache, decode, binder, source = [json.loads(p.read_text())
                                     for p in (CACHE, DECODE, BINDER, SOURCE)]
    assert all(x["passed"] for x in (cache, decode, binder, source))
    formal = {}
    for item in cache["entries"]:
        path = ROOT / item["path"]
        assert sha(path) == item["sha256"]
        formal[item["index"]] = read(path)
    gamma_blob = GAMMA.read_bytes()
    assert gamma_blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gamma_blob, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    clifford = gamma[0] @ (gamma[1] + gamma[6])
    local = []
    for matrix in (np.eye(32, dtype=np.int64) + clifford,
                   np.eye(32, dtype=np.int64) - clifford):
        local.append([(int(matrix[i, i]), int(matrix[16 + i, i]),
                       int(matrix[i, 16 + i]), int(matrix[16 + i, 16 + i]))
                      for i in range(16)])
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    inverse = {state: index for index, state in enumerate(states)}
    branch_basis = {sign: [[Fraction(x) for x in v]
                           for v in binder["branches"][sign]["remaining_source_basis"]]
                    for sign in ("plus", "minus")}
    image_rows = {sign: [[sum(Fraction(w["row"][i]) * v[i] for i in range(38))
                          for v in branch_basis[sign]]
                         for w in source["branches"][sign]["image_witnesses"]]
                  for sign in branch_basis}
    assert all(rank(image_rows[sign], 14) == 3 for sign in branch_basis)

    def reverse(output):
        output_index = inverse[output]
        rows = []
        for k, middle in enumerate(states):
            j = output_index - starts[k]
            if not 0 <= j < sizes[k]:
                continue
            raw = matrix[offsets[k] + j]
            assert raw % 256 == 0
            value = raw // 256 + (660 if k == output_index else 0)
            if value:
                rows.append((middle, value))
        return rows

    rows = []
    base = binder["full38_raw_target_row"]
    for inp, out in ((59537, 43153), (59537, 10384), (59537, 33376),
                     (40673, 7906), (40673, 40675), (40673, 57646)):
        decoded = next(x for x in decode["rows"] if x["null_right_q_preimage_candidate"] == inp)
        q = right_q.right_charge_input(inp)
        rev = reverse(out)
        duals = {}
        row = [0] * 38
        for item in cache["entries"]:
            index = item["index"]
            degree, n = item["formal_degree"], item["radical_degree"]
            key = (degree, n)
            if key not in duals:
                unit = {}
                for initial, qfactor in q.items():
                    for middle, ffactor in rev:
                        for mask in allowed_masks(initial, middle, degree):
                            factor, target = fock.direct_term_action(mask, initial)
                            if factor:
                                assert target == middle
                                unit[mask] = unit.get(mask, 0) + qfactor * ffactor * factor
                unit = {mask: value for mask, value in unit.items() if value}
                split = transform(unit, local[0], n) if unit else {}
                duals[key] = transform(split, local[1]) if split else {}
                print("dual", inp, out, key, len(unit), len(split), len(duals[key]), flush=True)
            numerator = sum(value * duals[key].get(mask, 0)
                            for mask, value in formal[index].items())
            divisor = 1 << (degree // 2 + 1)
            assert numerator % divisor == 0, (inp, out, index, numerator, divisor)
            row[index] = numerator // divisor
        result = {"nonnull_witness_cell": decoded["cell"], "input": inp, "output": out,
                  "right_q": sorted(q.items()), "fhat_reverse": rev,
                  "full38_raw_target_row": row,
                  "nonzero_active_sources": {str(i): row[i] for i in range(38) if row[i]},
                  "branch_raw_rank_with_prior_row": {}, "branch_image_rowspace_intersection": {}}
        for sign, basis in branch_basis.items():
            projected = [[sum(Fraction(r[i]) * v[i] for i in range(38)) for v in basis]
                         for r in (base, row)]
            result["branch_raw_rank_with_prior_row"][sign] = rank(projected, 14)
            result["branch_image_rowspace_intersection"][sign] = (
                rank(projected, 14) + 3 - rank(projected + image_rows[sign], 14))
        rows.append(result)
        print("row", inp, out, result["branch_raw_rank_with_prior_row"],
              result["branch_image_rowspace_intersection"], flush=True)
    receipt = {"schema": "p06-grade10-h12-a-line-reachable-raw-rows-v1",
               "passed": True, "rows": rows,
               "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                                (CACHE, DECODE, BINDER, SOURCE, GAMMA, fock.PBW)},
               "scope": "Six bounded literal null h12 raw target rows selected from nonzero A-line outputs on two p=z-witness-guided inputs. All21 sources use full unfiltered PBW Fhat and both-branch 14D rowspace comparison. The nonnull witnesses do not automatically transfer to the null selector. Ambient h11 correction on these new rows is untested, so no selector reduction follows."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
