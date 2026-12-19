#!/usr/bin/env python3
"""Independent literal Fock and pair-factorized rotor replay of grade10 h6 rows."""

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
from p06_grade14_h4_three_source_independent_audit import right_charge, word_action
from p06_grade14_h8_q1_dual_target_probe import allowed_masks, read
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_psi_gamma_traceless_highest import source_step
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_grade10_post_h4_c_intersection_independent_audit import rank


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = P06 / "actual-image-curvature-fourform-grade10-full38-h6-raw-three-row-preflight-v1.json"
POST = P06 / "actual-image-curvature-fourform-grade10-full38-post-h4-intersection-v1.json"
POST_AUDIT = P06 / "actual-image-curvature-fourform-grade10-post-h4-producer-independent-audit-v1.json"
SOURCE = P06 / "actual-image-curvature-fourform-grade10-q3-theta16-primitive-sources.json"
SOURCE_AUDIT = P06 / "actual-image-curvature-fourform-grade10-q3-theta16-source-independent-audit-v1.json"
OLD = P06 / "actual-image-curvature-fourform-grade14-h4-three-source-independent-audit.json"
OUT = P06 / "actual-image-curvature-fourform-grade10-h6-raw-three-row-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def signature(mask):
    return tuple(((mask >> i) & 1) + ((mask >> (i + 16)) & 1)
                 for i in range(16))


def pair_sign(mask):
    parity = 0
    lows = mask & 0xffff
    for i in range(16):
        if mask >> (i + 16) & 1:
            parity ^= (lows >> (i + 1)).bit_count() & 1
    return -1 if parity else 1


def local_blocks():
    blob = fock.GAMMA.read_bytes()
    assert blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(blob, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    transpose = (np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])).T
    blocks = []
    for i in range(16):
        b = [[int(transpose[i + 16 * out, i + 16 * inp])
              for inp in (0, 1)] for out in (0, 1)]
        assert b[0][0] * b[1][1] - b[0][1] * b[1][0] == 2
        for src in (i, i + 16):
            assert np.count_nonzero(transpose[:, src]) == 2
        blocks.append(b)
    return blocks


def transformed(functional, blocks):
    """Apply the exact 16 independent 2x2 exterior blocks, selecting N=6."""
    groups = defaultdict(list)
    for mask, value in functional.items():
        groups[signature(mask)].append((mask, value * pair_sign(mask)))
    out = {}
    for counts, inputs in groups.items():
        singles = [i for i, count in enumerate(counts) if count == 1]
        doubles = [i for i, count in enumerate(counts) if count == 2]
        need = 6 - len(doubles)
        if need < 0 or need > len(singles):
            continue
        base = sum((1 << i) | (1 << (i + 16)) for i in doubles)
        for lows in itertools.combinations(singles, need):
            low_set = set(lows)
            target = base | sum(1 << (i if i in low_set else i + 16)
                                for i in singles)
            total = 0
            for source, value in inputs:
                coefficient = 1 << len(doubles)
                for i in singles:
                    src = 1 if source >> (i + 16) & 1 else 0
                    dst = 0 if i in low_set else 1
                    coefficient *= blocks[i][dst][src]
                total += value * coefficient
            total *= pair_sign(target)
            if total:
                out[target] = total
    return out


def literal_functional(inp, output, pbw):
    states, starts, sizes, offsets, matrix = pbw
    reverse = []
    for ix, state in enumerate(states):
        for j in range(sizes[ix]):
            pos = starts[ix] + j
            if states[pos] != output:
                continue
            raw = matrix[offsets[ix] + j]
            assert raw % 256 == 0
            value = raw // 256 + (660 if pos == ix else 0)
            if value:
                reverse.append((state, value))
    functional = defaultdict(int)
    for state, right in right_charge(inp).items():
        for middle, left in reverse:
            for mask in allowed_masks(state, middle, 16):
                value, target = word_action(mask, state)
                if value and target == middle:
                    functional[mask] += right * left * value
    return {m: v for m, v in functional.items() if v}, reverse


def main():
    primary, post, post_audit, source, source_audit, old = [json.loads(path.read_text())
        for path in (PRIMARY, POST, POST_AUDIT, SOURCE, SOURCE_AUDIT, OLD)]
    assert all(x["passed"] for x in
               (primary, post, post_audit, source, source_audit, old))
    assert primary["raw_three_by_seven_matrix"][:][0][:4] == [0] * 4
    blocks = local_blocks()
    prepared = []
    for entry in source["entries"]:
        payload = ROOT / entry["payload"]
        assert sha(payload) == entry["payload_sha256"]
        cyclic = read(payload, b"P06PSGH1")
        positive = reconstruct(cyclic, 16, -1)
        for root in (2, 1, 0):
            positive = source_step(positive, root, False)
        formal = formal_from_theta(positive, 16)
        assert len(formal) == entry["D5_support"]
        prepared.append(formal)
    pbw = fock.load_pbw()
    checks = []
    raw = []
    for inp, output in primary["selected_rows"]:
        functional, reverse = literal_functional(inp, output, pbw)
        tag = "" if (inp, output) == (54817, 26898) else f"-{inp}-{output}"
        producer_in = P06 / f"actual-image-curvature-fourform-grade10-h6-primitive-one-row-dual-input{tag}.bin"
        producer_out = P06 / f"actual-image-curvature-fourform-grade10-h6-primitive-one-row-dual-n6{tag}.bin"
        assert functional == read(producer_in, b"P06F14I1")
        dual = transformed(functional, blocks)
        assert dual == read(producer_out, b"P06F14O1")
        numerators = [sum(value * dual.get(mask, 0) for mask, value in formal.items())
                      for formal in prepared]
        assert all(value % 256 == 0 for value in numerators)
        values = [value // 256 for value in numerators]
        assert values == [0] * 4
        checks.append({"input": inp, "output": output,
                       "literal_unit_functional_support": len(functional),
                       "independent_dual_formal_support": len(dual),
                       "fhat_reverse_row": reverse,
                       "primitive_numerators": numerators,
                       "one_record_mutation_control": bool(dual)})
        raw.append(values)
    assert old["target_matrix"] == [row[4:] for row in primary["raw_three_by_seven_matrix"]]
    matrix = [a + b for a, b in zip(raw, old["target_matrix"])]
    assert matrix == primary["raw_three_by_seven_matrix"]
    assert rank(matrix) == 3
    branches = {}
    for branch in ("plus", "minus"):
        basis = [[Fraction(x) for x in row] for row in post["branches"][branch]["post_h4_basis"]]
        h6 = primary["h6_seven_column_indices"]
        projected = [[sum(row[k] * v[h6[k]] for k in range(7)) for v in basis]
                     for row in matrix]
        assert [[str(x) for x in row] for row in projected] == (
            primary["branches"][branch]["raw_h6_three_row_projected_vectors"])
        assert rank(projected) == 3
        branches[branch] = {"post_h4_dimension": 25, "raw_h6_three_row_rank": 3}
    bound = (PRIMARY, POST, POST_AUDIT, SOURCE, SOURCE_AUDIT, OLD,
             fock.PBW, fock.GAMMA)
    out = {"schema": "p06-grade10-h6-raw-three-row-independent-audit-v1",
           "passed": True,
           "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in bound},
           "literal_rows": checks,
           "raw_three_by_seven_matrix": matrix,
           "branches": branches,
           "scope": "Independent complete literal Clifford/PBW right-Q and Fhat row, pair-factorized full dual exterior transform, all-four primitive formal-source contractions, archived independent three dressed target values, exact rank3 on post-h4 C intersection. Raw target only; ambient h5 correction open."}
    assert not OUT.exists()
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
