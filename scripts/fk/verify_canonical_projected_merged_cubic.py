#!/usr/bin/env python3
"""Compare selected complete-Weyl cubic rows and independently verify reciprocal support."""

import argparse
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from verify_canonical_resident_cubic import PLAN, PRIMES, ROWS, load, require


TRIPLES = list(combinations_with_replacement(range(11), 3))
PAIRS = {key: i for i, key in enumerate(combinations_with_replacement(range(11), 2))}


def projection_support(ids):
    require(bool(ids) and ids == sorted(set(ids)) and 0 <= ids[0] <= ids[-1] < len(TRIPLES),
            "invalid cubic projection")
    return sorted({PAIRS[tuple(t[j] for j in range(3) if j != i)]
                   for k in ids for t in (TRIPLES[k],) for i in range(3)})


def check_reciprocal(path, projected, pair_ids):
    data = json.loads(path.read_bytes())
    require(data["schema"] == "11d-canonical-reciprocal-pair-support-v1" and
            data["group"] == projected["group"] and data["ordinals"] == projected["ordinals"] and
            data["contraction_executed"] is False and data["pairs"] == pair_ids,
            "reciprocal ledger scope differs")
    begin, end = projected["word_start"], projected["word_end_exclusive"]
    visits = []
    require(len(projected["projected_active_word_support"]) == len(data["lanes"]) ==
            len(projected["ordinals"]), "reciprocal lane count differs")
    for column, lane, p in zip(projected["ordinals"], data["lanes"],
                               projected["projected_active_word_support"], strict=True):
        weights = lane["reciprocal_words"]
        require(p["ordinal"] == lane["ordinal"] == column and
                lane["reciprocal_map_sha256"] == projected["source_reciprocal_sha256"] and
                len(weights) == lane["word_count"] == projected["word_count_total"], "unbound reciprocal map")
        all_kept = []
        counts = [0] * 66
        for i, word in enumerate(weights):
            visited = set()
            require(bool(word), "empty reciprocal word")
            for ab, value in word:
                idx = PAIRS[tuple(ab)]
                require(idx not in visited and type(value) is int and value and -2**63 <= value < 2**63,
                        "malformed reciprocal term")
                visited.add(idx)
                counts[idx] += 1
            if visited.intersection(pair_ids):
                all_kept.append(i)
        require(all_kept == lane["retained_word_ordinals"] and counts == lane["pair_entry_counts"],
                "incorrect reciprocal support table")
        retained = [i for i in all_kept if begin <= i < end]
        digest = sha256(json.dumps(weights, separators=(",", ":")).encode()).hexdigest()
        require(retained == p["retained_word_ordinals"] and digest == p["all_reciprocal_weights_sha256"],
                "projected word traversal differs")
        visits.append(len(retained))
    return visits


def compare(full_path, selected_path, ledger, b5):
    full, raw, fsha = load(full_path)
    selected, out, ssha = load(selected_path)
    fields = ("group","ordinals","plan_sha256","source_group_sha256","source_pbw_plan_sha256",
              "source_reciprocal_sha256","source_momentum_chart","word_count_total","word_start",
              "word_end_exclusive","next_word","rows_per_column","primes","row_layout","schema",
              "source_gauge_profile","physical_x5_readout_sha256","integer_plan_input_scale")
    require(all(full[k] == selected[k] for k in fields), "bounded input identity changed")
    require(all(x.get("canonical_cubic_block_hook") is True for x in (full, selected)) and
            "canonical_cubic_projection" not in full and full["plan_sha256"] == PLAN and
            full["primes"] == PRIMES and full["rows_per_column"] == ROWS and
            full["schema"] == "11d-primal-weyl-cubic-pbw-sketch-shard-v1" and
            full["physical_x5_readout_sha256"] is None and full["integer_plan_input_scale"] == 1,
            "not the pinned canonical bounded cubic profile")
    triples = selected["canonical_cubic_projection"]
    pair_ids = projection_support(triples)
    require(selected["canonical_cubic_source_pairs"] == pair_ids, "cubic pair support is not exact")
    selected_indices = np.isin((np.arange(ROWS)//64) % len(TRIPLES), triples)
    shape = (3, len(selected["ordinals"]), ROWS, 2)
    x, y = (np.frombuffer(b, dtype="<u4").reshape(shape) for b in (raw,out))
    for i,p in enumerate(PRIMES):
        require(not np.any(x[i] >= p) and not np.any(y[i] >= p), "noncanonical field row")
    require(np.array_equal(x[:,:,selected_indices], y[:,:,selected_indices]), "selected coefficients changed")
    require(not np.any(y[:,:,~selected_indices]), "nonzero coefficient outside the cube projection")
    require(np.count_nonzero(y.any(axis=3)) == selected["nonzero"] > 0, "unexpected zero projection")
    begin, end = full["word_start"], full["word_end_exclusive"]
    total = end-begin
    require(0 <= begin < end == full["next_word"] <= full["word_count_total"], "invalid word cursors")
    if ledger.name != "-":
        require(selected["source_transcript_scope"] == "projected-active-words", "no pruned transcript scope")
        visits = check_reciprocal(ledger, selected, pair_ids)
        for n, prev, curr in zip(visits,full["raw_terms_by_lane"],selected["raw_terms_by_lane"],strict=True):
            require(0 <= curr <= prev and (n != total or prev == curr), "wrong pruned source accounting")
    else:
        require("projected_active_word_support" not in selected, "unexpected source pruning")
        require(full["source_sha256_by_lane"] == selected["source_sha256_by_lane"] and
                full["raw_terms_by_lane"] == selected["raw_terms_by_lane"], "source transcript changed")
        visits = [total]*shape[1]
    if full["source_momentum_chart"] == "corrected-B5-10001":
        require(begin == 0 and end == full["word_count_total"], "B5 control must cover all words")
        prior = b5["verified_B5_replacements"][str(full["group"])]["source_binding"]
        for key in ("source_sha256_by_lane","raw_terms_by_lane","source_group_sha256",
                    "source_pbw_plan_sha256","source_reciprocal_sha256"):
            require(full[key] == prior[key], f"independent B5 reference mismatch: {key}")
    if full["group"] == 0 and begin == 0 and end == full["word_count_total"]:
        require(full["rows_sha256"] == "3a860069fc2c048ef6e82184c3a772d5f54d6ae35915c68d58a081126d259cee",
                "archived group-zero full rows changed")
    return {
        "group": full["group"], "ordinals": full["ordinals"], "words": [begin,end],
        "triples": triples, "source_pairs": pair_ids, "retained_words_by_lane": visits,
        "raw_terms_by_lane": [full["raw_terms_by_lane"], selected["raw_terms_by_lane"]],
        "row_checks": int(3*shape[1]*selected_indices.sum()), "outside_projection_zero": True,
        "reference_report_sha256": fsha, "selected_report_sha256": ssha,
        "selected_rows_sha256": selected["rows_sha256"],
        "cuda_ms": [full["cuda_kernel_ms"],selected["cuda_kernel_ms"]],
        "report_wall_ms": [full["wall_ms"],selected["wall_ms"]],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("b5_reference", type=Path)
    parser.add_argument("--pair", type=Path, nargs=3, action="append", required=True)
    args = parser.parse_args()
    b5 = json.loads(args.b5_reference.read_bytes())
    result = [compare(*p, b5) for p in args.pair]
    with args.output.open("x", encoding="utf-8") as out:
        json.dump({"schema":"11d-canonical-merged-cubic-projection-calibration-v1",
                   "b5_reference_sha256":sha256(args.b5_reference.read_bytes()).hexdigest(),
                   "cases":result},out,indent=2,sort_keys=True)
        out.write("\n")
