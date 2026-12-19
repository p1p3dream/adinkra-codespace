#!/usr/bin/env python3
"""Rank complete merged cubic shards, independently binding canonical PBW sources."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from check_primal_cubic_stream_replay import PRIMES, ROWS, load_shard, require
from select_canonical_leading_pairs import eliminate
from verify_canonical_77_projected_certificate import prime_determinant
from verify_canonical_resident_cubic import PLAN


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def certify(pairs):
    inventory = {}
    certificates = {}
    arrays = {}
    manifest = None
    for shard, terminal in pairs:
        data, rows = load_shard(shard)
        status = json.loads(terminal.read_bytes())
        g = data["group"]
        cols = data["ordinals"]
        require(g not in inventory and data["plan_sha256"] == PLAN, "duplicate group or wrong plan")
        require(data["word_start"] == 0 and data["word_end_exclusive"] == data["word_count_total"],
                "whole source traversal required")
        require(data.get("source_transcript_scope", "all-words-in-range") == "all-words-in-range" and
                data.get("source_gauge_profile", "first-cartesian-axis") == "first-cartesian-axis" and
                data.get("integer_plan_input_scale", 1) == 1 and
                data.get("physical_x5_readout_sha256") is None, "incorrect canonical profile")
        if 10 <= g <= 17:
            require(data.get("source_momentum_chart") == "corrected-B5-10001",
                    "corrected B5 momentum source is mandatory")
        require(status["state"] == "succeeded" and status["event"] == "terminal" and
                sorted(x["prime"] for x in status["result"]) == sorted(PRIMES), "source not terminal")
        for r in status["result"]:
            require(r["passed"] and r["job"]["group_index"] == g and
                    [c["global_ordinal"] for c in r["artifacts"]] == cols and
                    r["completed_words"] == r["total_words"], "source columns differ")
            if manifest is None:
                manifest = r["manifest_sha256"]
            require(r["manifest_sha256"] == manifest, "source manifest changed")
            for other, field in (
                ("source_group_sha256", "source_group_sha256"),
                ("pbw_plan_sha256", "source_pbw_plan_sha256"),
                ("source_terms_sha256", "source_sha256_by_lane"),
                ("raw_terms_per_column", "raw_terms_by_lane"),
                ("total_words", "word_count_total"),
            ):
                require(r[other] == data[field], f"source binding changed for group {g}: {field}")
        inventory[g] = cols
        arrays[g] = rows
        certificates[str(g)] = {
            "ordinals": cols, "whole_words": data["word_count_total"],
            "rows_sha256": data["rows_sha256"], "report_sha256": sha(shard),
            "independent_terminal_sha256": sha(terminal),
            "source_sha256_by_lane": data["source_sha256_by_lane"],
        }
    groups = sorted(inventory)
    cols = [c for g in groups for c in inventory[g]]
    require(bool(groups) and groups == list(range(groups[-1] + 1)) and
            cols == list(range(len(cols))), "not a contiguous canonical prefix")
    by_prime = {}
    for slot, p in enumerate(PRIMES):
        mat = np.concatenate([arrays[g][slot] for g in groups], axis=0).transpose(1, 0, 2).copy()
        require(mat.shape == (ROWS, len(cols), 2), "matrix shape changed")
        pivot_cols, pivot_rows = eliminate(mat, p)
        require(pivot_cols == cols, f"cubic-only rank is not full on the prefix at {p}")
        minor = mat[pivot_rows].tolist()

        def norm(cells):
            re = [[x[0] for x in row] for row in cells]
            im = [[x[1] for x in row] for row in cells]
            det = [a + [-v % p for v in b] for a, b in zip(re, im, strict=True)]
            det += [b + a for a, b in zip(re, im, strict=True)]
            return prime_determinant(det, p)

        witness = norm(minor)
        require(witness != 0 and (len(minor) == 1 or norm([*minor[:-1], minor[0]]) == 0),
                "independent prime-field determinant failed")
        by_prime[str(p)] = {
            "rank": len(cols), "pivot_rows": pivot_rows, "minor": minor, "minor_norm": witness,
            "matrix_sha256": hashlib.sha256(mat.tobytes()).hexdigest(),
        }
    return {
        "schema": "11d-canonical-complete-weyl-cubic-prefix-rank-v1",
        "plan_sha256": PLAN, "manifest_sha256": manifest, "rows_per_prime": ROWS, "columns": cols,
        "groups": certificates, "by_prime": by_prime,
        "includes_inner_outer_identity_routes": True, "merged_momentum_triples": 286,
        "unsketched_operator_claim": False, "physical_F_K_claim": False,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--pair", type=Path, nargs=2, action="append", required=True)
    a = parser.parse_args()
    result = certify(a.pair)
    with a.output.open("x", encoding="utf-8") as out:
        json.dump(result, out, indent=2, sort_keys=True)
        out.write("\n")
