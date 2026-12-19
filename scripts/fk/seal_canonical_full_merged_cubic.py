#!/usr/bin/env python3
"""Authenticate every row of the full merged sketch, not selected-support shards."""

from argparse import ArgumentParser, Namespace
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from seal_canonical_projected_merged_cubic_rank import (rank, routed_records,
                                                       routed_source, terminal_source)
from verify_canonical_projected_merged_cubic import TRIPLES
from verify_canonical_resident_cubic import PLAN, PRIMES, ROWS, load, require


# These four archived expanded reports predate explicit dispatch/profile
# fields. Their known report hashes also pin the complete payload digests.
ARCHIVED_OLD_REPORTS = {
    1: "17b2eebf2d34f93b51d835e8fe77317816d88455ef65db16c18a59b911c7d6f2",
    2: "48a19dbc1b08ed2aaa6b627b98e891c1794cf6204a27b140a7ca93faac6da6b0",
    3: "a3b86374cefcdfe297f4fcff8ad6c2973e95311fee37d8cd46084fd395f987a6",
    4: "f3663dc7b49bca6d75e492344ff1742686b86541acbd0ac68c77d264c8877f53",
}


def read(path):
    return json.loads(path.read_bytes())


def inputs(anchor):
    manifest = read(anchor / "manifest.json")
    inventory = {x["group_index"]: x["global_ordinals"] for x in manifest["jobs"] if x["prime_index"] == 0}
    require(sorted(inventory) == list(range(44)) and
            [c for g in sorted(inventory) for c in inventory[g]] == list(range(77)), "unbound column inventory")
    b5 = read(anchor / "b5-canonical-reference.json")
    require(b5["manifest_sha256"] == manifest["manifest_sha256"] and not b5["pending_B5_replacement_groups"] and
            set(b5["verified_B5_replacements"]) == set(map(str, range(10, 18))), "unbound B5 inventory")
    settings = Namespace(routed_selection=anchor / "routed/selection.json",
                         routed_seal=anchor / "routed/full-raw-joint-minor-local.json",
                         routed_manifest=anchor / "routed/p3-production-manifest.json")
    return manifest["manifest_sha256"], inventory, b5["verified_B5_replacements"], routed_records(settings, inventory)


def authenticate(group, path, source, cfg):
    manifest, inventory, b5, routed = cfg
    r, b, rsha = load(path)
    cols = inventory[group]
    explicit_profile = (r.get("frozen_group_ordinals") == cols and r.get("active_rows_per_column") == ROWS and
                        "physical_x5_readout_sha256" in r and r["physical_x5_readout_sha256"] is None and
                        r.get("integer_plan_input_scale") == 1 and r.get("integer_plan_denominator") == 26880 and
                        r.get("source_gauge_profile") == "first-cartesian-axis" and
                        r.get("fused_gauge_refinement") is False and
                        r.get("source_momentum_chart") == ("corrected-B5-10001" if 10 <= group <= 17 else "default") and
                        "canonical_momentum_pair_projection" in r and r["canonical_momentum_pair_projection"] is None)
    require(r["group"] == group and r["ordinals"] == cols and
            r["word_start"] == 0 < r["word_end_exclusive"] == r["next_word"] == r["word_count_total"] and
            r["schema"] == "11d-primal-weyl-cubic-pbw-sketch-shard-v1" and r["event"] == "cubic_shard_published" and
            r["rows_per_column"] == ROWS and r["primes"] == PRIMES and r["plan_sha256"] == PLAN and
            r["row_layout"] == "prime-column-row-gaussian-u32-le" and
            (explicit_profile or ARCHIVED_OLD_REPORTS.get(group) == rsha) and
            r.get("source_transcript_scope", "all-words-in-range") == "all-words-in-range" and
            not {"canonical_cubic_projection", "canonical_cubic_source_pairs", "projected_active_word_support"} & r.keys(),
            f"group {group} is not a full canonical merged cubic traversal")
    ref = read(source)
    if group < 18:
        terminal_source(ref, r, manifest, cols)
    else:
        require(r["canonical_cubic_block_hook"] is True and r["canonical_resident_cubic_hook"] is True and
                r["resident_cubic_hook"] is True and not r["resident_leading_hook"] and not r["resident_quartic_hook"],
                "unexpected full tail dispatch")
        routed_source(source, ref, r, routed)
    if 10 <= group <= 17:
        z = b5[str(group)]
        require(ref == z["audit"]["terminal"] and all(r[k] == z["source_binding"][k] for k in (
            "raw_terms_by_lane", "source_group_sha256", "source_pbw_plan_sha256", "source_reciprocal_sha256",
            "source_sha256_by_lane")), "wrong corrected B5 terminal or source")
    a = np.frombuffer(b, dtype="<u4").reshape(len(PRIMES), len(cols), ROWS, 2)
    require(all(not np.any(a[i] >= p) for i, p in enumerate(PRIMES)) and
            np.count_nonzero(a.any(axis=3)) == r["nonzero"], "row count or field residue differs")
    return a, {"columns": cols, "words": r["word_count_total"], "raw_terms_by_lane": r["raw_terms_by_lane"],
               "report_sha256": rsha, "rows_sha256": r["rows_sha256"],
               "source_sha256": sha256(source.read_bytes()).hexdigest()}


def join(shards, cfg):
    manifest, inventory, _, _ = cfg
    require(shards and set(shards) <= set(inventory), "invalid full group set")
    ordered = sorted(shards)
    records = {g: authenticate(g, *shards[g], cfg) for g in ordered}
    cols = [c for g in ordered for c in inventory[g]]
    ids = np.arange(ROWS)
    # First look for a nonzero maximum-size minor using only the six already
    # benchmarked monomials. If deficient, compute rank and check the kernel
    # across *all* rows. Falling back is essential when a prefix does not span.
    selected = ids[np.isin((ids // 64) % len(TRIPLES), [0,1,10,20,75,120])]
    ranks = {}
    for i, p in enumerate(PRIMES):
        full = np.concatenate([records[g][0][i] for g in ordered], axis=0).transpose(1, 0, 2).copy()
        probe = rank(full[selected], p, cols, selected)
        result = probe if probe["rank"] == len(cols) else rank(full,p,cols,ids)
        result["rank_rows_examined"] = len(selected) if result is probe else ROWS
        result["full_matrix_sha256"] = sha256(full.tobytes()).hexdigest()
        ranks[str(p)] = result
    return {"schema": "11d-canonical-full-merged-weyl-cubic-rank-v1", "plan_sha256": PLAN,
            "manifest_sha256": manifest, "rows_per_column": ROWS, "monomials": len(TRIPLES),
            "columns": cols, "complete_77_full_sketch": cols == list(range(77)),
            "exact_characteristic_zero_zero_kernel": cols == list(range(77)) and
            any(x["rank"] == 77 for x in ranks.values()), "by_prime": ranks,
            "groups": {str(g): records[g][1] for g in ordered},
            "unsketched_operator_claim": False, "physical_F_K_claim": False}


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("destination", type=Path)
    p.add_argument("anchor", type=Path)
    p.add_argument("--shard", type=Path, nargs=2, action="append", required=True)
    a = p.parse_args()
    pairs = {}
    for path, source in a.shard:
        group = read(path)["group"]
        require(group not in pairs, "duplicate full group")
        pairs[group] = path, source
    result = join(pairs, inputs(a.anchor))
    with a.destination.open("x") as out:
        json.dump(result, out, indent=2, sort_keys=True)
        out.write("\n")


if __name__ == "__main__":
    main()
