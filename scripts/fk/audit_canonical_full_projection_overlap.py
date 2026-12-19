#!/usr/bin/env python3
"""Replay the all-77 projection and audit every recovered full-row column against it."""

from argparse import ArgumentParser, Namespace
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from seal_canonical_full_merged_cubic import authenticate, inputs, join, read
from seal_canonical_projected_merged_cubic_rank import certify
from verify_canonical_projected_merged_cubic import TRIPLES
from verify_canonical_resident_cubic import PRIMES, ROWS, load, require


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def collect(archive, pattern, expected):
    matches = sorted(p for p in archive.rglob(pattern) if digest(p) == expected)
    require(bool(matches), f"missing archived operand {pattern} ({expected})")
    return matches[0]


def replay(archive, anchor, expected_path):
    expected = read(expected_path)
    require(expected["complete_77_coverage"] and expected["columns"] == list(range(77)),
            "projected reference does not cover the frozen 77 columns")
    require(set(expected["source_receipts"]) == set(map(str, range(44))),
            "projected reference does not cover the 44 groups")
    triples = expected["merged_monomial_ordinals"]
    require(triples == [0, 1, 10, 20, 75, 120], "unexpected monomial projection")
    source = {}
    for group in range(44):
        r = expected["source_receipts"][str(group)]
        shard = collect(archive, f"cubic-g{group:02}-w*.json", r["report_sha256"])
        binding = collect(archive, f"terminal-g{group}.json" if group < 7 or 10 <= group <= 17
                          else f"leading-g{group:02}-w*.json", r["terminal_sha256"])
        ledger = Path("-") if r["reciprocal_ledger_sha256"] is None else collect(
            archive, f"pair-support-g{group:02}.json", r["reciprocal_ledger_sha256"])
        source[group] = shard, binding, ledger
    actual = certify(Namespace(
        manifest=anchor / "manifest.json",
        b5_reference=anchor / "b5-canonical-reference.json",
        routed_selection=anchor / "routed/selection.json",
        routed_seal=anchor / "routed/full-raw-joint-minor-local.json",
        routed_manifest=anchor / "routed/p3-production-manifest.json",
        triples=triples,
        source=list(source.values()),
    ))
    require(json.loads(json.dumps(actual)) == expected,
            "all-77 projected archive replay changed")
    require(all(v["rank"] == 77 and v["minor_norm"] and not v["right_kernel"]
                for v in actual["by_prime"].values()), "nontrivial canonical projected kernel")
    return source, triples, actual["by_prime"]


def overlap(full, selected, mask, cfg, group):
    path, source = full
    untrimmed, rec = authenticate(group, path, source, cfg)
    projected, payload, report_sha256 = load(selected)
    reference = np.frombuffer(payload, dtype="<u4").reshape(untrimmed.shape)
    require(np.array_equal(untrimmed[:, :, mask], reference[:, :, mask]),
            f"group {group}: literal selected rows differ from full rows")
    return {
        "columns": rec["columns"],
        "full_report_sha256": rec["report_sha256"],
        "projected_report_sha256": report_sha256,
        "shared_report": rec["report_sha256"] == report_sha256,
        "gaussian_cells": int(reference[:, :, mask].size // 2),
        "outside_projection_nonzero_gaussian_cells":
            int(np.count_nonzero(untrimmed[:, :, ~mask].any(axis=3))),
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    parser.add_argument("operands", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("expected_projection", type=Path)
    parser.add_argument("--add-shard", nargs=2, action="append", type=Path, default=[])
    args = parser.parse_args()
    listing = read(args.operands)
    anchor = Path(listing["anchor"])
    shards = {int(g): tuple(map(Path, paths)) for g, paths in listing["shards"].items()}
    for path, source in args.add_shard:
        group = read(path)["group"]
        require(group not in shards, f"already have full group {group}")
        shards[group] = path, source
    cfg = inputs(anchor)
    projected, triples, ranks = replay(args.archive, anchor, args.expected_projection)
    mask = np.isin((np.arange(ROWS) // 64) % len(TRIPLES), triples)
    cases = {str(g): overlap(full, projected[g][0], mask, cfg, g)
             for g, full in sorted(shards.items())}
    full = join(shards, cfg)
    require(all(x["rank"] == len(full["columns"]) for x in full["by_prime"].values()),
            "recovered full-row columns are dependent")
    result = {
        "schema": "11d-canonical-full-vs-projected-archive-audit-v1",
        "projected_archive_sha256": digest(args.expected_projection),
        "projected_minor_norm_by_prime": {str(p): ranks[str(p)]["minor_norm"] for p in PRIMES},
        "projected_char_zero_right_kernel_is_zero": True,
        "full_char_zero_right_kernel_is_zero_by_projection": True,
        "full_entries_completely_archived": full["complete_77_full_sketch"],
        "full_row_checkpoint": full,
        "unarchived_full_groups": sorted(set(range(44)) - shards.keys()),
        "overlap": cases,
        "all_gaussian_cells_compared": sum(c["gaussian_cells"] for c in cases.values()),
        "distinct_report_gaussian_cells_compared":
            sum(c["gaussian_cells"] for c in cases.values() if not c["shared_report"]),
        "physical_F_K_claim": False,
    }
    with args.destination.open("x", encoding="utf8") as out:
        json.dump(result, out, indent=2, sort_keys=True)
        out.write("\n")


if __name__ == "__main__":
    main()
