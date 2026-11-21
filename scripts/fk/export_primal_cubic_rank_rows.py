#!/usr/bin/env python3
"""Export authenticated cubic shards for exact F_p(i) row elimination."""

import argparse
import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

from check_primal_cubic_stream_replay import LEADING_ROWS, PRIMES, ROWS, load_shard, require

PROFILE = "adynkra-11d-second-momentum-gpu-p3-primal-fx-v1-one-seed-axis-retained"


def gather(roots, selected, kind):
    candidates = defaultdict(list)
    for root in roots:
        for path in root.glob(f"{kind}-g*-w*.json"):
            try:
                group = int(path.name.split("-")[1][1:])
            except (IndexError, ValueError) as exc:
                raise ValueError(f"malformed shard path {path}") from exc
            if group in selected:
                candidates[group].append(path)
    require(candidates.keys() == selected, f"selected {kind} groups missing")
    return candidates


def export(manifest_path, roots, prime, out, subset, leading_roots=(),
           physical_x5=False, leading_only=False):
    manifest = json.loads(manifest_path.read_text())
    require(manifest["row_schema_version"] == PROFILE, "wrong frozen 77-column inventory")
    job_rows = [j for j in manifest["jobs"] if j["prime"] == prime]
    inv = {j["group_index"]: j["global_ordinals"] for j in job_rows}
    require(len(inv) == len(job_rows) == 44 and sorted(inv) == list(range(44)), "group inventory changed")
    require(sorted(x for lanes in inv.values() for x in lanes) == list(range(77)), "not a 77-column partition")
    selected = set(inv) if subset is None else subset
    require(bool(selected) and selected <= inv.keys(), "bad group selection")
    require(not (leading_only and leading_roots), "cannot stack leading rows in a leading-only export")
    if leading_only:
        candidates = {"leading": gather(roots, selected, "leading")}
    else:
        candidates = {"cubic": gather(roots, selected, "cubic")}
    if leading_roots:
        candidates["leading"] = gather(leading_roots, selected, "leading")
    ordinals = sorted(x for group in selected for x in inv[group])
    col_index = {value: index for index, value in enumerate(ordinals)}
    row_count = LEADING_ROWS if leading_only else ROWS + (LEADING_ROWS if leading_roots else 0)
    matrix = np.empty((row_count, len(ordinals), 2), dtype="<u4")
    plan_shas = {}
    receipts = {}
    slot = PRIMES.index(prime)
    source_receipts = {}
    readout_sha256 = None
    fields = (
        "source_group_sha256", "source_pbw_plan_sha256", "source_sha256_by_lane",
        "raw_terms_by_lane", "word_count_total", "word_end_exclusive",
    )
    for group in sorted(selected):
        for kind, available in candidates.items():
            ranges = []
            base = None
            symbol_rows = ROWS if kind == "cubic" else LEADING_ROWS
            summed = np.zeros((len(inv[group]), symbol_rows, 2), dtype=np.uint32)
            for path in sorted(available[group]):
                report, data = load_shard(path, kind, physical_x5)
                if physical_x5:
                    if readout_sha256 is None:
                        readout_sha256 = report["physical_x5_readout_sha256"]
                    require(report["physical_x5_readout_sha256"] == readout_sha256,
                            "physical readout changed across source shards")
                require(report["group"] == group and report["ordinals"] == inv[group], "shard/inventory mismatch")
                require(report["plan_sha256"] == plan_shas.setdefault(kind, report["plan_sha256"]),
                        f"mixed {kind} plans")
                if base is None:
                    base = report
                for key in ("source_group_sha256", "source_pbw_plan_sha256", "word_count_total"):
                    require(report[key] == base[key], "mixed source plans within group")
                start = report["word_start"]
                ranges.append((start, report["word_end_exclusive"]))
                source = tuple(report[x] for x in fields)
                if kind == "cubic":
                    source_receipts[group, start] = source
                elif not leading_only:
                    require(source_receipts.pop((group, start), None) == source, "joint source range did not match")
                summed = (summed + data[slot]) % prime
                receipts[f"{kind}:{group}:{start}"] = {
                    "report_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                    "rows_sha256": report["rows_sha256"],
                }
            cursor = 0
            for start, end in sorted(ranges):
                require(start == cursor, f"{kind} range overlap or gap in group {group}")
                cursor = end
            require(cursor == base["word_count_total"], f"incomplete {kind} group {group}")
            offset = LEADING_ROWS if (kind == "cubic" and leading_roots) else 0
            for lane, ordinal in enumerate(inv[group]):
                matrix[offset:offset+symbol_rows, col_index[ordinal], :] = summed[lane]
    require(not leading_roots or not source_receipts, "not all cubic ranges have matching leading ranges")
    with out.open("xb") as f:
        f.write(struct.pack("<3I", prime, row_count, len(ordinals)))
        f.write(struct.pack(f"<{len(ordinals)}I", *ordinals))
        matrix.tofile(f)
    with out.open("rb") as f:
        output_sha = hashlib.file_digest(f, "sha256").hexdigest()
    return {
        "columns": ordinals,
        "selected_groups": sorted(selected),
        "complete_77_columns": len(ordinals) == 77,
        "prime": prime,
        "rows": row_count,
        "plan_sha256": plan_shas.get("cubic"),
        "plan_sha256_by_symbol": plan_shas,
        "row_block_order": ["leading"] if leading_only else ["leading", "cubic"] if leading_roots else ["cubic"],
        "physical_x5_readout_sha256": readout_sha256,
        "matrix_sha256": output_sha,
        "source_shards": receipts,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("prime", type=int, choices=PRIMES)
    parser.add_argument("output", type=Path)
    parser.add_argument("roots", type=Path, nargs="+")
    parser.add_argument("--leading-roots", type=Path, nargs="+", default=(),
                        help="Prepend the authenticated leading rows with the same exact source intervals.")
    parser.add_argument("--physical-x5", action="store_true", help="Require the actual post-hook highest row.")
    parser.add_argument("--leading-only", action="store_true",
                        help="Read only complete leading rows from the positional roots.")
    parser.add_argument("--subset", help="Comma-separated group indices, explicitly not a full certificate.")
    args = parser.parse_args()
    subset = None if args.subset is None else set(map(int, args.subset.split(",")))
    print(json.dumps(export(args.manifest, args.roots, args.prime, args.output, subset,
                            args.leading_roots, args.physical_x5, args.leading_only), indent=2, sort_keys=True))
