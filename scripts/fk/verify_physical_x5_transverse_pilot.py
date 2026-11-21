#!/usr/bin/env python3
"""Verify the highest transverse X5 CUDA pilot against exact CPU coefficients."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from certify_physical_x5_joint_block_minor import READOUT, require


PRIMES = (1073741783, 1073741723, 1073741719)
BANDS = {"leading": (25344, 18304), "cubic": (109824, 64064), "quartic": (192192, 96096)}
SOURCE_KEYS = (
    "ordinals", "source_group_sha256", "source_pbw_plan_sha256",
    "source_sha256_by_lane", "raw_terms_by_lane", "word_count_total",
)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read(path, band, dressed):
    report = json.loads(path.read_bytes())
    name = "transverse-" if dressed else ""
    schema = f"11d-primal-physical-x5-highest-{name}{band}{'-pbw-sketch' if not dressed else ''}-shard-v1"
    require(report["schema"] == schema, f"{path}: wrong report schema")
    require(report["physical_x5_readout_sha256"] == READOUT, f"{path}: wrong target")
    require(tuple(report["primes"]) == PRIMES and report["integer_plan_input_scale"] == 8,
            f"{path}: wrong primes or normalization")
    require(report["next_word"] == report["word_end_exclusive"], f"{path}: unfinished range")
    require(report["row_layout"] == "prime-column-row-gaussian-u32-le", f"{path}: wrong row layout")
    require(report["resident_leading_hook"] and report["resident_cubic_hook"]
            and report["resident_quartic_hook"] and report["prepared_pbw_cache"],
            f"{path}: not the three-band resident replay")
    nrows, active = BANDS[band]
    require(report["rows_per_column"] == nrows, f"{path}: wrong bandwidth")
    data = path.with_suffix(".rows").read_bytes()
    require(digest(data) == report["rows_sha256"], f"{path}: altered raw output")
    values = np.frombuffer(data, dtype="<u4").reshape(3, len(report["ordinals"]), nrows, 2)
    require(int(np.count_nonzero(np.any(values, axis=-1))) == report["nonzero"],
            f"{path}: wrong nonzero count")
    for i, p in enumerate(PRIMES):
        require(np.all(values[i] < p), f"{path}: an out-of-field residue")
    if dressed:
        require(report["source_gauge_profile"] == "highest-transverse-Koszul"
                and report["active_rows_per_column"] == active,
                f"{path}: wrong gauge profile or layout")
        require(not values[:, :, active:].any(), f"{path}: writes outside active row range")
    return report, values


def check_cpu(cpu, report, values, band):
    require(cpu["schema"] == "11d-physical-x5-transverse-exact-column-zero-v1",
            "wrong independent fixture schema")
    require(report["ordinals"] == [cpu["global_column_ordinal"]]
            and report["word_start"] == 0
            and report["word_end_exclusive"] == cpu["word_end_exclusive"],
            "independent CPU replay covered a different source range")
    require(report["source_pbw_plan_sha256"] == cpu["source_pbw_plan_sha256"]
            and report["source_sha256_by_lane"] == [cpu["raw_source_transcript"]]
            and report["raw_terms_by_lane"] == [cpu["raw_source_terms"]],
            "independent CPU lowering reconstructed a different source")
    checked = []
    for slot, p in enumerate(PRIMES):
        field = next(f for f in cpu["fields"] if f["prime"] == p)
        expected = next(b for b in field["bands"] if b["band"] == band)
        actual = digest(values[slot, 0].tobytes())
        require(actual == expected["residue_sha256"], f"CPU/GPU difference in {band} at {p}")
        checked.append({"prime": p, "residue_sha256": actual,
                        "uncompressed_nonzero": expected["canonical_uncompressed_nonzero"]})
    return checked


def check(root, archived):
    cpu0 = json.loads((root/"independent-real-column-zero.json").read_bytes())
    cpu3 = json.loads((root/"independent-real-column-three-prefix.json").read_bytes())
    case = {}
    for band in BANDS:
        g0 = f"{band}-g00-w00000-00006.json"
        g3 = f"{band}-g03-w00000-00012.json"
        old, old_bytes = read(archived/"full"/band/g0, band, False)
        canonical, canonical_bytes = read(root/"canonical"/band/g0, band, False)
        full, values = read(root/"dressed"/band/g0, band, True)
        scout, scout_values = read(root/"scout-g3"/band/g3, band, True)
        require(full["plan_sha256"] == scout["plan_sha256"], "different dressed plans")
        require(all(old[k] == canonical[k] for k in (*SOURCE_KEYS, "plan_sha256"))
                and all(canonical[k] == full[k] for k in SOURCE_KEYS)
                and np.array_equal(old_bytes, canonical_bytes),
                f"old/current default parity failed in {band}")
        a, x = read(root/"dressed-split"/band/f"{band}-g00-w00000-00001.json", band, True)
        b, y = read(root/"dressed-split"/band/f"{band}-g00-w00001-00006.json", band, True)
        require(a["word_start"] == 0 and a["word_end_exclusive"] == b["word_start"] == 1
                and b["word_end_exclusive"] == 6, "unexpected split word intervals")
        require(all(a[k] == b[k] == full[k] for k in (
            "source_group_sha256", "source_pbw_plan_sha256", "plan_sha256", "ordinals")),
            "split replay is a different operator")
        for i, p in enumerate(PRIMES):
            require(np.array_equal((x[i]+y[i]) % p, values[i]), f"split parity fails in {band}")
        case[band] = {
            "plan_sha256": full["plan_sha256"], "default_unchanged": True,
            "split_additive": True,
            "group0": check_cpu(cpu0, full, values, band),
            "group3_first_12_words": check_cpu(cpu3, scout, scout_values, band),
            "group0_nonzero": full["nonzero"], "group3_prefix_nonzero": scout["nonzero"],
        }
        require(scout["nonzero"] > 0, "real positive control must detect all three bands")
    return {
        "schema": "11d-physical-x5-highest-transverse-resident-pilot-v1",
        "readout_sha256": READOUT,
        "source_gauge_profile": "highest-transverse-Koszul",
        "route": "p2*G1(u0)-p0*G1(u2)",
        "cases": case,
        "scope": "Real group 0 and group 3 prefix, all three bands and all pinned fields. No full rank conclusion.",
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("pilot", type=Path)
    ap.add_argument("canonical_archive", type=Path)
    args = ap.parse_args()
    result = check(args.pilot, args.canonical_archive)
    out = args.pilot/"verified.json"
    with out.open("x") as stream:
        json.dump(result, stream, indent=2, sort_keys=True)
        stream.write("\n")
    print(out)
