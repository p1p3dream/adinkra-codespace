#!/usr/bin/env python3
"""Bind repaired B5 cubic outputs to the independent actual-hook source audit."""

import argparse
import hashlib
import json
from pathlib import Path

from seal_complete_canonical_cubic_prefix import certify


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("source_reference", type=Path)
    parser.add_argument("--pair", type=Path, nargs=2, action="append", required=True)
    a = parser.parse_args()
    source = a.source_reference.read_bytes()
    root = json.loads(source)
    assert root["pending_B5_replacement_groups"] == []
    references = root["verified_B5_replacements"]
    assert set(references) == set(map(str, range(10, 18)))
    checked = {}
    for shard, terminal in a.pair:
        r = json.loads(shard.read_bytes())
        group = str(r["group"])
        if group in references:
            ref = references[group]
            assert json.loads(terminal.read_bytes()) == ref["audit"]["terminal"]
            base = ref["source_binding"]
            for key in ("raw_terms_by_lane", "source_group_sha256", "source_pbw_plan_sha256",
                        "source_reciprocal_sha256", "source_sha256_by_lane"):
                assert base[key] == r[key], f"B5 source binding changed for group {group}: {key}"
            assert r["source_momentum_chart"] == "corrected-B5-10001"
            checked[group] = base
    assert checked, "no repaired B5 groups supplied"
    assert sorted(map(int, checked)) == list(range(10, 1 + max(map(int, checked))))
    result = certify(a.pair)
    result["b5_reference_sha256"] = hashlib.sha256(source).hexdigest()
    result["checked_repaired_b5_sources"] = checked
    with a.output.open("x", encoding="utf-8") as handle:
        json.dump(result, handle, indent=2, sort_keys=True)
        handle.write("\n")


if __name__ == "__main__":
    main()
