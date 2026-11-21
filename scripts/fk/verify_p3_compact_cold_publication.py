#!/usr/bin/env python3
"""Independent comparison of a new full publication against canonical output."""

import argparse
import json
from pathlib import Path

from audit_canonical_primal_p3_publication import audit


def verify(candidate, reference):
    a = audit(candidate, 0, [0], expected_words=6)
    b = audit(reference, 0, [0], expected_words=6)
    for key in ("completed_words", "completed_batches", "independent_remote_artifact_hashes",
                "independent_cubic_artifact_records", "independent_embedded_p2"):
        assert a[key] == b[key], key
    for cur, old in zip(a["terminal"]["result"], b["terminal"]["result"], strict=True):
        for key in ("manifest_sha256", "job", "prime", "source_group_sha256", "pbw_plan_sha256",
                    "source_terms_sha256", "raw_terms_per_column", "flat_plan_sha256",
                    "p2_rows_sha256", "artifacts"):
            assert cur[key] == old[key], key
    last = a["terminal_transition_event_checks"]["bundle_word_checkpoint"]
    assert last["compact_leading"] and last["compact_leading_resident_bytes"] > 0
    assert last["p2_resident_bytes_by_prime"] == [0, 0, 0]
    return {
        "schema": "11d-canonical-p3-compact-leading-cold-publish-v1",
        "candidate": a, "reference": b,
        "all_artifact_and_source_hashes_match": True,
        "fixed_group_not_a_general_throughput_measurement": True,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("candidate", type=Path)
    p.add_argument("reference", type=Path)
    args = p.parse_args()
    print(json.dumps(verify(args.candidate, args.reference), indent=2, sort_keys=True))
