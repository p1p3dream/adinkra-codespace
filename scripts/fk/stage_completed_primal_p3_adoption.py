#!/usr/bin/env python3
"""Stage a sealed fused publication in a NEW root for zero-work worker adoption."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from audit_canonical_primal_p3_publication import audit

MANIFEST = "p3-production-manifest.json"


def digest(b):
    return sha256(b).hexdigest()


def stage(source, canonical_manifest, destination, group):
    source = source.resolve(strict=True)
    destination = destination.absolute()
    if destination.exists() or destination.is_symlink():
        raise FileExistsError(destination)
    assert destination.parent.is_dir()
    assert not destination.is_relative_to(source) and "probe-output" not in destination.parts
    raw = (source / "publication.json").read_bytes()
    pin, name = (source / "publication.sha256").read_text().split()
    assert name == "publication.json" and digest(raw) == pin
    assert (source / "worker.exit").read_text().strip() == "0"
    published = json.loads(raw)
    manifest = (source / "probe-output" / MANIFEST).read_bytes()
    assert manifest == canonical_manifest.read_bytes()
    m = json.loads(manifest)
    jobs = sorted((j for j in m["jobs"] if j["group_index"] == group), key=lambda j: j["prime_index"])
    assert [j["prime_index"] for j in jobs] == [0, 1, 2]
    columns = jobs[0]["global_ordinals"]
    assert columns and all(x["global_ordinals"] == columns for x in jobs)
    independently = audit(source, group, columns, expected_words=published["completed_words"])
    assert independently == published

    prefix = Path("jobs") / f"p3-g{group}-mp012"
    original = source / "probe-output"
    checkpoint = (original / prefix / "checkpoint.json").read_bytes()
    assert digest(checkpoint) == published["checkpoint_file_sha256"]
    assert json.loads(checkpoint)["manifest_sha256"] == m["manifest_sha256"]
    blobs = {Path(MANIFEST): manifest, prefix / "checkpoint.json": checkpoint}
    for record in published["independent_cubic_artifact_records"]:
        rel = Path(record["relative_path"])
        assert rel.parent == Path("columns")
        b = (original / rel).read_bytes()
        assert digest(b) == record["artifact_sha256"]
        blobs[rel] = b
    assert len(blobs) == 2+3*len(columns)
    report = {
        "schema": "11d-canonical-fused-p3-zero-work-adoption-stage-v1",
        "group": group,
        "ordinals": columns,
        "source_publication_sha256": pin,
        "completed_words": published["completed_words"],
        "manifest_semantic_sha256": m["manifest_sha256"],
        "staged_sha256": {str(p): digest(b) for p, b in blobs.items()},
        "scope": "Fresh isolated root. No individual job reports are staged: the fused worker "
                 "must validate the completed bundle against rebuilt plans and adopt it.",
    }
    with TemporaryDirectory(prefix=".fused-adoption-", dir=destination.parent) as temp:
        staged = Path(temp) / "ready"
        for rel, body in blobs.items():
            path = staged / rel
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(body)
        (staged / "adoption-stage.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
        assert not destination.exists()
        os.rename(staged, destination)
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("canonical_manifest", type=Path)
    p.add_argument("destination", type=Path)
    p.add_argument("group", type=int)
    p.add_argument("--verify-adoption", action="store_true")
    a = p.parse_args()
    if a.verify_adoption:
        info = verify(a.source, a.canonical_manifest, a.destination, a.group)
    else:
        info = stage(a.source, a.canonical_manifest, a.destination, a.group)
    print(json.dumps(info, indent=2, sort_keys=True))


def verify(source, canonical_manifest, destination, group):
    info = json.loads((destination / "adoption-stage.json").read_text())
    assert info["group"] == group
    fresh = audit(source, group, info["ordinals"], expected_words=info["completed_words"])
    assert canonical_manifest.read_bytes() == (destination / MANIFEST).read_bytes()
    assert info["source_publication_sha256"] == digest((source / "publication.json").read_bytes())
    assert fresh == json.loads((source / "publication.json").read_text())
    for rel, seal in info["staged_sha256"].items():
        p = Path(rel)
        assert not p.is_absolute() and p.parts[0] in ("jobs", "columns", MANIFEST) and ".." not in p.parts
        assert digest((destination / p).read_bytes()) == seal
    group_dir = destination / "jobs" / f"p3-g{group}-mp012"
    terminal = json.loads((group_dir / "status.json").read_text())
    events = [json.loads(s) for s in (group_dir / "events.jsonl").read_text().splitlines()]
    assert events and events[0]["event"] == "run_start" and events[-1] == terminal
    assert set(x["event"] for x in events) <= {"run_start", "heartbeat", "terminal"}
    assert all(x["group_progress"]["words_completed"] == x["group_progress"]["global_batch_ordinal"] == 0
               for x in events)
    assert terminal["event"] == "terminal" and terminal["state"] == "succeeded" and terminal["error"] is None

    def semantic(report):
        out = dict(report)
        out.pop("completed_unix_ms")
        return out

    report_pins = {}
    for i in range(3):
        rel = Path("jobs") / f"p3-g{group}-p{i}" / "job-report.json"
        stored = json.loads((source / "probe-output" / rel).read_text())
        regenerated = json.loads((destination / rel).read_text())
        assert semantic(stored) == semantic(regenerated) == semantic(terminal["result"][i])
        assert stored["completed_words"] == info["completed_words"]
        report_pins[i] = digest((destination / rel).read_bytes())
    return {
        **info,
        "schema": "11d-canonical-fused-p3-zero-work-adoption-verified-v1",
        "new_words": 0, "new_batches": 0, "elapsed_seconds": terminal["elapsed_seconds"],
        "adopted_report_sha256": report_pins,
        "only_report_field_allowed_to_differ": "completed_unix_ms",
        "scope": "Verified isolated adoption by the original worker. Does not write to any live output.",
    }


if __name__ == "__main__":
    main()
