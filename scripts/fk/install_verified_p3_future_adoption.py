#!/usr/bin/env python3
"""Publish a sealed FUTURE fused checkpoint while its exact owner is on an earlier group."""

import argparse
from contextlib import ExitStack
import fcntl
from hashlib import sha256
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic_ns

from snapshot_live_canonical_p3 import live_worker_identity
from stage_completed_primal_p3_adoption import stage
from stage_p3_tail_checkpoint_banks import rename_no_replace


def digest(p):
    with p.open("rb") as f:
        return sha256(f.read()).hexdigest()


def publish_snapshot(work, canonical, future, output_files):
    """Link payload first, commit by rename, and undo only our links on failure."""
    linked = []
    try:
        for path, _ in output_files:
            os.link(work / path, canonical / path, follow_symlinks=False)
            linked.append(path)
        rename_no_replace(work / future, canonical / future)
    except OSError:
        for path in reversed(linked):
            # A mismatched identity is somebody else's file and must not be removed.
            if (canonical / path).exists() and os.path.samefile(work / path, canonical / path):
                (canonical / path).unlink()
        raise


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("canonical", type=Path)
    a.add_argument("source", type=Path)
    a.add_argument("adoption_canary", type=Path)
    a.add_argument("expected_binary_sha256")
    a.add_argument("--owner", type=int, required=True)
    a.add_argument("--current-group", type=int, required=True)
    a.add_argument("--future-group", type=int, required=True)
    a.add_argument("--allow-immediate-next", action="store_true",
                   help="Allow the next group only with at least 24 current words remaining")
    z = a.parse_args()
    canonical = z.canonical.resolve(strict=True)
    source = z.source.resolve(strict=True)
    assert str(canonical).startswith("/mnt/data/fk-resume-") and canonical.name == "probe-output"
    immediate = z.future_group == z.current_group + 1
    assert z.future_group >= z.current_group + 2 or (immediate and z.allow_immediate_next)
    assert not z.allow_immediate_next or immediate
    margin = 24 if immediate else 17
    canary = json.loads(z.adoption_canary.read_text())
    assert canary["group"] == z.future_group
    assert canary["new_words"] == canary["new_batches"] == 0
    assert digest(Path("/proc") / str(z.owner) / "exe") == z.expected_binary_sha256
    identity = live_worker_identity(z.owner, canonical, z.current_group)
    current = canonical / "jobs" / f"p3-g{z.current_group}-mp012" / "checkpoint.json"
    future = Path("jobs") / f"p3-g{z.future_group}-mp012"

    def check_cursor():
        assert live_worker_identity(z.owner, canonical, z.current_group) == identity
        c = json.loads(current.read_bytes())
        assert c["group_index"] == z.current_group and c["state"] == "running"
        assert c["next_word_ordinal"] > 0
        assert c["next_word_ordinal"] + margin <= min(p["total_words"] for p in c["primes"])
        return c["next_word_ordinal"]

    def check_future_clear(artifact_paths):
        assert not os.path.lexists(canonical / future)
        for i in range(3):
            assert not os.path.lexists(canonical / "jobs" / f"p3-g{z.future_group}-p{i}")
        assert all(not os.path.lexists(canonical / p) for p in artifact_paths)

    initial_word = check_cursor()
    with TemporaryDirectory(prefix=".p3-future-adoption-", dir=canonical.parent) as temp:
        work = Path(temp) / "ready"
        expected = stage(source, canonical / "p3-production-manifest.json", work, z.future_group)
        assert expected["staged_sha256"] == canary["staged_sha256"]
        assert expected["source_publication_sha256"] == canary["source_publication_sha256"]
        output_files = [(Path(p), h) for p, h in expected["staged_sha256"].items()
                        if Path(p).parts[0] == "columns"]
        assert len(output_files) == 3*len(expected["ordinals"])
        for rel in [future / "checkpoint.json", *(path for path, _ in output_files)]:
            with (work / rel).open("rb") as stream:
                os.fsync(stream.fileno())
        for path, h in output_files:
            assert digest(work / path) == h
        # Do all costly audits, digests and file fsyncs before taking the
        # next group's three nonblocking locks.
        assert list((work / future).iterdir()) == [work / future / "checkpoint.json"]
        check_cursor()
        check_future_clear([p for p, _ in output_files])
        start_ns = monotonic_ns()
        with ExitStack() as locks:
            for i in range(3):
                guard = canonical / ".locks" / f"p3-g{z.future_group}-p{i}.lock"
                f = locks.enter_context(guard.open("a+b"))
                fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
            check_future_clear([p for p, _ in output_files])
            locked_word = check_cursor()
            # The completion checkpoint becomes visible only after all of its
            # immutable payloads. Do NOT copy single-prime reports or status.
            publish_snapshot(work, canonical, future, output_files)
        held_ns = monotonic_ns() - start_ns
        for rel, h in expected["staged_sha256"].items():
            assert digest(canonical / rel) == h
        for parent in (canonical / "columns", canonical / future, canonical / "jobs"):
            fd = os.open(parent, os.O_RDONLY)
            try:
                os.fsync(fd)
            finally:
                os.close(fd)
        final_word = check_cursor()
    assert final_word >= initial_word
    print(json.dumps({
        **expected, "schema": "11d-canonical-verified-future-fused-adoption-install-v1",
        "canonical_root": str(canonical), "current_owner_pid": z.owner, "owner": identity,
        "owner_group_unmodified": z.current_group, "owner_cursor_before_after": [initial_word, final_word],
        "owner_cursor_inside_future_lock": locked_word,
        "minimum_remaining_word_guard": margin,
        "lock_phase_wall_ms": held_ns / 1e6,
        "installed_immediate_next_group": immediate,
        "future_checkpoint_installed_without_individual_reports": True,
        "worker_restarted_or_signaled": False, "original_source_preserved": str(source),
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
