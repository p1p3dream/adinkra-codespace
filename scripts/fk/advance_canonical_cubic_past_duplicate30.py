#!/usr/bin/env python3
"""After all unique legacy output is sealed, move its GPU slot to groups 31-36."""

import argparse
from contextlib import ExitStack
from hashlib import file_digest
import json
import os
from pathlib import Path
import select
import signal
import subprocess
import time

from audit_canonical_primal_p3_publication import audit
from snapshot_live_canonical_p3 import live_worker_identity


LEGACY_BINARY = "1384b3e69c05bffc3838e4a1755d722e5e1d182e0b1446458c4436f3e6474d18"
FORWARD_BINARY = "9e37347ef679e4d991161709344b5f998c71296c89ca26a11bdd31b8c1fbfd7e"
MANIFEST = "69e105d5c01168c871a28d5940037c0f37dba5f86ee50ec428f37ad45c5e61a3"
CMD = "adynkra-11d-second-momentum-p3-gpu-three-prime-worker"
PLAN_FIELDS = ("job", "prime", "manifest_sha256", "group_plan_sha256", "source_group_sha256",
               "pbw_plan_sha256", "flat_plan_sha256", "source_label", "source_copies", "total_words")


def file_hash(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def write(path, obj):
    with path.open("x") as f:
        json.dump(obj, f, indent=2, sort_keys=True)
        f.write("\n")


def bundle(root, g):
    return root / "probe-output" / "jobs" / f"p3-g{g}-mp012"


def pins(root, g):
    job = bundle(root, g)
    return read(job / "checkpoint.json"), read(job / "status.json")


def require_unclaimed(root):
    for g in range(31, 37):
        directory = bundle(root, g)
        paths = [directory, *(directory.with_name(f"p3-g{g}-p{j}") for j in range(3))]
        assert not any(os.path.lexists(p) for p in paths), f"group {g} already claimed"


def check_hash_listing(root, listing):
    records = listing.read_text().splitlines()
    for line in records:
        value, name = line.split()
        rel = Path(name)
        assert not rel.is_absolute() and ".." not in rel.parts
        assert file_hash(root / rel) == value, name
    return len(records)


def compare_duplicate(a, sa, b, sb, margin=8):
    if any(x["group_index"] != 30 or x["state"] != "running" for x in (a, b)):
        return None
    if any(x["state"] != "running" or x["group"]["job_id"] != "p3-g30-mp012" for x in (sa, sb)):
        return None
    for x in (a, b):
        assert x["bundle_id"] == "p3-g30-mp012"
        assert x["checkpoint_generation"] == x["next_word_ordinal"]
        assert len(x["primes"]) == 3
        for j, p in enumerate(x["primes"]):
            assert p["job"] == {"group_index": 30, "prime_index": j}
            assert p["next_word_ordinal"] == x["next_word_ordinal"]
            assert p["next_batch_ordinal"] == x["next_batch_ordinal"]
    assert a["manifest_sha256"] == b["manifest_sha256"]
    for u, v in zip(a["primes"], b["primes"], strict=True):
        assert all(u[k] == v[k] for k in PLAN_FIELDS)
    wa, wb = a["next_word_ordinal"], b["next_word_ordinal"]
    if not 0 <= wa <= 3 or wb < wa + margin:
        return None
    assert b["next_batch_ordinal"] > a["next_batch_ordinal"]
    return {"legacy_words": wa, "private_words": wb, "legacy_batches": a["next_batch_ordinal"],
            "private_batches": b["next_batch_ordinal"], "minimal_private_word_lead": margin,
            "legacy_checkpoint_sha256": a["bundle_sha256"], "private_checkpoint_sha256": b["bundle_sha256"],
            "source_plan_sha256": a["primes"][0]["group_plan_sha256"],
            "source_group_sha256": a["primes"][0]["source_group_sha256"],
            "source_PBW_sha256": a["primes"][0]["pbw_plan_sha256"]}


def complete(root, g):
    s = bundle(root, g) / "status.json"
    if not s.exists():
        return False
    z = read(s)
    assert z["group"]["job_id"] == f"p3-g{g}-mp012"
    if z["event"] == "terminal" and z["state"] != "succeeded":
        raise RuntimeError(f"unexpected group {g} failure in {root}")
    return z["event"] == "terminal" and z["state"] == "succeeded"


def process_died(pidfd, timeout=0):
    return bool(select.select([pidfd], [], [], timeout)[0])


def main():
    arg = argparse.ArgumentParser(description=__doc__)
    for name in ("canonical", "native28", "native29", "private30", "forward_binary", "maps",
                 "bank", "bank_hashes", "output"):
        arg.add_argument(name, type=Path)
    arg.add_argument("--legacy", type=int, required=True)
    arg.add_argument("--execute", action="store_true")
    z = arg.parse_args()
    assert z.canonical.name.startswith("fk-resume-") and z.canonical.parent == Path("/mnt/data")
    assert z.output.name.startswith("fk-p3-g31-forward.") and z.output.parent == Path("/mnt/data")
    old = z.legacy
    new = int((z.private30 / "worker.pid").read_text())
    assert new != old and min(new, old) > 1
    assert file_hash(Path(f"/proc/{old}/exe")) == LEGACY_BINARY
    assert file_hash(Path(f"/proc/{new}/exe")) == file_hash(z.forward_binary) == FORWARD_BINARY
    assert Path(f"/proc/{old}/cwd").resolve() == z.bank.resolve()
    assert z.maps.is_dir()
    for root in (z.canonical, z.native28, z.native29, z.private30):
        assert file_hash(root / "probe-output" / "p3-production-manifest.json") == MANIFEST
    assert check_hash_listing(z.bank, z.bank_hashes) == 36
    p27 = None
    adopted = {}
    with ExitStack() as stack:
        legacy_fd = os.pidfd_open(old)
        stack.callback(os.close, legacy_fd)
        private_fd = os.pidfd_open(new)
        stack.callback(os.close, private_fd)
        while True:
            if process_died(legacy_fd) or process_died(private_fd):
                raise RuntimeError("a pinned producer exited before both owners could be compared")
            if p27 is None and complete(z.canonical, 27):
                p27 = audit(z.canonical, 27, [41, 42, 43], expected_words=752)
                write(z.output / "group27-audit.json", p27)
                print("Group 27 independent audit sealed", flush=True)
            for g, root, cols in ((28, z.native28, [44, 45, 46]), (29, z.native29, [47])):
                if g not in adopted and complete(z.canonical, g):
                    parent = audit(root, g, cols, expected_words=752)
                    assert parent == read(root / "publication.json")
                    a = audit(z.canonical, g, cols, expected_words=752, adopted_from=parent)
                    assert a["zero_work_adopted_from"]["new_words"] == 0
                    adopted[g] = a
                    write(z.output / f"group{g}-adopted-audit.json", a)
                    print(f"Group {g} zero-work adoption verified", flush=True)
            if p27 and len(adopted) == 2:
                require_unclaimed(z.canonical)
                try:
                    a, sa = pins(z.canonical, 30)
                    b, sb = pins(z.private30, 30)
                except FileNotFoundError:
                    time.sleep(0.5)
                    continue
                if a["next_word_ordinal"] > 3:
                    raise RuntimeError("legacy duplicate exceeded its shutoff window; leaving both producers alone")
                duplicate = compare_duplicate(a, sa, b, sb)
                if duplicate is not None:
                    co = live_worker_identity(old, z.canonical / "probe-output", 30)
                    cp = live_worker_identity(new, z.private30 / "probe-output", 30)
                    assert sa["pid"] == old and sb["pid"] == new
                    assert co["argv"][2] == "24-43" and cp["argv"][2] == "30"
                    a2, sa2 = pins(z.canonical, 30)
                    b2, sb2 = pins(z.private30, 30)
                    duplicate = compare_duplicate(a2, sa2, b2, sb2)
                    if duplicate is None:
                        continue
                    evidence = {**duplicate, "legacy_pid": old, "private_pid": new,
                                "legacy_live_identity": co, "private_live_identity": cp,
                                "unique_group27_sealed": True, "groups28_and29_adopted": True,
                                "termination_authorized": z.execute}
                    write(z.output / "duplicate30-evidence.json", evidence)
                    if not z.execute:
                        return
                    assert not process_died(legacy_fd) and not process_died(private_fd)
                    assert file_hash(Path(f"/proc/{old}/exe")) == LEGACY_BINARY
                    assert file_hash(Path(f"/proc/{new}/exe")) == FORWARD_BINARY
                    # The old worker's only active computation is now an earlier
                    # prefix of the same group, with its own durable checkpoint.
                    signal.pidfd_send_signal(legacy_fd, signal.SIGTERM)
                    assert process_died(legacy_fd, timeout=30), "legacy did not exit; no replacement launched"
                    assert not process_died(private_fd)
                    write(z.output / "handoff-terminal.json",
                          {"legacy_duplicate_retired": old, "private30_remained_live": new,
                           "earlier_finished_groups_preserved": [27, 28, 29]})
                    break
            time.sleep(0.75)

    while True:
        assert Path(f"/proc/{new}/exe").exists(), "private group30 exited during headroom wait"
        require_unclaimed(z.canonical)
        free = int(subprocess.check_output(
            ["nvidia-smi", "--id=0", "--query-gpu=memory.free", "--format=csv,noheader,nounits"],
            text=True).strip())
        if free >= 13000:
            break
        time.sleep(10)
    assert file_hash(z.forward_binary) == FORWARD_BINARY
    assert check_hash_listing(z.bank, z.bank_hashes) == 36
    require_unclaimed(z.canonical)
    env = os.environ.copy()
    for name in ("ADYNKRA_P3_CANARY_MAX_WORDS", "ADYNKRA_P3_CANARY_MAX_BATCHES", "ADYNKRA_GPU_SPARSE_LEADING_HOOK"):
        env.pop(name, None)
    env.update(LC_ALL="C", ADYNKRA_P3_NATIVE_GLOBAL_ATOMICS="1", ADYNKRA_P3_COMPACT_LEADING="1",
               ADYNKRA_P3_FAST_RAW_ACCOUNTING="0", ADYNKRA_P3_GPU_I128_PACK="0")
    argv = [str(z.forward_binary.resolve()), CMD, "31-36", str(z.maps.resolve()),
            str((z.canonical / "probe-output").resolve()), "0", "12884901888"]
    with (z.output / "forward-worker.log").open("xb") as log:
        runner = subprocess.Popen(argv, cwd=z.bank, stdout=log, stderr=subprocess.STDOUT, env=env)
        write(z.output / "forward-worker.json",
              {"pid": runner.pid, "args": argv, "verified_headroom_MiB": free,
               "groups": list(range(31, 37)), "private30_pid": new})
        print(f"Started optimized forward worker {runner.pid}", flush=True)
        rc = runner.wait()
        write(z.output / "forward-worker-exit.json", {"pid": runner.pid, "returncode": rc})
        raise SystemExit(rc)


if __name__ == "__main__":
    main()
