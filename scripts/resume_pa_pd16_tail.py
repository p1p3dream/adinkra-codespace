#!/usr/bin/env python3
"""Resume the frozen 29-job tail without overwriting previous batch logs."""
import csv
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import struct
import subprocess
import time

BASE = Path("results/q2_stage/pa_globality_pd16_projectors_v1")
BINARY = BASE / "pa_globality_projector"
HEADER = struct.Struct("<8s19I5Q8s8s32s")
EXPECTED_BINARY = "127d61820d21de7b31cc8f0921611d69f774563547ef4a7fa3807c9f0667fd3d"


def validate(job):
    path = Path(job["output"])
    with path.open("rb") as f:
        raw = f.read(HEADER.size + 4)
    if len(raw) != HEADER.size + 4:
        raise RuntimeError(f"truncated header: {path}")
    h = HEADER.unpack(raw[:HEADER.size])
    values = h[1:20]
    version, q, degree, sector, copies, copy, target, domain, rank, nullity = values[:10]
    words = struct.unpack("<I", raw[HEADER.size:])[0]
    if h[0] not in (b"PAGLPRJ1", b"PAGLPRJ2") or version not in (1, 2):
        raise RuntimeError(f"bad schema: {path}")
    if h[0][-1:] != str(version).encode() or q != 1 or degree != 16:
        raise RuntimeError(f"bad grade/schema: {path}")
    if (copies, copy, nullity) != tuple(int(job[k]) for k in ("source_copies", "copy", "nullity")):
        raise RuntimeError(f"wrong job descriptor: {path}")
    if h[25].rstrip(b"\0").decode() != job["source"] or h[26].rstrip(b"\0").decode() != job["target"]:
        raise RuntimeError(f"wrong source/target: {path}")
    if rank + nullity != domain or tuple(values[13:16]) != (rank,) * 3:
        raise RuntimeError(f"bad rank receipt: {path}")
    if values[16] != 0 or values[17] == 0 or values[18] != 0:
        raise RuntimeError(f"failed residual/mutation/overflow gate: {path}")
    if path.stat().st_size != HEADER.size + 4 + domain * 16 + words + domain * nullity * 8:
        raise RuntimeError(f"bad payload length: {path}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--binary", type=Path, default=BINARY)
    parser.add_argument("--sha256", default=EXPECTED_BINARY)
    args = parser.parse_args()
    lock = (BASE / "resume_tail.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    if hashlib.sha256(args.binary.read_bytes()).hexdigest() != args.sha256:
        raise RuntimeError("frozen binary hash mismatch")
    jobs = list(csv.DictReader((BASE / "jobs_full_v1.tsv").open(), delimiter="\t"))
    if len(jobs) != 244 or [int(j["ordinal"]) for j in jobs] != list(range(244)):
        raise RuntimeError("manifest coverage mismatch")
    for job in jobs[:215]:
        validate(job)
    run = BASE / time.strftime("resume_tail_%Y%m%dT%H%M%S")
    run.mkdir()
    (BASE / "latest_tail_resume.txt").write_text(str(run) + "\n")
    (run / "pid").write_text(str(os.getpid()) + "\n")

    def status(state, ordinal, done, **extra):
        record = dict(state=state, ordinal=ordinal, completed_tail_jobs=done,
                      tail_jobs=29, pid=os.getpid(), timestamp=time.strftime("%Y-%m-%dT%H:%M:%S%z"),
                      binary=str(args.binary), binary_sha256=args.sha256, **extra)
        tmp = run / "status.json.tmp"
        tmp.write_text(json.dumps(record, indent=2) + "\n")
        tmp.replace(run / "status.json")
        print(json.dumps(record), flush=True)

    done = 0
    for job in jobs[215:]:
        ordinal = int(job["ordinal"])
        if Path(job["output"]).exists():
            validate(job)
            done += 1
            status("validated_existing", ordinal, done)
            continue
        # Do not compete with a model loaded by the workstation owner.
        while True:
            usage = subprocess.check_output(["nvidia-smi", "--query-gpu=memory.used",
                "--format=csv,noheader,nounits"], text=True).strip().splitlines()
            if len(usage) != 1:
                raise RuntimeError("unexpected GPU inventory")
            if int(usage[0]) < 500:
                break
            status("waiting_for_gpu_memory", ordinal, done, memory_used_mib=int(usage[0]))
            time.sleep(30)
        status("running", ordinal, done, source=job["source"], target=job["target"], copy=int(job["copy"]))
        command = [str(args.binary)] + [job[k] for k in ("source", "target", "source_copies", "copy", "nullity", "fixture", "width", "output")]
        with (run / f"job_{ordinal}.log").open("w") as log:
            result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=False)
        if result.returncode:
            status("failed", ordinal, done, exit_code=result.returncode)
            return result.returncode
        validate(job)
        done += 1
        status("job_complete", ordinal, done)
    status("complete", 243, done, completed_total_jobs=244)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
