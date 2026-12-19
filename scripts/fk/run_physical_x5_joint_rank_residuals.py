#!/usr/bin/env python3
"""Continue exact joint rank by running CUDA cubic groups on leading-kernel support."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

from check_primal_cubic_stream_replay import PRIMES, load_shard
from export_primal_cubic_rank_rows import export
from recover_hook_leading_candidate_relations import solve

SEALED_BINARY = "71dee92aff13d9cdc128072a2de6110f93d5273cba0848eb0990791a5066b750"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def log(**kw):
    print(json.dumps(kw, sort_keys=True), flush=True)


def latest(leading_monitor):
    for path in sorted(leading_monitor.glob("groups-0-*/summary.json"), reverse=True):
        try:
            receipt = json.loads(path.read_bytes())
        except ValueError:
            continue
        if receipt["event"] == "physical_x5_leading_rank_verified":
            return path.parent, receipt
    return None, None


def complete_cubics(roots, needed):
    seen = {}
    for root in roots:
        for path in root.glob("cubic-g*-w*.json"):
            light = json.loads(path.read_bytes())
            i = light["group"]
            if i in needed:
                full, _ = load_shard(path, "cubic", physical_x5=True)
                if full["word_start"] == 0 and full["word_end_exclusive"] == full["word_count_total"]:
                    if i in seen:
                        raise RuntimeError(f"duplicate cube {i}: {seen[i]} and {path}")
                    seen[i] = path
    return seen


def free_vram_mib():
    raw = subprocess.check_output(
        ["nvidia-smi", "-i", "0", "--query-gpu=memory.free", "--format=csv,noheader,nounits"],
        text=True,
    )
    return int(raw.strip())


def certify(a, leading_dir, receipt, layout, output):
    groups = receipt["groups"]
    selected = set(receipt.get("selected_groups", range(groups)))
    if groups != len(selected) or not selected or not selected <= set(range(44)):
        raise RuntimeError("invalid leading group subset")
    dest = output / leading_dir.name
    dest.mkdir()
    exposed = receipt["columns"]
    with tempfile.TemporaryDirectory(dir=dest) as path:
        tmp = Path(path)
        required = set()
        inputs = []
        trials = []
        for p in PRIMES:
            matrix = tmp / f"p{p}.matrix"
            prior = leading_dir / f"p{p}-export.json"
            exact = export(a.manifest, a.leading_roots, p, matrix, selected,
                           physical_x5=True, leading_only=True)
            if exact != json.loads(prior.read_bytes()):
                raise RuntimeError("recreated leading matrix or shard identity differs")
            minor = leading_dir / f"p{p}.minor"
            _, _, leading_rank, kernel = solve(matrix, minor)
            support = set().union(*(set(x) for x in kernel.values()))
            required |= {layout[x] for x in support}
            trials.append((p, leading_rank, sorted(support)))
            inputs.append((p, matrix, minor, prior, bool(support)))
        resdir = output / "cubic"
        generated = sorted(x / "cubic" for x in resdir.glob("g*"))
        old = complete_cubics([*a.cubic_roots, *generated], required)
        missing = sorted(required - old.keys())
        log(event="joint_cubic_support", groups=groups, columns=exposed,
            required_cubic_groups=sorted(required), missing_cubic_groups=missing, leading_trials=trials)
        resident = getattr(a, "resident_binary", None)
        binary = resident or a.binary
        budget = 10 if resident else 6
        minimum_vram = 11000 if resident else 8500
        producer_env = {**os.environ, "ADYNKRA_GPU_CACHE_PREPARED_PBW": "1", "LC_ALL": "C"}
        # Never inherit an opt-in mode from the invoking shell accidentally.
        for key in ("ADYNKRA_GPU_RESIDENT_LEADING_HOOK", "ADYNKRA_GPU_RESIDENT_CUBIC_HOOK",
                    "ADYNKRA_GPU_SPARSE_LEADING_HOOK"):
            producer_env.pop(key, None)
        if resident:
            producer_env.update(ADYNKRA_GPU_RESIDENT_LEADING_HOOK="1",
                                ADYNKRA_GPU_RESIDENT_CUBIC_HOOK="1",
                                ADYNKRA_GPU_SPARSE_LEADING_HOOK="2")
        for g in missing:
            while free_vram_mib() < minimum_vram:
                log(event="joint_cubic_memory_wait", required_mib=minimum_vram, group=g)
                time.sleep(45)
            into = resdir / f"g{g:02}"
            group_log = dest / f"g{g:02}-cubic.log"
            with group_log.open("x") as f:
                cmd = [str(binary), "adynkra-11d-second-momentum-p3-gpu-physical-x5-stream",
                       str(g), str(a.maps), str(into), "all", "0", str(budget * 2**30)]
                subprocess.run(cmd, check=True, stdout=f, stderr=subprocess.STDOUT,
                               env=producer_env)
            generated.append(into / "cubic")
        ranks = []
        verifier = Path(__file__).with_name("check_physical_x5_cubic_on_leading_kernel.py")
        for p, matrix, minor, prior, nonempty in inputs:
            if not nonempty:
                ranks.append(exposed)
                continue
            x = subprocess.check_output(
                [sys.executable, str(verifier), *map(str, (matrix, minor, prior)),
                 *map(str, [*a.cubic_roots, *generated]), "--leading-roots", *map(str, a.leading_roots)])
            report = json.loads(x)
            (dest / f"p{p}-joint.json").write_bytes(x)
            ranks.append(report["joint_rank_lower_bound"])

    summary = {"event":"physical_x5_joint_rank_verified", "groups":groups, "columns":exposed,
               "rank_lower_bounds_by_three_primes":ranks,
               "joint_kernel_zero_for_prefix":max(ranks) == exposed,
               "complete_77_column_coverage":groups == 44 and exposed == 77}
    if selected != set(range(groups)):
        summary["selected_groups"] = sorted(selected)
    (dest / "joint-summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    log(**summary)


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("manifest",type=Path)
    a.add_argument("binary",type=Path)
    a.add_argument("maps",type=Path)
    a.add_argument("leading_monitor",type=Path)
    a.add_argument("leading_monitor_pid",type=int)
    a.add_argument("output",type=Path)
    a.add_argument("--leading-roots",type=Path,nargs="+",required=True)
    a.add_argument("--cubic-roots",type=Path,nargs="+",required=True)
    p = a.parse_args()
    p.binary = p.binary.resolve(strict=True)
    if digest(p.binary) != SEALED_BINARY:
        raise RuntimeError("GPU worker binary differs from the authenticated physical replay")
    out = p.output.resolve()
    out.mkdir()
    (out/"cubic").mkdir()
    jobs = json.loads(p.manifest.read_bytes())["jobs"]
    layout = {col:r["group_index"] for r in jobs for col in r["global_ordinals"]}
    assert sorted(layout) == list(range(77))
    proc = Path(f"/proc/{p.leading_monitor_pid}")
    initial = (proc/"stat").read_text().rsplit(")",1)[1].split()[19]
    done = 0

    def alive():
        try:
            fields = (proc/"stat").read_text().rsplit(")",1)[1].split()
            return fields[0] != "Z" and fields[19] == initial
        except FileNotFoundError:
            return False

    while True:
        running = alive()
        directory, receipt = latest(p.leading_monitor)
        if receipt is not None and receipt["groups"] > done:
            certify(p,directory,receipt,layout,out)
            done = receipt["groups"]
        if done == 44:
            return
        if not running:
            raise RuntimeError(f"leading monitor no longer live at {done}/44 groups")
        time.sleep(60)


if __name__=="__main__":
    main()
