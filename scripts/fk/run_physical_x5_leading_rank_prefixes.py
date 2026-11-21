#!/usr/bin/env python3
"""Compute authenticated leading-rank receipts from a live physical X5 stream."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile
import time

from check_primal_cubic_stream_replay import PRIMES, load_shard
from export_primal_cubic_rank_rows import export
from verify_hook_gaussian_minor import check


def log(report):
    print(json.dumps(report, sort_keys=True), flush=True)


def contiguous(roots):
    seen = set()
    for root in roots:
        for record in sorted(root.glob("leading-g*-w*.json")):
            report = json.loads(record.read_bytes())
            if (report["word_start"] == 0
                    and report["word_end_exclusive"] == report["word_count_total"]
                    and report["next_word"] == report["word_count_total"]):
                idx = report["group"]
                if idx in seen:
                    raise RuntimeError(f"duplicate whole physical leading shard g{idx}")
                seen.add(idx)
    return next((idx for idx in range(44) if idx not in seen), 44)


def certify(manifest, solver, roots, out, complete, selected=None):
    subset = set(range(complete)) if selected is None else set(selected)
    if len(subset) != complete or not subset or not subset <= set(range(44)):
        raise RuntimeError("invalid certified group subset")
    contiguous = subset == set(range(complete))
    dest = out / (f"groups-0-{complete-1:02d}" if contiguous else "groups-selected")
    dest.mkdir()
    ranks = []
    for p in PRIMES:
        with tempfile.TemporaryDirectory(dir=dest) as tmp:
            matrix = Path(tmp) / f"p{p}.matrix"
            receipt = export(manifest, roots, p, matrix, subset,
                             physical_x5=True, leading_only=True)
            minor = dest / f"p{p}.minor"
            run = subprocess.run([str(solver), str(matrix), str(minor)], check=True,
                                 capture_output=True, text=True)
            tested = check(matrix, minor)
            (dest / f"p{p}-rank.txt").write_text(run.stdout)
            (dest / f"p{p}-export.json").write_text(json.dumps(receipt, indent=2) + "\n")
            (dest / f"p{p}-minor.json").write_text(json.dumps(tested, indent=2) + "\n")
            ranks.append(tested["rank_lower_bound"])
    count = len(receipt["columns"])
    full_rank = complete == 44 and count == 77 and max(ranks) == 77
    summary = {"event": "physical_x5_leading_rank_verified", "groups": complete,
               "columns": count, "primes": PRIMES, "rank_lower_bounds": ranks,
               "zero_joint_kernel_certified_for_fixed_family": full_rank}
    if not contiguous:
        summary["selected_groups"] = sorted(subset)
    (dest / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    log(summary)
    return dest, summary


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("manifest", type=Path)
    p.add_argument("rank_binary", type=Path)
    p.add_argument("producer_pid", type=int)
    p.add_argument("out", type=Path)
    p.add_argument("roots", type=Path, nargs="+")
    a = p.parse_args()
    a.out.mkdir()
    proc = Path(f"/proc/{a.producer_pid}")
    initial = (proc / "stat").read_text().rsplit(")", 1)[1].split()
    start = initial[19]
    args = (proc / "cmdline").read_bytes().split(b"\0")
    if args[1:3] != [b"adynkra-11d-second-momentum-p3-gpu-physical-x5-leading-stream", b"8-43"]:
        raise RuntimeError("not the corrected physical leading producer")
    solver = a.rank_binary.resolve(strict=True)

    def alive():
        try:
            fields = (proc / "stat").read_text().rsplit(")", 1)[1].split()
            return fields[0] != "Z" and fields[19] == start
        except FileNotFoundError:
            return False

    covered = 0
    while True:
        running = alive()
        ready = contiguous(a.roots)
        if ready > covered:
            certify(a.manifest, solver, a.roots, a.out, ready)
            covered = ready
        if covered == 44:
            break
        if not running:
            raise RuntimeError(f"physical producer is terminal with coverage {covered}/44")
        time.sleep(75)


if __name__ == "__main__":
    main()
