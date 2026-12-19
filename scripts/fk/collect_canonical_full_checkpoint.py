#!/usr/bin/env python3
"""Read and authenticate newly sealed full cubic groups without touching the producer."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
from shlex import join as shell_join
from subprocess import check_output
from tempfile import TemporaryDirectory

import numpy as np

from audit_canonical_full_projection_overlap import overlap, replay
from seal_canonical_full_merged_cubic import authenticate, inputs, join, read, require
from verify_canonical_projected_merged_cubic import TRIPLES
from verify_canonical_resident_cubic import ROWS


DISCOVER = r"""
from hashlib import sha256
import json
from pathlib import Path
import sys
root = Path(sys.argv[1])
if not root.is_dir():
    raise SystemExit(f"absent run: {root}")
for path in sorted(root.glob("authenticated-full-g??.json")):
    group = int(path.stem[-2:])
    proof = json.loads(path.read_bytes())
    hits = [p for p in root.glob(f"complete-merged-g{group:02}-r*/cubic-g{group:02}-w*.json")
            if sha256(p.read_bytes()).hexdigest() == proof["report_sha256"]]
    if len(hits) != 1:
        raise SystemExit(f"ambiguous authenticated report for {group}")
    print(json.dumps([group, str(hits[0].relative_to(root)), proof]))
"""


def write(path, value):
    with path.open("x", encoding="utf8") as f:
        json.dump(value, f, indent=2, sort_keys=True)
        f.write("\n")


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("destination", type=Path)
    p.add_argument("previous_operands", type=Path)
    p.add_argument("projected_archive", type=Path)
    p.add_argument("projected_receipt", type=Path)
    locator = p.add_mutually_exclusive_group(required=True)
    locator.add_argument("--remote-run-file", type=Path)
    locator.add_argument("--local-run", type=Path)
    p.add_argument("--ssh", default="brandon@stonkbot")
    args = p.parse_args()
    prior = read(args.previous_operands)
    anchor = Path(prior["anchor"])
    cfg = inputs(anchor)
    shards = {int(g): tuple(map(Path, v)) for g, v in prior["shards"].items()}
    prev = set(shards)
    require(prev <= set(range(44)), "unexpected local column groups")

    if args.local_run:
        root = args.local_run.resolve(strict=True)
        def run(*cmd):
            return check_output(cmd)
    else:
        root = Path(args.remote_run_file.read_text().strip())
        require(root.is_absolute(), "relative remote run path")
        def run(*cmd):
            return check_output(["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=8",
                                 args.ssh, shell_join(map(str, cmd))])

    ready = {}
    seen = set()
    for line in run("python3", "-c", DISCOVER, root).splitlines():
        g, report, receipt = json.loads(line)
        require(g in range(44) and g not in seen, "duplicate or unknown published group")
        seen.add(g)
        require(receipt["columns"] == cfg[1][g], f"group {g}: wrong published columns")
        if g in prev:
            path, source = shards[g]
            _, validated = authenticate(g, path, source, cfg)
            require(validated == receipt, f"group {g}: producer and local receipts disagree")
        else:
            ready[g] = Path(report), receipt
    if not ready:
        print(f"No new sealed groups; local coverage {len(prev)}/44.")
        return

    require(not args.destination.exists(), "snapshot destination already exists")
    args.destination.parent.mkdir(exist_ok=True, parents=True)
    projected, triples, _ = replay(args.projected_archive, anchor, args.projected_receipt)
    mask = np.isin((np.arange(ROWS) // 64) % len(TRIPLES), triples)
    with TemporaryDirectory(prefix=".canonical-full-", dir=args.destination.parent) as tmp:
        stage = Path(tmp)
        snapshot = stage / "snapshot"
        snapshot.mkdir()
        published = shards.copy()
        for g, (report, receipt) in sorted(ready.items()):
            require(not report.is_absolute() and ".." not in report.parts,
                    f"group {g}: unsafe relative report path")
            path = snapshot / report
            path.parent.mkdir(parents=True)
            path.write_bytes(run("cat", root / report))
            require(sha256(path.read_bytes()).hexdigest() == receipt["report_sha256"],
                    f"group {g}: report transfer hash differs")
            path.with_suffix(".rows").write_bytes(run("cat", root / report.with_suffix(".rows")))
            source = projected[g][1]
            _, validated = authenticate(g, path, source, cfg)
            require(validated == receipt, f"group {g}: downloaded receipt differs")
            write(snapshot / f"authenticated-full-g{g:02}.json", validated)
            shards[g] = path, source
            published[g] = args.destination / report, source
        proof = join(shards, cfg)
        require(all(p["rank"] == len(proof["columns"]) for p in proof["by_prime"].values()),
                "joined full-row columns do not have full rank")
        cases = {str(g): overlap(shards[g], projected[g][0], mask, cfg, g)
                 for g in sorted(ready)}
        write(snapshot / "full-rank.json", proof)
        write(snapshot / "operands.json",
              {"anchor": str(anchor), "shards": {str(g): list(map(str, v))
                                                for g, v in sorted(published.items())}})
        write(snapshot / "new-groups-overlap.json",
              {"projected_receipt_sha256": sha256(args.projected_receipt.read_bytes()).hexdigest(),
               "added_groups": sorted(ready), "unarchived_groups": sorted(set(range(44)) - shards.keys()),
               "cases": cases})
        files = sorted(v for v in snapshot.rglob("*") if v.is_file())
        (snapshot / "SHA256SUMS").write_text("".join(
            f"{sha256(path.read_bytes()).hexdigest()}  {path.relative_to(snapshot)}\n"
            for path in files))
        require(not args.destination.exists(), "snapshot destination changed before publication")
        snapshot.rename(args.destination)
    print(f"Added groups {sorted(ready)}: {len(shards)}/44 groups, {len(proof['columns'])}/77 columns.")


if __name__ == "__main__":
    main()
