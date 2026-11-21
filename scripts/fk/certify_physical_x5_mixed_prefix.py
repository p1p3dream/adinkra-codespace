#!/usr/bin/env python3
"""Authenticate a contiguous physical-X5 prefix from independently run workers."""

import argparse
import hashlib
import json
from pathlib import Path
import time

from check_primal_cubic_stream_replay import load_shard
import run_physical_x5_joint_rank_residuals as joint
import run_physical_x5_leading_rank_prefixes as leading


IDENTITY = (
    "group", "ordinals", "word_count_total", "word_start", "word_end_exclusive",
    "plan_sha256", "source_group_sha256", "source_pbw_plan_sha256",
    "source_sha256_by_lane", "raw_terms_by_lane", "rows_sha256",
    "physical_x5_readout_sha256", "integer_plan_input_scale",
)


def identity_digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def select(roots, kind):
    chosen, alternate = {}, {}
    for root in roots:
        for path in sorted(root.glob(f"{kind}-g*-w*.json")):
            meta = json.loads(path.read_bytes())
            if meta["word_start"] != 0 or meta["word_end_exclusive"] != meta["word_count_total"]:
                continue
            g = meta["group"]
            if g in chosen:
                old, _ = load_shard(chosen[g], kind, physical_x5=True)
                new, _ = load_shard(path, kind, physical_x5=True)
                if tuple(old[k] for k in IDENTITY) != tuple(new[k] for k in IDENTITY):
                    raise RuntimeError(f"exact {kind} worker disagreement for group {g}")
                alternate.setdefault(g, []).append(path.resolve())
            else:
                chosen[g] = path.resolve()
    return chosen, alternate


def stage(chosen, alternate, kind, root):
    root.mkdir()
    receipt = []
    for g, path in sorted(chosen.items()):
        report, _ = load_shard(path, kind, physical_x5=True)
        for p in (path, path.with_suffix(".rows")):
            (root / p.name).symlink_to(p)
        receipt.append({
            "group": g, "path": str(path), "report_sha256": identity_digest(path),
            "rows_sha256": report["rows_sha256"],
            "alternate_reports": [{"path": str(p), "report_sha256": identity_digest(p)}
                                  for p in alternate.get(g, [])],
        })
    return receipt


def live_token(pid):
    try:
        tail = Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()
        return tail[19] if tail[0] != "Z" else None
    except FileNotFoundError:
        return None


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("manifest", type=Path)
    p.add_argument("rank_binary", type=Path)
    p.add_argument("binary", type=Path, help="Authenticated original worker for any missing cubic group")
    p.add_argument("maps", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--leading-roots", nargs="+", required=True, type=Path)
    p.add_argument("--cubic-roots", nargs="+", required=True, type=Path)
    p.add_argument("--cubic-collection", type=Path, action="append", default=[],
                   help="Also check completed g*/cubic folders in a residual-output collection")
    p.add_argument("--resident-binary", type=Path)
    p.add_argument("--resident-sha256")
    p.add_argument("--minimum-groups", default=1, type=int)
    p.add_argument("--include-ahead", action="store_true",
                   help="Certify the explicit disjoint subfamily, not a contiguous prefix")
    p.add_argument("--wait-for-prefix-while", nargs="+", type=int, default=[])
    args = p.parse_args()
    for name in ("manifest", "rank_binary", "binary", "maps"):
        setattr(args, name, getattr(args, name).resolve(strict=True))
    if joint.digest(args.binary) != joint.SEALED_BINARY:
        raise RuntimeError("fallback cubic binary does not reproduce the sealed worker")
    if (args.resident_binary is None) != (args.resident_sha256 is None):
        raise RuntimeError("resident cubic fallback requires a pinned binary digest")
    if args.resident_binary is not None:
        args.resident_binary = args.resident_binary.resolve(strict=True)
        if joint.digest(args.resident_binary) != args.resident_sha256:
            raise RuntimeError("resident cubic fallback does not match its parity-tested build")
    if not 1 <= args.minimum_groups <= 44:
        raise RuntimeError("invalid minimum group count")
    inventory = json.loads(args.manifest.read_bytes())
    layout = {c: j["group_index"] for j in inventory["jobs"] for c in j["global_ordinals"]}
    if inventory["groups"] != 44 or sorted(layout) != list(range(77)):
        raise RuntimeError("not the frozen group inventory")
    monitored = {pid: live_token(pid) for pid in args.wait_for_prefix_while}
    while True:
        found, repeat = select(args.leading_roots, "leading")
        groups = next((g for g in range(44) if g not in found), 44)
        if groups >= args.minimum_groups:
            break
        joint.log(event="mixed_prefix_wait", contiguous_groups=groups,
                  next_group=groups, ahead_groups=sorted(g for g in found if g > groups))
        if not any(token and live_token(pid) == token for pid, token in monitored.items()):
            raise RuntimeError("missing groups and neither checked producer is live")
        time.sleep(45)
    root = args.output.resolve()
    root.mkdir()
    subset = set(found) if args.include_ahead else set(range(groups))
    chosen = {g: found[g] for g in subset}
    lead_root, cube_root = root / "selected-leading", root / "selected-cubic"
    leads = stage(chosen, repeat, "leading", lead_root)
    cubic_roots = [*args.cubic_roots]
    for collection in args.cubic_collection:
        cubic_roots.extend(sorted(collection.glob("g*/cubic")))
    cubes, repeated_cubes = select(cubic_roots, "cubic")
    c_receipts = stage({g: r for g, r in cubes.items() if g in subset},
                       repeated_cubes, "cubic", cube_root)
    (root / "selection.json").write_text(json.dumps({
        "contiguous_groups": groups, "selected_groups": sorted(subset),
        "leading": leads, "cubic": c_receipts,
        "ahead_not_counted": sorted(set(found) - subset),
    }, indent=2)+"\n")
    args.leading_roots, args.cubic_roots = [lead_root], [cube_root]
    leading_out, joint_out = root / "leading", root / "joint"
    leading_out.mkdir()
    joint_out.mkdir()
    (joint_out / "cubic").mkdir()
    directory, receipt = leading.certify(
        args.manifest, args.rank_binary, args.leading_roots, leading_out, len(subset), subset)
    joint.certify(args, directory, receipt, layout, joint_out)


if __name__ == "__main__":
    main()
