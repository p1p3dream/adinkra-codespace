#!/usr/bin/env python3
"""Reproduce a selected cubic rank snapshot by resolving its sealed input hashes."""

from argparse import ArgumentParser, Namespace
from hashlib import sha256
import json
from pathlib import Path

from seal_canonical_projected_merged_cubic_rank import certify
from verify_canonical_resident_cubic import require


def read(path):
    return json.loads(path.read_bytes())


def paths(roots, names):
    for root in roots:
        for name in names:
            yield from sorted(root.rglob(name))


def resolve(roots, names, expected, label, *, rows=False):
    for path in paths(roots,names):
        if sha256(path.read_bytes()).hexdigest() != expected:
            continue
        if rows:
            payload = path.with_suffix(".rows")
            if not payload.is_file() or sha256(payload.read_bytes()).hexdigest() != rows:
                continue
        return path
    raise ValueError(f"missing sealed {label}: {expected}")


def replay(snapshot, anchor, extra):
    expected = read(snapshot)
    require(expected["schema"] == "11d-canonical-merged-cubic-projected-rank-v1", "not a selected rank snapshot")
    roots = [anchor,*extra]
    pairs = []
    for k, src in sorted(expected["source_receipts"].items(),key=lambda item:int(item[0])):
        g = int(k)
        shard = resolve(roots,[f"cubic-g{g:02}-w*.json"],src["report_sha256"],f"group {g} report with payload",
                        rows=src["payload_sha256"])
        terminal = resolve(roots,[f"terminal-g{g}.json",f"leading-g{g:02}-w*.json"],src["terminal_sha256"],
                           f"group {g} independent source")
        digest = src["reciprocal_ledger_sha256"]
        ledger = resolve(roots,sorted({f"pair-support-g{g}.json",f"pair-support-g{g:02}.json"}),digest,
                         f"group {g} reciprocal ledger") if digest else Path("-")
        pairs.append((shard,terminal,ledger))
    args = Namespace(manifest=anchor/"manifest.json",b5_reference=anchor/"b5-canonical-reference.json",
                     routed_selection=anchor/"routed/selection.json",routed_seal=anchor/"routed/full-raw-joint-minor-local.json",
                     routed_manifest=anchor/"routed/p3-production-manifest.json",triples=expected["merged_monomial_ordinals"],
                     source=pairs)
    result = certify(args)
    require(json.loads(json.dumps(result)) == expected,
            "recomputed rank snapshot differs from the supplied one")
    return result


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("snapshot",type=Path)
    p.add_argument("anchor",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--also",type=Path,action="append",default=[])
    a = p.parse_args()
    result = replay(a.snapshot,a.anchor,a.also)
    with a.output.open("x") as dst:
        json.dump(result,dst,indent=2,sort_keys=True)
        dst.write("\n")
