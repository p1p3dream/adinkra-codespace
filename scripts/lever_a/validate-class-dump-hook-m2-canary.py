#!/usr/bin/env python3
"""Validate the cls-g-csp-shard class-filtered dump hook (--dump-class /
--dump-path, Phase 1) against the m=2 ladder anchor.

The m=2 L-side census is a known closed form: 15,000 solutions with
splitmix64 checksum 94e85bc1c8e786fd (results/four_color_cls_gmatrix_csp_
L_2blocks.json, itself cross-validated against the v1 engine and the
3^(n^2) oracle).  The hook is validated by dumping EVERY m=2 class and
checking, over the dumped JSONL alone:

  1. exactly 15,000 records, all distinct matrices, all 4x4 over {-1,0,1};
  2. the checksum recomputed INDEPENDENTLY from the dumped matrices equals
     the anchor (the per-record "hash" field is also cross-checked);
  3. every matrix squares to the same A (A is never read from anywhere:
     it is recovered as G^2 and required to agree across all records and
     with the artifact's stored class representatives);
  4. per-class counts and per-class checksums match the artifact.

Run: python3 scripts/lever_a/validate-class-dump-hook-m2-canary.py \
         [dump_dir] [artifact_json]
"""
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from garden_class_orbit_coverage import hash_intmat  # noqa: E402

DUMP_DIR = sys.argv[1] if len(sys.argv) > 1 else "/tmp/cls_m2_dump_canary/dump"
ARTIFACT = (sys.argv[2] if len(sys.argv) > 2 else
            os.path.join(HERE, "..", "..", "results",
                         "four_color_cls_gmatrix_csp_L_2blocks.json"))
M64 = (1 << 64) - 1

checks = []


def check(label, ok, info=""):
    checks.append(ok)
    print("[%s] %s%s" % ("PASS" if ok else "FAIL", label,
                         ("  (%s)" % info) if info else ""))


recs = []
for p in sorted(glob.glob(os.path.join(DUMP_DIR, "dump_*.jsonl"))):
    for line in open(p):
        if line.strip():
            recs.append(json.loads(line))
check("dump record count is exactly 15,000", len(recs) == 15000, "%d" % len(recs))

mats = [tuple(tuple(r) for r in rec["matrix"]) for rec in recs]
check("all matrices distinct", len(set(mats)) == 15000, "%d" % len(set(mats)))
check("all matrices 8x8 over {-1,0,1}",
      all(len(m) == 8 and all(len(row) == 8 and all(x in (-1, 0, 1) for x in row)
                              for row in m) for m in mats))

# G^2 must be the SAME A for every record (A recovered, never loaded).
def sq(m):
    return tuple(tuple(sum(m[i][k] * m[k][j] for k in range(8)) for j in range(8))
                 for i in range(8))


As = {sq(m) for m in mats}
check("all 15,000 matrices square to one common A", len(As) == 1)

# Independent checksum over dumped matrices + per-record hash agreement.
total = 0
ok_hash_fields = True
for rec, m in zip(recs, mats):
    h = hash_intmat(m)
    total = (total + h) & M64
    if int(rec["hash"], 16) != h:
        ok_hash_fields = False
check("per-record hash fields match independent recomputation", ok_hash_fields)
check("recomputed total checksum equals m=2 anchor 94e85bc1c8e786fd",
      total == 0x94E85BC1C8E786FD, "%016x" % total)

# Per-class counts and checksums vs the artifact.
art = json.load(open(ARTIFACT))
art_classes = {(c["nnz"], c["support"], tuple(c["ranks"])): c
               for c in art["classes"]}
by_class = {}
for rec, m in zip(recs, mats):
    key = (rec["nnz"], rec["support"], tuple(rec["ranks"][:4]))
    d = by_class.setdefault(key, [0, 0])
    d[0] += 1
    d[1] = (d[1] + hash_intmat(m)) & M64
check("dumped class key set equals artifact's 21 classes",
      set(by_class) == set(art_classes),
      "%d vs %d" % (len(by_class), len(art_classes)))
mism = [k for k, (n, cs) in by_class.items()
        if n != art_classes[k]["count"]
        or cs != int(art_classes[k]["checksum"], 16)]
check("per-class counts and checksums all match the artifact", not mism,
      "%d mismatched" % len(mism))

# The artifact's stored class reps must also square to the recovered A.
A = next(iter(As))
check("artifact class representatives square to the same A",
      all(sq(tuple(tuple(r) for r in c["rep"])) == A
          for c in art["classes"]))

print()
print("ALL CHECKS PASSED" if all(checks) else "CHECK FAILURES ABOVE")
sys.exit(0 if all(checks) else 1)
