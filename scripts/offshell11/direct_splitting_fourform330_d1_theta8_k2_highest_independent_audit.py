#!/usr/bin/env python3
"""Independent k2 theta8 highest-weight rank and basis residual audit."""
from __future__ import annotations
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts/offshell11"))
from generate_level18_direct_kernels import PRIME, sparse_echelon
import p06_grade24_h3_type768_highest_gate as spin

BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
OUT = BASE / "theta8_k2_highest_independent_audit.json"
TARGETS = {"36": (2,2,0,0), "84": (2,2,2,0), "126": (2,2,2,2)}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sign(items):
    if len(set(items)) < len(items):
        return 0
    return -1 if sum(items[i] > items[j] for i in range(len(items))
                     for j in range(i+1,len(items))) & 1 else 1


def main():
    results = {}
    for label, target in TARGETS.items():
        path = BASE / f"theta8_highest_k2_{label}.json"
        receipt = json.loads(path.read_text())
        assert receipt["passed"] and receipt["radical_degree"] == 2
        assert receipt["external_type"] == label
        columns = [(r,a) for r in itertools.combinations(range(16),2)
                   for a in itertools.combinations(range(16),6)
                   if tuple(sum(spin.sw(x)[j] for x in r+a) for j in range(4)) == target]
        assert len(columns) == receipt["weight_columns"]
        rows = defaultdict(dict)
        for col,(radical,active) in enumerate(columns):
            for root in range(4):
                for part,items in enumerate((radical,active)):
                    for slot,old in enumerate(items):
                        new = spin.spin_raise(old,root)
                        if new is None:
                            continue
                        changed = items[:slot]+(new,)+items[slot+1:]
                        phase = sign(changed)
                        if not phase:
                            continue
                        key=(root,tuple(sorted(changed)),active) if part==0 else (root,radical,tuple(sorted(changed)))
                        rows[key][col] = phase
        assert len(rows) == receipt["raising_rows"]
        bases = []
        col_index = {key:i for i,key in enumerate(columns)}
        for vector in receipt["basis"]:
            dense = {col_index[(tuple(r),tuple(a))]:value for r,a,value in vector}
            assert dense and all(sum(value*dense.get(col,0) for col,value in row.items())==0
                                 for row in rows.values())
            bases.append(dense)
        pivots,_ = sparse_echelon(list(rows.values()),len(columns),PRIME)
        rank = len(pivots)
        assert rank == receipt["rank"]
        assert len(columns)-rank == receipt["multiplicity"] == len(bases)
        results[label] = {"primary_sha256":sha(path),"weight_columns":len(columns),
                          "raising_rows":len(rows),"modular_rank":rank,
                          "exact_verified_nullity":len(bases)}
        print(label,len(columns),rank,flush=True)
    result = {"schema":"direct-splitting-fourform330-theta8-k2-highest-independent-audit-v1",
              "passed":True,"results":results,
              "scope":"Three exact abstract k2 theta8 Spin9 highest kernels only. Physical transport, projected derivative rank, and theta7/theta8 lift remain open."}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
