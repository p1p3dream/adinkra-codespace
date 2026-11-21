#!/usr/bin/env python3
"""Independent abstract k3/k5 factor swap and k4/36 highest audit."""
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
OUT = BASE / "theta8_swap_k4_independent_audit.json"
TARGETS = {"36": (2,2,0,0), "84": (2,2,2,0), "126": (2,2,2,2)}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def phase(items):
    if len(set(items)) != len(items):
        return 0
    return -1 if sum(items[i] > items[j] for i in range(len(items))
                     for j in range(i+1, len(items))) & 1 else 1


def weight_columns(k, target):
    return [(r,a) for r in itertools.combinations(range(16), k)
            for a in itertools.combinations(range(16), 8-k)
            if tuple(sum(spin.sw(s)[i] for s in r+a) for i in range(4)) == target]


def raising_rows(columns):
    rows = defaultdict(dict)
    for col,(radical,active) in enumerate(columns):
        for root in range(4):
            for factor,items in enumerate((radical,active)):
                for slot,old in enumerate(items):
                    new = spin.spin_raise(old,root)
                    if new is None:
                        continue
                    moved = items[:slot]+(new,)+items[slot+1:]
                    sign = phase(moved)
                    if not sign:
                        continue
                    key = (root,tuple(sorted(moved)),active) if factor==0 else (root,radical,tuple(sorted(moved)))
                    rows[key][col] = sign
    return rows


def main():
    swap = {}
    for label,target in TARGETS.items():
        path3 = BASE / f"theta8_highest_k3_{label}.json"
        path5 = BASE / f"theta8_highest_k5_{label}.json"
        d3,d5 = (json.loads(path.read_text()) for path in (path3,path5))
        assert d3["passed"] and d5["passed"]
        columns3 = weight_columns(3,target)
        columns5 = weight_columns(5,target)
        assert len(columns3)==len(columns5)==d3["weight_columns"]==d5["weight_columns"]
        map5 = {column:i for i,column in enumerate(columns5)}
        permutation = [map5[(a,r)] for r,a in columns3]
        assert len(set(permutation))==len(permutation)
        # Check every raising edge, not just a sample: swap maps each k3 edge
        # to the same signed k5 edge under a row permutation.
        rows3 = raising_rows(columns3)
        rows5 = raising_rows(columns5)
        assert len(rows3)==len(rows5)==d3["raising_rows"]==d5["raising_rows"]
        for key,row in rows3.items():
            root,r,a = key
            partner = (root,a,r)
            assert {permutation[col]:value for col,value in row.items()} == rows5[partner]
        assert len(d3["basis"])==len(d5["basis"])
        for source, target_seed in zip(d3["basis"], d5["basis"]):
            assert [[a,r,value] for r,a,value in source] == target_seed
        swap[label] = {"weight_columns":len(columns3),"raising_rows":len(rows3),
                       "multiplicity":len(d3["basis"]),
                       "k3_sha256":sha(path3),"k5_sha256":sha(path5)}
        print("swap",label,len(columns3),len(rows3),flush=True)
    label="36"
    path=BASE/"theta8_highest_k4_36.json"
    receipt=json.loads(path.read_text())
    columns=weight_columns(4,TARGETS[label])
    rows=raising_rows(columns)
    assert len(columns)==receipt["weight_columns"]==16176
    assert len(rows)==receipt["raising_rows"]==36232
    indices={column:i for i,column in enumerate(columns)}
    for seed in receipt["basis"]:
        dense={indices[(tuple(r),tuple(a))]:value for r,a,value in seed}
        assert dense and all(sum(value*dense.get(col,0) for col,value in row.items())==0
                             for row in rows.values())
    pivots,_=sparse_echelon(list(rows.values()),len(columns),PRIME)
    assert len(pivots)==receipt["rank"]==16165
    assert len(columns)-len(pivots)==receipt["multiplicity"]==11
    report={"schema":"direct-splitting-fourform330-theta8-swap-k4-independent-audit-v1",
            "passed":True,"k3_k5_swap":swap,
            "k4_36":{"weight_columns":len(columns),"raising_rows":len(rows),
                     "modular_rank":len(pivots),"exact_seed_residuals_zero":len(receipt["basis"]),
                     "primary_sha256":sha(path)},
            "scope":"Abstract theta8 k3-to-k5 full signed-row permutation and one k4/36 highest kernel only. Physical transport, projected derivative, theta7 residual and full lift remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":
    main()
