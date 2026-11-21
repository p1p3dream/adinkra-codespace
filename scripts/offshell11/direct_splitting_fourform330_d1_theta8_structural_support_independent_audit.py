#!/usr/bin/env python3
"""Independent residual-coordinate support screen for bounded theta-eight routes."""
from __future__ import annotations

import gzip
import hashlib
import itertools
import json
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta6_image as image
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
PRIMARY=BASE/"theta8_structural_support.json"
RESIDUAL=BASE/"theta7_residual_sparse.json.gz"
OUT=BASE/"theta8_structural_support_independent_audit.json"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    primary=json.loads(PRIMARY.read_text())
    assert primary["passed"]
    with gzip.open(RESIDUAL,"rt") as handle:rows=json.load(handle)["rows"]
    assert len(rows)==primary["residual_rows"]==721136
    g,c,h=scalar.frame()
    gamma=[g[1]+g[6],g[1]-g[6]]+h
    metric=[1,-1]+[1]*9
    dual=[c@x@(-c) for x in gamma]
    reach={label:set() for label in ("36","84","126")}
    for ext in itertools.combinations(range(11),4):
        boundary=(0 in ext)+(1 in ext)
        label=("126","84","36")[boundary]
        _,raw=jet.matrices(gamma,c,metric,ext)
        projected,_=jet.project(raw,dual,metric)
        for beta in range(32):
            for a in range(11):
                for alpha in range(32):
                    if projected[a][alpha,beta]:
                        reach[label].add((a,alpha,beta))
    assert {key:len(value) for key,value in reach.items()}==primary["operator_action_channels"]
    counts={(degree,label):0 for degree in (2,3,4,5) for label in reach}
    examples={}
    for a,alpha,mask,_,_ in rows:
        radical=(mask&65535).bit_count()
        for degree in (radical,radical+1):
            if degree not in (2,3,4,5):continue
            candidates=[beta for beta in range(32)
                        if not mask&(1<<beta) and radical+(beta<16)==degree]
            for label,channels in reach.items():
                possible=any((a,alpha,beta) in channels for beta in candidates)
                counts[degree,label]+=possible
                if possible and (degree,label) not in examples:
                    beta=next(beta for beta in candidates if (a,alpha,beta) in channels)
                    examples[(degree,label)]=[a,alpha,mask,beta]
    expected={(int(k),label):value for k,row in primary["possible_residual_coordinates"].items()
              for label,value in row.items()}
    assert counts==expected
    assert all(not counts[k,label] for k,label in ((2,"36"),(2,"126"),(3,"84"),
                                                   (4,"36"),(4,"126"),(5,"84")))
    zero=primary["zero_support_mutation"]
    a,alpha,mask=zero["target_coordinate"]
    beta=zero["added_action_channel"][2]
    assert (a,alpha,beta) not in reach["36"]
    assert (mask&65535).bit_count()==2 and beta>=16 and not mask&(1<<beta)
    report={"schema":"direct-splitting-fourform330-theta8-structural-support-independent-audit-v1",
            "passed":True,"residual_rows":len(rows),
            "operator_action_channels":{label:len(channels) for label,channels in reach.items()},
            "possible_residual_coordinates":{str(k):{label:counts[k,label] for label in reach}
                                             for k in (2,3,4,5)},
            "positive_support_canaries":{f"{k}/{label}":value for (k,label),value in examples.items()},
            "negative_support_canary":zero,
            "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in (PRIMARY,RESIDUAL)},
            "scope":"Independent full existing-residual-coordinate support count using directly rebuilt projected P320 matrices, k/external parity and source-deletion bit rule. Zero support excludes only projection on the existing theta-seven residual coordinates; off-support spill and full theta-eight lift remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),report["possible_residual_coordinates"])


if __name__=="__main__":main()
