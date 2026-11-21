#!/usr/bin/env python3
"""Independent Spin9 exterior-four scalar-channel multiplicity certificate."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
DIR=ROOT/"results/direct_splitting_fourform330_d1_20261031"
PRIMARY=DIR/"theta4_highest.json"
OUT=DIR/"theta4_highest_independent_audit.json"
TARGETS={"36":(2,2,0,0),"84":(2,2,2,0),"126":(2,2,2,2)}


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def wt(i):return tuple(1-2*((i>>(3-a))&1) for a in range(4))


def move(i,root):
    w=list(wt(i));w[root]+=2
    if root<3:w[root+1]-=2
    return next((j for j in range(16) if wt(j)==tuple(w)),None)


def sign(values):
    if len(set(values))<len(values):return 0
    return -1 if sum(values[i]>values[j] for i in range(len(values)) for j in range(i+1,len(values)))&1 else 1


def rank_mod(rows,n,p):
    basis={}
    for row in rows.values():
        v={j:x%p for j,x in row.items() if x%p}
        while v:
            pivot=min(v)
            if pivot not in basis:
                inv=pow(v[pivot],-1,p)
                basis[pivot]={k:z*inv%p for k,z in v.items()}
                break
            z=v[pivot];old=basis[pivot]
            v={k:(v.get(k,0)-z*old.get(k,0))%p for k in set(v)|set(old)}
            v={k:x for k,x in v.items() if x}
    return len(basis)


def main():
    p=json.loads(PRIMARY.read_text())
    summary={};total={label:0 for label in TARGETS}
    for k in range(5):
        summary[str(k)]={}
        for label,target in TARGETS.items():
            columns=[(r,a) for r in itertools.combinations(range(16),k)
                     for a in itertools.combinations(range(16),4-k)
                     if tuple(sum(wt(i)[b] for i in r+a) for b in range(4))==target]
            index={x:i for i,x in enumerate(columns)}
            rows=defaultdict(dict)
            for j,(r,a) in enumerate(columns):
                for root in range(4):
                    for factor,part in enumerate((r,a)):
                        for pos,i in enumerate(part):
                            moved=move(i,root)
                            if moved is None:continue
                            y=list(part);y[pos]=moved;s=sign(y)
                            if not s:continue
                            key=(root,tuple(sorted(y)),a) if factor==0 else (root,r,tuple(sorted(y)))
                            rows[key][j]=rows[key].get(j,0)+s
            saved=p["modules"][str(k)][label]
            assert len(columns)==saved["weight_columns"]
            null=[]
            for basis_vector in saved["basis"]:
                v=[0]*len(columns)
                for r,a,c in basis_vector:v[index[(tuple(r),tuple(a))]]=c
                assert all(sum(x*v[j] for j,x in row.items())==0 for row in rows.values())
                null.append(v)
            ranks=[rank_mod(rows,len(columns),prime) for prime in (65521,65537)]
            assert all(rank==len(columns)-len(null) for rank in ranks)
            assert len(null)==saved["multiplicity"]
            # A modular rank n-m plus m independent rational nullvectors
            # proves the exact rational rank and multiplicity.
            total[label]+=len(null)
            summary[str(k)][label]={"weight_columns":len(columns),"raising_rows":len(rows),
                                    "rank_mod_65521_65537":ranks,"multiplicity":len(null)}
    assert total=={"36":6,"84":7,"126":10}
    report={"schema":"strict-fourform330-w320-theta4-highest-independent-audit-v1",
            "passed":True,"primary_sha256":sha(PRIMARY),"modules":summary,
            "multiplicities":total,"external_scalar_channels":total["36"]+2*total["84"]+total["126"],
            "scope":"Independent exterior-four Spin9 weight-space raising matrices and two-prime exact-rank lower bounds, matched to checked rational nullvectors. This proves 30 abstract scalar correction channels before physical transport; no W320 image or lifting conclusion."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(OUT.relative_to(ROOT)),"sha256":sha(OUT),"multiplicities":total}))


if __name__=="__main__":main()
