#!/usr/bin/env python3
"""Independent exact sparse-row audit of complete grade-16 source screen."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade16_geometric_independent_audit import parse, rank_mod


ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
RUN=P06/"curvature-fourform-grade16-geometric-stream-v1"


def sha(path:Path)->str:return hashlib.sha256(path.read_bytes()).hexdigest()


def scan_rank(columns:list[list[dict[int,int]]], channels:tuple[int,...], width:int)->tuple[int,int]:
    prime=2147483647
    pivots=[]
    basis=[]
    count=0
    for channel in channels:
        cells=set().union(*(col[channel].keys() for col in columns))
        for cell in cells:
            count+=1
            row=[col[channel].get(cell,0)%prime for col in columns]
            for pivot, normalized in zip(pivots,basis):
                v=row[pivot]
                if v:row=[(x-v*y)%prime for x,y in zip(row,normalized)]
            pivot=next((i for i,v in enumerate(row) if v),None)
            if pivot is not None:
                inv=pow(row[pivot],-1,prime)
                pivots.append(pivot)
                basis.append([(x*inv)%prime for x in row])
    return len(basis),count


def main()->None:
    path=P06/"actual-image-curvature-fourform-grade16-full13-stream-rank.json"
    d=json.loads(path.read_text())
    assert d["passed"] and d["complete_grade16_strict_regular_source_family"]
    names=d["ordered_columns"]
    assert len(names)==13 and len(set(names))==13
    degree={"q1-theta18-00100":14,"q2-theta20-00010":12,"q3-theta22-00100":10,
            "q4-theta24-00010":8,"q5-theta26-00100":6,"q6-theta28-00010":4,
            "q7-theta30-00100":2,"q1-theta18-00100-copy1":14,
            "q3-theta22-20100-copy1":10,"q3-theta22-20100-copy3":10,
            "aux-20010-theta24-copy1":8,"aux-20010-theta24-copy2":8,
            "aux-20100-theta26-copy1":6}
    assert set(names)==set(degree)
    columns=[]
    for name in names:
        p=RUN/f"{name}.bin"
        assert sha(p)==d["modes"][name]["primary_sha256"]
        columns.append(parse(p,degree[name]))
        for mode in ("replay","memcheck","synccheck"):
            assert sha(RUN/f"{name}-{mode}.bin")==sha(p)
        assert sha(RUN/f"{name}-mutation.bin")!=sha(p)
    results={}
    for branch,op in (("plus",1),("minus",2)):
        saved=d["branch_results"][branch]
        vectors=saved["integer_kernel_basis"]
        assert len(vectors)==10 and all(len(v)==13 for v in vectors)
        assert rank_mod(vectors)==10
        witness=[x["row"] for x in saved["constraint_witnesses"]]
        assert rank_mod(witness)==3
        count=0
        for channel in (op,3):
            cells=set().union(*(col[channel].keys() for col in columns))
            for cell in cells:
                row=[col[channel].get(cell,0) for col in columns]
                assert all(sum(x*y for x,y in zip(row,v))==0 for v in vectors)
                count+=1
        assert count==saved["constraint_rows_checked"]==60612
        joint_rank,joint_count=scan_rank(columns,(op,3,0),13)
        assert joint_rank==saved["constraint_plus_image_rank"]==7
        assert joint_count==saved["joint_rows_checked"]==69658
        assert saved["image_rank_on_constrained_kernel"]==4
        results[branch]={"constraint_rank":3,"kernel_dimension":10,"constraint_rows":count,
                         "joint_rank_mod_2147483647":joint_rank,"joint_rows":joint_count}
    assert not d["branch_kernel_bases_identical"]
    assert d["branch_results"]["plus"]["integer_kernel_basis"]!=d["branch_results"]["minus"]["integer_kernel_basis"]
    out=P06/"actual-image-curvature-fourform-grade16-full13-independent-audit.json"
    receipt={"schema":"p06-grade16-full13-independent-audit-v1","passed":True,
             "input_sha256":{str(path.relative_to(ROOT)):sha(path)},
             "source_columns":13,"branches":results,
             "source_completeness_inputs_bound":list(d["input_sha256"]),
             "scope":"Complete homogeneous grade16 strict regular-G4 source rank on nonnull longitudinal120, using the 13 typed target lines. Independent sparse parser, exact integer kernel residuals, modular rank lower bounds and all-row joint rank. No null selector, mixed-grade, image-only descent or off-shell inference."}
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(out,sha(out))


if __name__=="__main__":main()
