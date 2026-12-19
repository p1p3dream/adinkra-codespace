#!/usr/bin/env python3
"""Extract the exact j6-selected source kernel and its j5 scalar map."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def q(pair):
    return Fraction(*pair)


def rank(columns):
    basis={}
    for source in columns:
        v=list(source)
        for p in sorted(basis):
            f=v[p]
            if f:v=[a-f*b for a,b in zip(v,basis[p])]
        p=next((i for i,x in enumerate(v) if x),None)
        if p is not None:
            h=v[p];basis[p]=[x/h for x in v]
    return len(basis)


def main():
    joined_path=BASE/"theta12_j6_all42_selected_join_v1.json"
    scalar_path=BASE/"theta12_full_j5_exact_survivor_scalar_v1.json"
    joined=json.loads(joined_path.read_text())
    scalar=json.loads(scalar_path.read_text())
    assert joined["passed"] and scalar["passed"]
    columns=[[q(value) for value in col] for col in
             joined["selected_null_columns"]+joined["selected_source_columns"]]
    assert len(columns)==50 and all(len(col)==32 for col in columns)
    matrix=[[column[row] for column in columns] for row in range(32)]
    pivots=[]
    used=0
    for col in range(50):
        pivot=next((row for row in range(used,32) if matrix[row][col]),None)
        if pivot is None:continue
        matrix[used],matrix[pivot]=matrix[pivot],matrix[used]
        head=matrix[used][col]
        matrix[used]=[x/head for x in matrix[used]]
        for row in range(32):
            if row==used:continue
            factor=matrix[row][col]
            if factor:matrix[row]=[a-factor*b for a,b in zip(matrix[row],matrix[used])]
        pivots.append(col);used+=1
    assert used==10 and len(pivots)==10
    kernel=[]
    free_source_indices=[]
    for free in range(8,50):
        if free in pivots:continue
        vector=[Fraction(0)]*50
        vector[free]=1
        for row,pivot in enumerate(pivots):vector[pivot]=-matrix[row][free]
        assert all(sum(columns[col][row]*vector[col] for col in range(50))==0
                   for row in range(32))
        kernel.append(vector)
        free_source_indices.append(free-8)
    assert len(kernel)==35
    source_vectors=[v[8:] for v in kernel]
    assert rank(source_vectors)==35
    j5_rows=[[q(x) for x in scalar["scalar_rows"][row]] for row in (14,16)]
    j5_response=[[sum(row[i]*v[i] for i in range(42)) for v in source_vectors]
                 for row in j5_rows]
    assert rank(j5_response)==2
    independent=[]
    for i in range(35):
        if rank([[j5_response[row][j] for row in range(2)]
                 for j in independent+[i]])>len(independent):independent.append(i)
        if len(independent)==2:break
    assert len(independent)==2
    original_indices=[scalar["source_kernel_free_relation_indices"].index(x)
                      for x in (30,31)]
    original_compatible=[]
    for index in original_indices:
        original_compatible.append(
            rank(columns[:8]+[columns[8+index]])==rank(columns[:8]))
    report={
        "schema":"direct-splitting-fourform330-theta12-j6-selected-kernel-j5-v1",
        "passed":True,
        "selected_null_source_rank":10,
        "selected_source_kernel_dimension":35,
        "j5_scalar_rank_on_selected_kernel":2,
        "source_free_indices":free_source_indices,
        "pivot_domain_columns":pivots,
        "kernel_source_vectors":[[[x.numerator,x.denominator] for x in v]
                                 for v in source_vectors],
        "kernel_null_adjustments":[[[x.numerator,x.denominator] for x in v[:8]]
                                   for v in kernel],
        "j5_scalar_response":[[[x.numerator,x.denominator] for x in row]
                              for row in j5_response],
        "two_scalar_witness_kernel_indices":independent,
        "original_free30_31_individually_compatible":original_compatible,
        "bindings":{str(path.relative_to(ROOT)):digest(path)
                    for path in (joined_path,scalar_path)},
        "boundary":"Exact source kernel for 16 selected j6 rows only, not the complete j6 target or full first lift. The two j5 scalar directions are necessary-space visibility, not lifts.",
    }
    out=BASE/"theta12_j6_selected_kernel_j5_v1.json"
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(out.relative_to(ROOT)),"sha256":digest(out),
                      "dimension":35,"scalar_rank":2,
                      "scalar_witnesses":independent,
                      "free_indices":[free_source_indices[i] for i in independent],
                      "original_compatible":original_compatible}))


if __name__=="__main__":main()
