#!/usr/bin/env python3
"""Exact rational backsolve on the frozen selected j7+j8 response matrix."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    matrix_path=BASE/"theta12_j7_j8_fixed2_coupled_matrix_v2.json"
    receipt_path=BASE/"theta12_j7_j8_fixed2_joint_exact_response_v2.json"
    matrix=json.loads(matrix_path.read_text())
    receipt=json.loads(receipt_path.read_text())
    assert matrix["passed"] and receipt["passed"]
    assert digest(matrix_path)==receipt["matrix_sha256"]
    corrections=[[Fraction(n,d) for n,d in column]
                 for column in matrix["nuisance_columns"]]
    sources=[[Fraction(n,d) for n,d in column]
             for column in matrix["source_columns"]]
    assert len(corrections)==153 and len(sources)==2
    assert all(len(column)==202 for column in corrections+sources)
    active=receipt["active_target_real_imag_rows"]
    assert active==list(range(0,202,2))
    assert all(not column[i] for column in corrections+sources
               for i in range(1,202,2))
    cert=receipt["modular_ranks"]["65521"]
    pivot_rows=cert["pivot_rows"]
    pivot_columns=cert["pivot_columns"]
    assert pivot_rows==active and len(pivot_columns)==101
    assert cert["pivot_minor_det_mod_prime"]==8851
    # Fraction row elimination on an invertible 101-by-101 submatrix.
    rows=[[corrections[j][i] for j in pivot_columns]
          +[-source[i] for source in sources]
          for i in active]
    width=len(pivot_columns)
    for j in range(width):
        pivot=next((i for i in range(j,width) if rows[i][j]),None)
        assert pivot is not None
        rows[j],rows[pivot]=rows[pivot],rows[j]
        head=rows[j][j]
        for k in range(j,width+2):rows[j][k]/=head
        for i in range(width):
            if i==j:continue
            factor=rows[i][j]
            if factor:
                for k in range(j,width+2):rows[i][k]-=factor*rows[j][k]
    assert all(rows[i][j]==(i==j) for i in range(width)
               for j in range(width))
    solutions=[]
    for source_index,source in enumerate(sources):
        coefficients=[Fraction(0)]*len(corrections)
        for pivot,position in enumerate(pivot_columns):
            coefficients[position]=rows[pivot][width+source_index]
        assert all(source[i]+sum(c*column[i]
                                 for c,column in zip(coefficients,corrections)
                                 if c)==0 for i in range(202))
        solutions.append(coefficients)
    # A one-entry source mutation must violate at least one selected row.
    mutated=list(sources[0]);mutated[0]+=1
    assert any(mutated[i]+sum(c*column[i]
                              for c,column in zip(solutions[0],corrections)
                              if c) for i in active)
    result={
        "schema":"strict330-j7-j8-fixed2-exact-backsolve-v1",
        "passed":True,
        "scope":"Two displayed source directions admit exact correction on the 101 selected invariant target channels, including cross-grade k8 coefficients. This does not cover the full j7/j8 target, earlier j6 compatibility after new corrections, or a full regular first lift.",
        "target_real_imag_rows":202,
        "active_real_rows":101,
        "imaginary_zero_rows":101,
        "nuisance_columns":153,
        "nuisance_rank_over_Q":101,
        "nonzero_modular_minor":{
            "prime":65521,
            "determinant":8851,
            "rows":pivot_rows,
            "columns":pivot_columns,
        },
        "source_labels":[37,38],
        "solution_sparse_rows":[
            [[j,[value.numerator,value.denominator]]
             for j,value in enumerate(solution) if value]
            for solution in solutions],
        "all_202_rational_rows_cancelled_for_both":True,
        "source_one_entry_mutation_detected":True,
        "bindings":{
            str(matrix_path.relative_to(ROOT)):digest(matrix_path),
            str(receipt_path.relative_to(ROOT)):digest(receipt_path),
            str(Path(__file__).relative_to(ROOT)):digest(Path(__file__)),
        },
    }
    output=BASE/"theta12_j7_j8_fixed2_exact_backsolve_v1.json"
    output.write_text(json.dumps(result,sort_keys=True,indent=2)+"\n")
    print(json.dumps({"receipt":str(output.relative_to(ROOT)),
                      "sha256":digest(output),
                      "solution_supports":[sum(bool(x) for x in row)
                                           for row in solutions]}))


if __name__=="__main__":main()
