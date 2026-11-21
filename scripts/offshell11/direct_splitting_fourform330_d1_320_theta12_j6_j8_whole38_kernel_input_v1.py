#!/usr/bin/env python3
"""Prepare an exact 18-source right-kernel solve on the selected target."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"


def digest(path):return sha256(path.read_bytes()).hexdigest()


def main():
    nuisance_path=BASE/"theta12_j6_j8_fixed2_joint_matrix_v1.json"
    source_path=BASE/"theta12_j6_j8_whole38_joint_matrix_v1.json"
    pivot_path=BASE/"theta12_j6_j8_whole38_scalar_dual_input_v1.json"
    nuisance_data=json.loads(nuisance_path.read_text())
    source_data=json.loads(source_path.read_text())
    pivot=json.loads(pivot_path.read_text())
    assert nuisance_data["passed"] and source_data["passed"] and pivot["passed"]
    assert digest(nuisance_path)==pivot["nuisance_matrix_sha256"]
    assert digest(source_path)==pivot["source_matrix_sha256"]
    columns=[[Fraction(n,d) for n,d in col]
             for col in nuisance_data["nuisance_columns"]+source_data["source_columns"]]
    assert len(columns)==273
    rows=pivot["pivot_target_rows"]
    chosen=pivot["pivot_domain_columns"]
    free=[i for i in range(235,273) if i not in chosen]
    assert len(chosen)==194 and len(free)==18
    input_path=BASE/"theta12_j6_j8_whole38_kernel_flint_input_v1.tsv"
    with input_path.open("w") as f:
        f.write("194 18\n")
        for row in rows:
            f.write("\t".join(map(str,[columns[j][row] for j in chosen+free]))+"\n")
    report={
        "schema":"strict330-j6-j8-whole38-kernel-input-v1",
        "passed":True,
        "pivot_target_rows":rows,
        "pivot_domain_columns":chosen,
        "free_source_domain_columns":free,
        "free_source_labels":[source_data["source_labels"][i-235] for i in free],
        "nuisance_matrix_sha256":digest(nuisance_path),
        "source_matrix_sha256":digest(source_path),
        "pivot_receipt_sha256":digest(pivot_path),
        "input_sha256":digest(input_path),
        "scope":"Modular pivot selection and exact input assembly; no rational kernel claim until all 428 target rows are checked.",
    }
    output=BASE/"theta12_j6_j8_whole38_kernel_input_v1.json"
    output.write_text(json.dumps(report,sort_keys=True,indent=2)+"\n")
    print(json.dumps({"receipt":str(output.relative_to(ROOT)),
                      "sha256":digest(output),"free_labels":report["free_source_labels"]}))


if __name__=="__main__":main()
