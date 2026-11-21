#!/usr/bin/env python3
"""Independent exact sparse-row audit of the grade20 G4 source closure."""

import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"docs/11d-offshell-work/P06"
RUN=BASE/"curvature-fourform-grade24-longitudinal-stream-v1"
CLOSURE=BASE/"actual-image-curvature-fourform-grade20-complete-source-closure.json"
OUT=BASE/"actual-image-curvature-fourform-grade20-source-closure-independent-audit.json"
NAMES=("q0-theta24","q1-theta26","q2-theta28-00010","q3-theta30")
COEFF=(-3,-10,24,154)


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    data=path.read_bytes()
    assert data[:8]==b"P06GAV1\0"
    cells,grade=struct.unpack_from("<II",data,8)
    assert cells==1639960
    cursor=16;blocks=[]
    for _ in range(4):
        count=struct.unpack_from("<I",data,cursor)[0];cursor+=4
        block={}
        for cell,value in struct.iter_unpack("<Iq",data[cursor:cursor+12*count]):
            assert cell not in block and value
            block[cell]=value
        cursor+=12*count
        blocks.append(block)
    assert cursor==len(data)
    return grade,blocks


def det3(a):
    return (a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])
           -a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])
           +a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]))


def rank_q(matrix):
    rows=[[Fraction(x) for x in row] for row in matrix]
    rank=0
    for col in range(len(rows[0])):
        pivot=next((i for i in range(rank,len(rows)) if rows[i][col]),None)
        if pivot is None:continue
        rows[rank],rows[pivot]=rows[pivot],rows[rank]
        z=rows[rank][col]
        rows[rank]=[x/z for x in rows[rank]]
        for i in range(rank+1,len(rows)):
            z=rows[i][col]
            if z:rows[i]=[x-z*y for x,y in zip(rows[i],rows[rank])]
        rank+=1
    return rank


def main():
    saved=json.loads(CLOSURE.read_text())
    assert saved["passed"]
    assert saved["complete_classification_valid"] is False
    columns=[]
    bindings={str(CLOSURE.relative_to(ROOT)):sha(CLOSURE)}
    for name,expected_grade in zip(NAMES,(8,6,4,2)):
        path=RUN/f"{name}.bin"
        grade,blocks=read(path)
        assert grade==expected_grade
        assert sha(path)==saved["input_sha256"][str(path.relative_to(ROOT))]
        report=RUN/f"{name}.json"
        assert sha(report)==saved["input_sha256"][str(report.relative_to(ROOT))]
        assert json.loads(report.read_text())["matrix_checks"]==1639960
        bindings[str(path.relative_to(ROOT))]=sha(path)
        columns.append(blocks)
    rank_receipts={}
    for label,operator in (("C_plus",1),("C_minus",2)):
        support={}
        rows=[]
        for op in (operator,3):
            all_keys=sorted(set().union(*(set(col[op]) for col in columns)))
            support["M_sigma" if op==operator else "N_old"]=len(all_keys)
            for cell in all_keys:
                row=[col[op].get(cell,0) for col in columns]
                assert sum(x*y for x,y in zip(row,COEFF))==0
                rows.append(row)
        assert len(rows)==60612
        assert rank_q(rows[:3])<=3
        witness=saved["branches"][label]["separating_rows"]
        minor_rows=[[col[op].get(cell,0) for col in columns] for op,cell in witness]
        determinant=det3([row[:3] for row in minor_rows])
        assert determinant!=0 and determinant==saved["branches"][label]["first_three_column_minor"]
        assert rank_q(minor_rows)==3
        assert support==saved["branches"][label]["all_row_support_checked"]
        rank_receipts[label]={"support":support,"separating_minor":determinant,"kernel":COEFF}
    image={}
    for cell in set().union(*(set(col[0]) for col in columns)):
        value=sum(COEFF[j]*columns[j][0].get(cell,0) for j in range(4))
        if value:image[cell]=value
    assert len(image)==548 and image[77186]==1140480
    # A=z wedge B at p=z has i_p A=B and P_G A=p wedge B=A.
    # Thus the archived longitudinal grade24 columns have the same
    # normalization as the grade20 P_G precomposition columns at p²=1.
    result={
        "schema":"p06-grade20-four-column-subfamily-independent-audit-v2",
        "input_sha256":bindings,
        "all_row_support_and_exact_minor":rank_receipts,
        "Fhat_unique_line_support":len(image),
        "Fhat_canary":[77186,image[77186]],
        "unit_nonnull_normalization":"P_G(z wedge B)=z wedge B at z²=1; all four precomposition columns equal the archived grade24 longitudinal columns without extra factors.",
        "scope":"Independent sparse-row rank, normalization, and nonzero-image check on only the four tested columns. This is not a complete grade20 source-level classification: regular-kernel analysis leaves at least q1 00100 and q3 20100 open. No selector or image-only claim."
    }
    OUT.write_text(json.dumps(result,sort_keys=True,indent=2)+"\n")
    print(OUT,sha(OUT))


if __name__=="__main__":main()
