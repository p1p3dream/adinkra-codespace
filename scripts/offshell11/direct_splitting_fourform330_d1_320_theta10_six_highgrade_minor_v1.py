#!/usr/bin/env python3
"""Extract a characteristic-zero j9 rank witness from the sealed response."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'

def sha(path):return sha256(path.read_bytes()).hexdigest()
def q(x):return Fraction(*x)
def pair(x):return [x.numerator,x.denominator]

def determinant(matrix):
    a=[row[:] for row in matrix]
    out=Fraction(1)
    for c in range(len(a)):
        i=next(i for i in range(c,len(a)) if a[i][c])
        if i!=c:a[i],a[c]=a[c],a[i];out=-out
        pivot=a[c][c];out*=pivot
        for k in range(c+1,len(a)):
            scale=a[k][c]/pivot
            a[k]=[x-scale*y for x,y in zip(a[k],a[c])]
    return out

def main():
    source=BASE/'theta10_six_highgrade_momentum_v1.json'
    data=json.loads(source.read_text());assert data['passed']
    part=data['responses']['9']
    values={free:{index:(q(re),q(im)) for index,re,im
                  in part['nonzero_by_free'][str(free)]}
            for free in range(44,50)}
    rowids=(0,2,4,14,16,18)
    matrix=[[values[free].get(rowid//2,(Fraction(0),Fraction(0)))[rowid%2]
             for free in range(44,50)] for rowid in rowids]
    det=determinant(matrix)
    assert det==Fraction(-1328734486108494102528000,49)
    mutant=[row[:] for row in matrix]
    mutant[0][0]+=1
    assert determinant(mutant)!=det
    output={
        'schema':'strict330-theta10-six-highgrade-minor-v1','passed':True,
        'scope':'The six source-only selected-kernel lines have linearly independent j9 first-momentum defects at fixed chosen null momentum. This rejects zero-correction lifts in their span only. Theta12 corrections and larger p0 source combinations remain open.',
        'source_free_labels':list(range(44,50)),
        'target_real_form_row_indices':list(rowids),
        'matrix':[[pair(v) for v in row] for row in matrix],
        'determinant':pair(det),
        'one_entry_mutated_determinant':pair(determinant(mutant)),
        'producer_path':str(source.relative_to(ROOT)),
        'producer_sha256':sha(source),
        'script_sha256':sha(Path(__file__)),
    }
    path=BASE/'theta10_six_highgrade_minor_v1.json'
    path.write_text(json.dumps(output,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(path.relative_to(ROOT)),
                      'sha256':sha(path),'determinant':str(det)}))

if __name__=='__main__':main()
