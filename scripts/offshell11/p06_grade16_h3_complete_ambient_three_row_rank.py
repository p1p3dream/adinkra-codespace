#!/usr/bin/env python3
"""Three correction-free rows eliminate all grade16 h3 hook coordinates."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
OLD=P06/'actual-image-curvature-fourform-grade16-h3-hook-necessary-rank.json'
THIRD=P06/'actual-image-curvature-fourform-grade16-h3-third-row-target.json'
N2=P06/'actual-image-curvature-fourform-grade16-h3-46241-n2-independent-audit.json'
FULL=P06/'actual-image-curvature-fourform-grade16-full13-stream-rank.json'
Q4=P06/'actual-image-curvature-fourform-grade16-q4-h1-independent-audit.json'
OUT=P06/'actual-image-curvature-fourform-grade16-h3-complete-ambient-three-row-rank.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    old=json.loads(OLD.read_text());third=json.loads(THIRD.read_text())
    n2=json.loads(N2.read_text());full=json.loads(FULL.read_text());q4=json.loads(Q4.read_text())
    assert all(x['passed'] for x in (old,third,n2,full,q4))
    assert len(n2['entries'])==4 and all(x['all_rows_zero'] for x in n2['entries'])
    assert all(row['Fhat_row']==['0','0'] for row in third['complete_sN0_two_highest_rows'])
    rows_by_branch={}
    minors={}
    for branch in ('plus','minus'):
        first_two=old['full10_kernel_rows_by_branch'][branch]
        basis=full['branch_results'][branch]['integer_kernel_basis']
        source=third['hook_row']
        third_full=[source[0]*v[8]+source[1]*v[9]+source[2]*v[12] for v in basis]
        assert third_full==[0,0,0,0,0,135215308800,790489497600,0,0,263577600]
        matrix=[row[5:7]+[row[9]] for row in (*first_two,third_full)]
        assert matrix==[[-180287078400,998513049600,-210862080],
                        [0,3467059200,0],
                        [135215308800,790489497600,263577600]]
        a,b,c=matrix
        det=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
        assert det==-65901355687173466305331200000
        rows_by_branch[branch]=[first_two[0],first_two[1],third_full]
        minors[branch]=det
    result={'schema':'p06-grade16-h3-complete-ambient-three-row-rank-v1','passed':True,
            'scope':'Three exact h3 rows have rank3 on K5,K6,K9 after q4 h1 elimination. Complete ambient h2=N2+s*N0 type768 correction images vanish on all three rows. Hence the five geometric kernel lines K0..K4 are the only remaining source directions after necessary first-height tests. No claim that they pass h5/h7 or the full selector.',
            'common_integer_source_scale':1024,
            'full10_kernel_rows_by_branch':rows_by_branch,
            'rank3_minors_K5_K6_K9':minors,
            'remaining_necessary_source_basis':['K0','K1','K2','K3','K4'],
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (OLD,THIRD,N2,FULL,Q4)}}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),minors)

if __name__=='__main__':main()
