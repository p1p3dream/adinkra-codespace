#!/usr/bin/env python3
"""Complete ambient-correction zero rows and necessary h3 hook rank."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
TARGET=P06/'actual-image-curvature-fourform-grade16-h3-hook-target-preflight.json'
Q4=P06/'actual-image-curvature-fourform-grade16-q4-h1-independent-audit.json'
N2_FIRST=P06/'actual-image-selector-n2-weight-rows-independent-audit.json'
N2_SECOND=P06/'actual-image-curvature-fourform-grade16-h3-6169-n2-independent-audit.json'
FULL13=P06/'actual-image-curvature-fourform-grade16-full13-stream-rank.json'
OUT=P06/'actual-image-curvature-fourform-grade16-h3-hook-necessary-rank.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    target=json.loads(TARGET.read_text());q4=json.loads(Q4.read_text())
    nfirst=json.loads(N2_FIRST.read_text());nsecond=json.loads(N2_SECOND.read_text())
    full=json.loads(FULL13.read_text())
    assert all(x['passed'] for x in (target,q4,nfirst,nsecond,full))
    assert len(nsecond['entries'])==4 and all(x['all_rows_zero'] for x in nsecond['entries'])
    assert all(x['all_rows_zero'] for x in nfirst['entries'] if x['unit_input_output']==[54817,26898])
    assert all(x[-2:]==['0','0'] for row in q4['complete_N0_correction_rows'] for x in row)
    entries=target['entries']
    assert [(e['label'],e['copy']) for e in entries]==[('q3',1),('q3',3),('q5',1)]
    assert [e['factor_to_common_integer_scale_1024'] for e in entries]==[1,1,16]
    def value(e,inp,out):return dict(e['rows'][str(inp)]['F_T_right_r']).get(out,0)
    raw=[[value(e,54817,26898)*e['factor_to_common_integer_scale_1024'] for e in entries],
         [value(e,6169,5739)*e['factor_to_common_integer_scale_1024'] for e in entries]]
    assert raw==[[-2372198400,52553318400,-52715520],[0,182476800,0]]
    basis_rows={}
    for branch in ('plus','minus'):
        basis=full['branch_results'][branch]['integer_kernel_basis']
        assert len(basis)==10
        rows=[[raw[i][0]*v[8]+raw[i][1]*v[9]+raw[i][2]*v[12] for v in basis] for i in range(2)]
        assert rows[0]==[0,0,0,0,0,-180287078400,998513049600,0,0,-210862080]
        assert rows[1]==[0,0,0,0,0,0,3467059200,0,0,0]
        basis_rows[branch]=rows
    minor=basis_rows['plus'][0][5]*basis_rows['plus'][1][6]
    assert minor==-625065973807841280000
    result={'schema':'p06-grade16-h3-hook-necessary-rank-v1','passed':True,
            'scope':'Two exact correction-free h3 rows on the surviving grade16 C kernel after the q4 h1 gate. They impose K6=0 and K9=-855*K5, leaving at most six source dimensions after h1+h3 necessary tests. No sufficiency, all-row h3 identity, h5/h7 or full grade16 selector verdict.',
            'common_integer_source_scale':1024,'raw_q3copy1_q3copy3_q5_rows':raw,
            'full10_kernel_rows_by_branch':basis_rows,'rank2_minor_K5_K6':minor,
            'correction_space':'h2=N2,j0 plus s*N0,j1. Complete N2 raw type768 target-weight basis vanishes on both rows; complete two N0 highest corrections have zero Fhat rows. No C_sigma or null-DVR liftability assumption is used.',
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (TARGET,Q4,N2_FIRST,N2_SECOND,FULL13)}}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),minor)

if __name__=='__main__':main()
