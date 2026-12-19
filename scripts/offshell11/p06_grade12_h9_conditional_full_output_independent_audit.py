#!/usr/bin/env python3
"""Independent full-PBW h9 raw canary on the conditional h7 survivor."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
from p06_grade12_h5_post_h13_target_independent_audit import read_payload
from p06_grade14_h4_three_source_independent_audit import word_action
from p06_grade12_h5_post_h13_global_target_rank import PATHS,residual_basis

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
PRIMARY=P06/'actual-image-curvature-fourform-grade12-h9-conditional-h7-line-full-output-canary.json'
FIRST=P06/'actual-image-curvature-fourform-grade12-h7-full-output-necessary-independent-audit.json'
SECOND=P06/'actual-image-curvature-fourform-grade12-h7-post-h9-full-output-second-three-source-row-independent-audit.json'
OUT=P06/'actual-image-curvature-fourform-grade12-h9-conditional-h7-line-full-output-independent-audit.json'
NAMES=('q1-theta14-00100','q1-theta14-00100-extra','q3-theta18-00100',
       'q3-theta18-00100-extra','q5-theta22-00100','q7-theta26-00100','q9-theta30-00100')
SCALES=(1,1,4,4,16,64,256)


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    primary=json.loads(PRIMARY.read_text());first=json.loads(FIRST.read_text());second=json.loads(SECOND.read_text())
    assert all(x['passed'] for x in (primary,first,second))
    states,starts,sizes,offsets,matrix=fock.load_pbw()
    index={state:i for i,state in enumerate(states)}
    output=2;oi=index[output]
    reverse=[]
    for j in range(sizes[oi]):
        raw=matrix[offsets[oi]+j]
        assert raw%256==0
        value=raw//256+(660 if starts[oi]+j==oi else 0)
        if value:reverse.append([states[starts[oi]+j],value])
    assert reverse==[[2,660]] and fock.charge(2)==1
    right={}
    for generator,sign in ((0,1),(16,-1)):
        factor,state=fock.generator_action(generator,0)
        if factor:right[state]=right.get(state,0)+sign*factor
    assert right=={32768:-1}
    rawcells={};supports={}
    hashes={str(path.relative_to(ROOT)):sha(path) for path in (PRIMARY,FIRST,SECOND,fock.PBW,*PATHS.values())}
    for name in NAMES:
        path=P06/f'actual-image-curvature-fourform-grade12-h9-post-h5-{name}-unit.bin'
        hashes[str(path.relative_to(ROOT))]=sha(path)
        unit=read_payload(path,b'P06F14O1')
        pre=0;hits=0
        for mask,coefficient in unit.items():
            factor,middle=word_action(mask,32768)
            if factor and middle==2:
                pre+=coefficient*factor;hits+=1
        rawcells[name]=-660*pre
        supports[name]=(len(unit),hits)
    assert rawcells=={name:int(value) for name,value in primary['raw_channel_cells'].items()}
    data={name:json.loads(path.read_text()) for name,path in PATHS.items()}
    reports={}
    for branch in ('plus','minus'):
        names,basis=residual_basis(data,branch)
        assert len(basis)==5
        mult=9 if branch=='plus' else 1
        v0=basis[0]
        v3=[basis[1][i]+mult*basis[3][i] for i in range(len(names))]
        a=-8470 if branch=='plus' else 25410
        vector=[a*v0[i]+135169*v3[i] for i in range(len(names))]
        h7row=list(map(int,first['selected_full_fhat_target_rows'][branch]))
        h7row2=list(map(int,second['branches'][branch]['full_fhat_row']))
        assert sum(x*y for x,y in zip((a,0,135169),h7row))==0
        assert sum(x*y for x,y in zip((a,0,135169),h7row2))==0
        coefficients={name:vector[names.index(name)]*scale for name,scale in zip(NAMES,SCALES)}
        value=sum(coefficients[name]*rawcells[name] for name in NAMES)
        assert coefficients=={name:int(v) for name,v in primary['branches'][branch]['source_coefficients_in_common_1024_scale'].items()}
        assert value==int(primary['branches'][branch]['raw_target_cell_common_1024_scale'])
        reports[branch]={'conditional_line':[a,0,135169],
                         'raw_full_fhat_cell_common_1024_scale':str(value)}
    result={'schema':'p06-grade12-h9-conditional-h7-full-output-independent-audit-v1',
            'passed':True,'literal_unit_input_output':[0,2],
            'complete_fhat_reverse_row':reverse,'right_q_vacuum_action':right,
            'seven_independent_raw_channel_cells':{name:str(value) for name,value in rawcells.items()},
            'unit_support_and_direct_word_hits':{name:list(supports[name]) for name in NAMES},
            'branches':reports,
            'scope':'Exact raw full-PBW h9 cell on a conditional one-dimensional source line, assuming both h7 selected rows are correction-free. Complete ambient h8 correction on this h9 cell is not tested here; no h9 selector conclusion.',
            'input_sha256':hashes}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
