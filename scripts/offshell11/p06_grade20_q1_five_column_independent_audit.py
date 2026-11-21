#!/usr/bin/env python3
"""Independent exact sparse replay of the grade20 q1 longitudinal join."""

import hashlib
import json
from pathlib import Path

from p06_grade20_source_closure_independent_audit import read,det3,rank_q

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
OLD=BASE/'curvature-fourform-grade24-longitudinal-stream-v1'
NEW=BASE/'curvature-fourform-grade20-q1-longitudinal-stream-v1'
SOURCE=BASE/'actual-image-curvature-fourform-grade20-q1-longitudinal-source.json'
JOIN=BASE/'actual-image-curvature-fourform-grade20-q1-five-column-join.json'
OUT=BASE/'actual-image-curvature-fourform-grade20-q1-five-column-independent-audit.json'
NAMES=('q0-theta24','q1-theta26','q2-theta28-00010','q3-theta30','q1-theta22')
GRADES=(8,6,4,2,10)
K0=(-3,-10,24,154,0)
K1=(43,-62,52,0,22)

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def combination(columns,operator,coeff):
    keys=set().union(*(set(col[operator]) for col in columns))
    return {cell:value for cell in keys
            if (value:=sum(coeff[i]*columns[i][operator].get(cell,0) for i in range(5)))}

def main():
    join=json.loads(JOIN.read_text());assert join['passed']
    source=json.loads(SOURCE.read_text());assert source['passed']
    bindings={str(JOIN.relative_to(ROOT)):sha(JOIN),str(SOURCE.relative_to(ROOT)):sha(SOURCE)}
    columns=[]
    for i,(name,grade) in enumerate(zip(NAMES,GRADES)):
        path=(OLD if i<4 else NEW)/f'{name}.bin'
        found,blocks=read(path)
        assert found==grade
        assert sha(path)==join['input_sha256'][str(path.relative_to(ROOT))]
        columns.append(blocks);bindings[str(path.relative_to(ROOT))]=sha(path)
    branch={}
    for name,op in (('C_plus',1),('C_minus',2)):
        support={}
        for operator in (op,3):
            keys=set().union(*(set(col[operator]) for col in columns))
            support['M_sigma' if operator==op else 'N_old']=len(keys)
            for cell in keys:
                row=[col[operator].get(cell,0) for col in columns]
                assert sum(a*b for a,b in zip(row,K0))==0
                assert sum(a*b for a,b in zip(row,K1))==0
        witness=join['branches'][name]['separating_rows']
        matrix=[[col[operator].get(cell,0) for col in columns] for operator,cell in witness]
        assert rank_q(matrix)==3
        determinant=det3([row[:3] for row in matrix])
        assert determinant==join['branches'][name]['minor']
        assert support==join['branches'][name]['all_row_support_checked']
        branch[name]={'all_row_support':support,'exact_rank':3,'nullity':2,'minor':determinant}
    a=combination(columns,0,K0);b=combination(columns,0,K1)
    assert len(a)==len(b)==548 and set(a)==set(b)
    exceptional=sorted(k for k in a if 3*b[k]!=67*a[k])
    assert exceptional==[892950,892964,895820,895834]
    assert all(3*b[k]==-65*a[k] for k in exceptional)
    assert all(3*b[k]==67*a[k] for k in a if k not in exceptional)
    assert (a[77186],b[77186])==(1140480,25470720)
    assert (a[892950],b[892950])==(-7983360,172972800)
    assert exceptional==join['image_exceptional_cells']
    # The q1 map i_p A kills transverse210, and all old four columns factor
    # through P_G and therefore kill transverse210. Spin10 irreducibility of
    # longitudinal120 and Lorentz/dilation covariance globalize the checks.
    assert source['payload_sha256']==sha(BASE/'actual-image-curvature-fourform-grade20-q1-theta22-longitudinal.bin')
    for mode in ('replay','memcheck','synccheck'):
        assert sha(NEW/f'q1-theta22-{mode}.bin')==sha(NEW/'q1-theta22.bin')
        assert sha(NEW/f'q1-theta22-{mode}.json')==sha(NEW/'q1-theta22.json')
    assert (NEW/'q1-theta22-memcheck.log').read_text().strip().endswith('ERROR SUMMARY: 0 errors')
    assert (NEW/'q1-theta22-synccheck.log').read_text().strip().endswith('ERROR SUMMARY: 0 errors')
    result={'schema':'p06-grade20-q1-five-column-independent-audit-v1','passed':True,
            'branches':branch,'kernel_vectors':[list(K0),list(K1)],
            'Fhat_support':548,'Fhat_common_ratio_67_over_3_cells':544,
            'Fhat_exceptional_ratio_minus_65_over_3_cells':exceptional,
            'Fhat_image_rank':2,
            'Fhat_canaries':[[77186,a[77186],b[77186]],[892950,a[892950],b[892950]]],
            'four_mode_byte_identity':True,'sanitizer_errors':0,
            'globality':'All five polynomial Lorentz-equivariant maps have parameter grade20. They kill generic nonnull transverse210; longitudinal120 is a single Spin10 irrep. The fixed-frame highest source identities and two-image independence therefore extend over the nonnull orbit, and polynomial density extends the source identities to null/origin.',
            'input_sha256':bindings,
            'scope':'Independent complete row and image replay for the five tested channels, not the full six-channel regular-relation family. The q3 theta26 20100 channel remains untested.'}
    OUT.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    print(OUT,sha(OUT))

if __name__=='__main__':main()
