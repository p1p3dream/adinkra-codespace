#!/usr/bin/env python3
"""Exact independent six-column grade20 C and Fhat image rank replay."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade20_source_closure_independent_audit import read

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
OLD=BASE/'curvature-fourform-grade24-longitudinal-stream-v1'
Q1=BASE/'curvature-fourform-grade20-q1-longitudinal-stream-v1'
Q3=BASE/'curvature-fourform-grade20-q3-20100-longitudinal-stream-v1'
OUT=BASE/'actual-image-curvature-fourform-grade20-q3-six-column-independent-audit.json'
JOIN=BASE/'actual-image-curvature-fourform-grade20-q3-six-column-join.json'
NAMES=('q0-theta24','q1-theta26','q2-theta28-00010','q3-theta30','q1-theta22','q3-20100')
GRADES=(8,6,4,2,10,6)
K0=(-3,-10,24,154,0,0)
K1=(43,-62,52,0,22,0)
K2=(-351,-1368,234,0,0,440)

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def echelon(rows,width):
    pivots=[];basis=[];witness=[]
    for tag,row in rows:
        work=[Fraction(v) for v in row]
        for pivot,normalized in zip(pivots,basis):
            z=work[pivot]
            if z:work=[x-z*y for x,y in zip(work,normalized)]
        pivot=next((i for i,v in enumerate(work) if v),None)
        if pivot is None:continue
        z=work[pivot];work=[x/z for x in work]
        # Keep echelon ordering by pivot for stable exact reduction.
        index=next((i for i,p in enumerate(pivots) if p>pivot),len(pivots))
        pivots.insert(index,pivot);basis.insert(index,work);witness.append((tag,row))
        if len(pivots)==width:break
    kernel=[]
    for free in range(width):
        if free in pivots:continue
        vec=[Fraction(0)]*width;vec[free]=1
        for pivot,row in reversed(list(zip(pivots,basis))):
            vec[pivot]=-sum(row[j]*vec[j] for j in range(pivot+1,width))
        kernel.append(vec)
    return len(pivots),kernel,witness

def combine(columns,operator,coeff):
    keys=set().union(*(set(c[operator]) for c in columns))
    return {k:z for k in keys if (z:=sum(coeff[i]*columns[i][operator].get(k,0) for i in range(len(columns))))}

def main():
    joined=json.loads(JOIN.read_text());assert joined['passed']
    dirs=(OLD,OLD,OLD,OLD,Q1,Q3)
    columns=[];bindings={}
    for directory,name,grade in zip(dirs,NAMES,GRADES):
        path=directory/f'{name}.bin';report=directory/f'{name}.json'
        found,blocks=read(path);assert found==grade
        meta=json.loads(report.read_text());assert meta['passed'] and meta['matrix_checks']==1639960
        columns.append(blocks)
        bindings[str(path.relative_to(ROOT))]=sha(path)
        bindings[str(report.relative_to(ROOT))]=sha(report)
    for mode in ('replay','memcheck','synccheck'):
        assert sha(Q3/f'q3-20100-{mode}.bin')==sha(Q3/'q3-20100.bin')
        assert sha(Q3/f'q3-20100-{mode}.json')==sha(Q3/'q3-20100.json')
    assert (Q3/'q3-20100-memcheck.log').read_text().strip().endswith('ERROR SUMMARY: 0 errors')
    assert (Q3/'q3-20100-synccheck.log').read_text().strip().endswith('ERROR SUMMARY: 0 errors')
    branches={}
    for name,op in (('C_plus',1),('C_minus',2)):
        rows=[];support={}
        for operator in (op,3):
            keys=sorted(set().union(*(set(c[operator]) for c in columns)))
            support['M_sigma' if operator==op else 'N_old']=len(keys)
            for cell in keys:
                row=[c[operator].get(cell,0) for c in columns]
                assert sum(a*b for a,b in zip(row,K0))==0
                assert sum(a*b for a,b in zip(row,K1))==0
                assert sum(a*b for a,b in zip(row,K2))==0
                rows.append(((operator,cell),row))
        rank,kernel,witness=echelon(rows,6)
        assert all(not combine(columns,op,v) and not combine(columns,3,v) for v in kernel)
        images=[combine(columns,0,v) for v in kernel]
        image_rows=[]
        for cell in sorted(set().union(*(set(image) for image in images))):
            image_rows.append(((0,cell),[im.get(cell,0) for im in images]))
        image_rank,_,image_witness=echelon(image_rows,len(images))
        branches[name]={'source_rank':rank,'source_nullity':len(kernel),
                        'source_kernel':[[str(x) for x in v] for v in kernel],
                        'source_witness_rows':[[list(tag),row] for tag,row in witness],
                        'all_row_support':support,
                        'Fhat_image_rank':image_rank,
                        'Fhat_image_supports':[len(im) for im in images],
                        'Fhat_witness_rows':[[list(tag),[str(x) for x in row]] for tag,row in image_witness]}
    assert branches['C_plus']['source_rank']==branches['C_minus']['source_rank']
    images=[combine(columns,0,v) for v in (K0,K1,K2)]
    assert [len(im) for im in images]==joined['Fhat_kernel_basis_support']==[548,548,2276]
    assert len(set(images[2])-set(images[0])-set(images[1]))==joined['Fhat_third_image_outside_first_two_support']==1728
    witness=[[cell]+[im.get(cell,0) for im in images] for cell in (77186,892950,84410)]
    assert witness==joined['Fhat_three_by_three_rows']
    a,b,c=[row[1:] for row in witness]
    minor=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
    assert minor==joined['Fhat_three_by_three_minor']!=0
    result={'schema':'p06-grade20-q3-six-column-independent-audit-v1','passed':True,
            'branches':branches,'integer_kernel_basis':[list(K0),list(K1),list(K2)],
            'Fhat_three_by_three_rows':witness,'Fhat_three_by_three_minor':minor,
            'four_mode_byte_identity':True,'sanitizer_errors':0,
            'input_sha256':bindings|{str(JOIN.relative_to(ROOT)):sha(JOIN)},
            'scope':'Exact fixed-p=z longitudinal120 all-row six-column C and Fhat ranks. Polynomial Lorentz globality requires typed source maps; null selector and off-shell closure remain separate.'}
    OUT.write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')
    print(OUT,sha(OUT),{k:(v['source_rank'],v['source_nullity'],v['Fhat_image_rank']) for k,v in branches.items()})

if __name__=='__main__':main()
