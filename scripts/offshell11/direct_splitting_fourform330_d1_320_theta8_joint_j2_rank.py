#!/usr/bin/env python3
"""Modular necessary rank of central symbol plus outer j2 and optional j5 rows."""
import argparse
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta8_leading_selected_kernel as central

BASE=central.BASE


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def mod(value,p):return value.numerator*pow(value.denominator,-1,p)%p


def rank(columns,p):
    pivots={}
    for sparse in columns:
        vector={row:mod(value,p) for row,value in sparse.items() if value}
        for pivot in sorted(pivots):
            base=pivots[pivot]
            factor=vector.get(pivot,0)
            if factor:
                for row,value in base.items():
                    new=(vector.get(row,0)-factor*value)%p
                    if new:vector[row]=new
                    else:vector.pop(row,None)
        if vector:
            pivot=min(vector)
            inverse=pow(vector[pivot],-1,p)
            pivots[pivot]={row:value*inverse%p for row,value in vector.items()
                           if row>=pivot and value}
    return len(pivots)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--j5',action='store_true')
    args=parser.parse_args()
    order,columns,inputs,duplicates=central.load()
    if len(order)!=180:
        raise AssertionError(('central incomplete',len(order)))
    reports={}
    for k in (2,3):
        path=BASE/f'theta8_leading_outer_k{k}_screen.json'
        report=json.loads(path.read_text())
        if not report['passed'] or report['k']!=k or report['j2_rows']!=100:
            raise AssertionError(('outer report',k))
        reports[k]=(path,report)
    if len(reports[2][1]['source_keys'])!=32 or len(reports[3][1]['source_keys'])!=57:
        raise AssertionError('source inventory')
    j2={}
    for k,(path,report) in reports.items():
        for key,values in zip(report['source_keys'],report['column_values']):
            label,copy,branch=key
            full_key=(k,branch,copy)
            if full_key in j2:raise AssertionError(('duplicate',full_key))
            sparse={}
            for row,pair in enumerate(values):
                for part,value in enumerate(pair):
                    x=Fraction(*value)
                    if x:sparse[8000+2*row+part]=x
            j2[full_key]=sparse
    j5={}
    if args.j5:
        for k in (5,6):
            path=BASE/f'theta8_leading_joint_j2_outer_k{k}_screen.json'
            report=json.loads(path.read_text())
            if not report['passed'] or report['k']!=k or report['target_rows']!=100:
                raise AssertionError(('j5 report',k))
            reports[k]=(path,report)
            for key,values in zip(report['source_keys'],report['column_values']):
                label,copy,branch=key
                full_key=(k,branch,copy)
                if full_key in j5:raise AssertionError(('duplicate j5',full_key))
                sparse={}
                for row,pair in enumerate(values):
                    for part,value in enumerate(pair):
                        x=Fraction(*value)
                        if x:sparse[8200+2*row+part]=x
                j5[full_key]=sparse
        if len(j5)!=89:
            raise AssertionError(('j5 channel count',len(j5)))
    full=[];l_rows=[];keys=[]
    for key,(sparse,L) in zip(order,columns):
        combined=dict(sparse)
        for row,value in j2.get(key,{}).items():
            if row in combined:raise AssertionError('row collision')
            combined[row]=value
        for row,value in j5.get(key,{}).items():
            if row in combined:raise AssertionError('j5 row collision')
            combined[row]=value
        full.append(combined);l_rows.append(L);keys.append(key)
    for key in sorted(j2):
        if key[0]!=2:continue
        full.append(j2[key]);l_rows.append((Fraction(0),Fraction(0)))
        keys.append(key)
    if args.j5:
        for key in sorted(j5):
            if key[0]!=6:continue
            full.append(j5[key]);l_rows.append((Fraction(0),Fraction(0)))
            keys.append(key)
    expected=244 if args.j5 else 212
    if len(full)!=expected:raise AssertionError(('joint channel count',len(full)))
    scalar_start=8400 if args.j5 else 8200
    augmented=[]
    for sparse,L in zip(full,l_rows):
        x=dict(sparse)
        if L[0]:x[scalar_start]=L[0]
        if L[1]:x[scalar_start+1]=L[1]
        augmented.append(x)
    ranks={}
    rank_key=('selected_central_plus_j2_j5' if args.j5 else
              'selected_central_plus_j2')
    for p in (65521,65537):
        a=rank(full,p);b=rank(augmented,p)
        ranks[str(p)]={rank_key:a,
                       'with_two_L_rows':b,
                       'selected_kernel_scalar_rank':b-a}
    out=BASE/('theta8_leading_joint_j2_j5_rank.json' if args.j5 else
              'theta8_leading_joint_j2_rank.json')
    bound={str(path.relative_to(ROOT)):sha(path)
           for path in (BASE/'theta8_leading_selected_kernel_n180.json',
                        reports[2][0],reports[3][0],*inputs)}
    report={'schema':('direct-splitting-fourform330-320-theta8-joint-j2-j5-rank-v1'
                      if args.j5 else 'direct-splitting-fourform330-320-theta8-joint-j2-rank-v1'),
            'passed':True,'source_columns':len(full),'central_columns':180,
            'outer_k2_columns':32,'central_complex_rows':4000,
            'outer_k6_columns':32 if args.j5 else 0,
            'j2_complex_rows':100,'j5_complex_rows':100 if args.j5 else 0,
            'exact_duplicate_source_matches':duplicates,
            'ranks':ranks,'bindings':bound,
            'boundary':'Modular necessary rank on selected complex target coordinates. '
                       'Rank equality alone is not an exact rational syzygy; '
                       'j5, off-sample central and full symbol remain open.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'ranks':ranks}))


if __name__=='__main__':main()
