#!/usr/bin/env python3
"""Bounded modular quotient of all first-lift theta-five residuals by theta-six images."""
import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta5_affine as affine

OUT=ROOT/'results/direct_splitting_fourform330_d1_20261031/theta5_sextic_affine_rank.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def load_columns(path,filter_rows=False):
    with gzip.open(path,'rt') as handle:data=json.load(handle)
    columns=[]
    for records in data['columns']:
        column={}
        for a,alpha,mask,re,im in records:
            if not filter_rows or sextic.selected(a,alpha,mask):
                column[(a,alpha,mask)]=(re,im)
        columns.append(column)
    return columns


def main():
    source=load_columns(sextic.SELECTED_PAYLOAD)
    residual=load_columns(affine.PAYLOAD,True)
    if len(source)!=105 or len(residual)!=6:raise AssertionError('column counts')
    results={}
    for prime in (65521,65537):
        sr,_,_=sextic.rank_with_pivots(source,prime)
        ar,pivots,chosen=sextic.rank_with_pivots(source+residual,prime)
        results[str(prime)]={'sextic_rank':sr,'augmented_rank':ar,
                             'residual_quotient_rank':ar-sr,
                             'affine_surviving_dimension':6-(ar-sr),
                             'selected_rows':len(pivots)}
    primary=results['65521']
    _,pivots,chosen=sextic.rank_with_pivots(source+residual,65521)
    columns=source+residual
    minor=[[columns[j].get(key[0],(0,0))[key[1]] for j in chosen]
           for key in pivots]
    determinant=sextic.prior.determinant_mod(minor,65521)
    if not determinant:raise AssertionError('augmented compact minor')
    report={'schema':'direct-splitting-fourform330-320-theta5-sextic-affine-rank-v1',
            'passed':True,'modular_results':results,
            'source_columns':len(source),'affine_residual_columns':len(residual),
            'compact_augmented_witness':{'columns':chosen,
                                         'rows':[[key[0][0],key[0][1],key[0][2],key[1]]
                                                 for key in pivots],
                                         'determinant_mod_65521':determinant},
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (sextic.OUT,sextic.SELECTED_PAYLOAD,
                                     affine.OUT,affine.PAYLOAD)},
            'boundary':'Selected target-row rank comparison of all six quintic residual directions with all105 corrected sextic sources. A positive residual quotient rank is a certified obstruction for that dimension; zero rank is only a necessary lift condition until full-row exact coefficients are constructed and verified.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'results':results,'determinant_mod_65521':determinant,
                      'source_support':sum(len(x) for x in source),
                      'residual_support':sum(len(x) for x in residual)}))


if __name__=='__main__':main()
