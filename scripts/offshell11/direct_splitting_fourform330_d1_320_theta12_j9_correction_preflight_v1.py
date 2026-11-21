#!/usr/bin/env python3
"""Compact exact j9 correction image from signed k3/k2 complement bases."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import shutil
import sys

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j6_full89_copy_response as action
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch

def digest(path):return sha256(path.read_bytes()).hexdigest()
def read(name):
    path=BASE/name;entry=json.loads(path.read_text())
    assert entry['passed'],name
    return entry
def q(value):return Fraction(*value) if isinstance(value,list) else Fraction(value)
def pair(value):return [value.numerator,value.denominator]

def target_rows(spinor):
    rows=[]
    for typ,count in (('16',4),('128',2)):
        pair_receipt=read(f'theta11_pair_j2_{typ}.json')
        for copy in range(count):
            for pivot in pair_receipt['exterior_pivot_rows']:
                radical=tuple(pivot['active']);active=tuple(pivot['radical'])
                mask,phase=batch.pair.mapped_mask(radical,active,spinor)
                rows.append({'target_type':typ,'w_covectors':((copy,1),),
                             'physical_mask':mask,'physical_phase':phase,
                             'radical':list(radical),'active':list(active),
                             'exterior_copy':pivot['copy'],'w_copy':copy})
    assert len(rows)==60
    return rows

def source_basis(k,typ):
    original=read(f'theta12_source_highest_fast_k{12-k}_{typ}.json')
    sign=-1 if k==9 else 1
    basis=[[[active,radical,pair(sign*q(coefficient))]
            for radical,active,coefficient in vector]
           for vector in original['basis']]
    return basis

def modular_rank(rows,prime):
    pivots={}
    for row in rows:
        value=[int(q(v).numerator*pow(q(v).denominator,-1,prime))%prime for v in row]
        for col in sorted(pivots):
            if value[col]:
                scale=value[col]
                value=[(x-scale*y)%prime for x,y in zip(value,pivots[col])]
        pivot=next((i for i,x in enumerate(value) if x),None)
        if pivot is not None:
            inv=pow(value[pivot],-1,prime)
            pivots[pivot]=[x*inv%prime for x in value]
    return len(pivots)

def main():
    assert shutil.disk_usage(ROOT).free>=15*2**30
    pre=read('theta12_lift_preflight.json')
    spinor,inverse_spinor=old.source_maps()
    _,inverse_action=batch.probe.actions()
    paction={rho:(beta,sign) for beta,rho,sign in pre['momentum_active_spinor_entries']}
    targets=target_rows(spinor)
    columns=[];labels=[];supports={}
    for k in (9,10):
        for typ,branches in (('36',('36',)),('84',('84p','84n')),
                             ('126',('126',))):
            for branch in branches:
                basis=source_basis(k,typ)
                query=action.query(targets,typ,branch,'d0',k,
                                   inverse_action,spinor,inverse_spinor,paction)
                image=old.evaluate(query,typ,basis,len(targets))
                for copy,column in enumerate(image):
                    labels.append([k,typ,branch,copy]);columns.append(column)
                supports[f'{k}/{branch}']={'copies':len(basis),
                                           'query_cells':sum(len(rows) for rows in query.values()),
                                           'nonzero_columns':sum(any(any(v) for v in column)
                                                                 for column in image)}
    assert len(columns)==110
    rows=[[columns[col][row][part] for col in range(len(columns))]
          for row in range(60) for part in (0,1)]
    ranks={str(p):modular_rank(rows,p) for p in (65521,65537,65539)}
    report={'schema':'strict330-theta12-j9-correction-preflight-v1','passed':True,
            'scope':'Complete Spin9-invariant j9 projection of all k9/k10 theta12 correction highest channels, using signed exterior complement. Does not impose j<=8 or j10 spill, so no first-lift membership claim.',
            'source_labels':labels,'target_rows':targets,
            'source_copy_support':supports,'source_channel_count':len(columns),
            'target_complex_dimension':60,'modular_ranks':ranks,
            'rows':[[pair(v) for v in row] for row in rows],
            'bindings':{str((BASE/name).relative_to(ROOT)):digest(BASE/name)
                        for name in ('theta12_lift_preflight.json',
                                     'theta11_pair_j2_16.json','theta11_pair_j2_128.json',
                                     *(f'theta12_source_highest_fast_k{k}_{typ}.json'
                                       for k in (2,3) for typ in ('36','84','126')))},
            'script_sha256':digest(Path(__file__))}
    path=BASE/'theta12_j9_correction_preflight_v1.json'
    path.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(path.relative_to(ROOT)),'sha256':digest(path),
                      'ranks':ranks,'channels':len(columns),'supports':supports}))

if __name__=='__main__':main()
