#!/usr/bin/env python3
"""Compact exact finite-field injection screen for the 105 theta-six singlets."""
import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as prior
import direct_splitting_fourform330_d1_320_theta6_lowering as lowering
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

OUT=ROOT/'results/direct_splitting_fourform330_d1_20261031/theta6_image_residue1_v1.json'
SELECTED_PAYLOAD=OUT.with_name('theta6_selected_columns_residue1_v1.json.gz')
SELECT_MODULUS=32
MASK64=(1<<64)-1


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def selected(a,alpha,mask):
    x=(mask*0x9e3779b97f4a7c15+(a*32+alpha+1)*0xbf58476d1ce4e5b9)&MASK64
    x^=x>>30;x=x*0xbf58476d1ce4e5b9&MASK64
    x^=x>>27;x=x*0x94d049bb133111eb&MASK64
    x^=x>>31
    return x%SELECT_MODULUS==1


def projected_actions(gamma,c,metric,dual_gamma):
    actions={}
    for ext in itertools.combinations(range(11),4):
        _,raw=jet.matrices(gamma,c,metric,ext)
        projected,_=jet.project(raw,dual_gamma,metric)
        actions[ext]=[[(a,alpha,complex(projected[a][alpha,beta]))
                       for a in range(11) for alpha in range(32)
                       if projected[a][alpha,beta]] for beta in range(32)]
    return actions


def selected_image(source,actions):
    out=defaultdict(complex)
    for (ext,mask),value in source.items():
        remaining=mask
        while remaining:
            bit=remaining&-remaining;beta=bit.bit_length()-1;remaining^=bit
            parity=-1 if (mask&(bit-1)).bit_count()&1 else 1
            triple=mask^bit
            for a,alpha,coefficient in actions[ext][beta]:
                if selected(a,alpha,triple):
                    out[(a,alpha,triple)]+=value*parity*coefficient
    return {key:prior.gaussian(value) for key,value in out.items() if value}


def rank_with_pivots(columns,prime):
    basis={};chosen=[]
    for column_index,column in enumerate(columns):
        vector={(key,component):value%prime for key,pair in column.items()
                for component,value in enumerate(pair) if value%prime}
        while vector:
            pivot=min(vector);old=basis.get(pivot)
            if old is None:
                inverse=pow(vector[pivot],-1,prime)
                basis[pivot]={key:value*inverse%prime for key,value in vector.items()}
                chosen.append(column_index)
                break
            factor=vector[pivot]
            vector={key:(vector.get(key,0)-factor*old.get(key,0))%prime
                    for key in set(vector)|set(old)}
            vector={key:value for key,value in vector.items() if value}
    return len(basis),sorted(basis),chosen


def main():
    with gzip.open(lowering.PAYLOAD,'rt') as handle:payload=json.load(handle)['modules']
    receipt=json.loads(lowering.OUT.read_text())
    phase=json.loads(ROOT.joinpath('docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame();t=cd.charge_dual();spinor=prior.spinor_maps(g,c,phase,t)
    gamma=[g[1]+g[6],g[1]-g[6]]+h;metric=[1,-1]+[1]*9
    dual_gamma=[c@x@(-c) for x in gamma]
    actions=projected_actions(gamma,c,metric,dual_gamma)
    columns=[];labels=[];source_support=[];image_support=[]
    for branch in prior.LABELS:
        label=branch[:2] if branch.startswith('84') else branch
        length=lowering.transport.LENGTHS[label]
        exts=list(itertools.combinations(range(9),length))
        transformed={ext:prior.vector_transport(ext,branch) for ext in exts}
        copies=receipt['modules'][label]['copy_labels']
        for j,(degree,copy) in enumerate(copies):
            records=[row[j] for row in payload[label]]
            source=prior.source_column(records,exts,transformed,spinor)
            image=selected_image(source,actions)
            columns.append(image);labels.append([branch,degree,copy])
            source_support.append(len(source));image_support.append(len(image))
            if len(columns)%10==0:
                print(json.dumps({'processed':len(columns),'last':labels[-1],
                                  'source_support':len(source),'selected_image_support':len(image)}),
                      flush=True)
    if len(columns)!=105:raise AssertionError('105 channels')
    ranks={str(prime):rank_with_pivots(columns,prime)[0]
           for prime in (65521,65537)}
    if any(rank>88 for rank in ranks.values()):
        raise AssertionError(('Spin9 target-singlet capacity 88',ranks))
    _,pivots,chosen=rank_with_pivots(columns,65521)
    minor=[[columns[j].get(key[0],(0,0))[key[1]] for j in chosen]
           for key in pivots]
    determinant=prior.determinant_mod(minor,65521)
    if not determinant:raise AssertionError('theta6 compact minor')
    encoded=json.dumps({'schema':'direct-splitting-fourform330-320-theta6-selected-columns-residue1-v1',
                        'columns':[[[a,alpha,mask,pair[0],pair[1]]
                                    for (a,alpha,mask),pair in sorted(column.items())]
                                   for column in columns]},separators=(',',':')).encode()
    with SELECTED_PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=6) as gz:
            gz.write(encoded)
    report={'schema':'direct-splitting-fourform330-320-theta6-image-residue1-v1',
            'passed':True,'source_channel_labels':labels,
            'source_support':source_support,'selected_image_support':image_support,
            'selected_row_modulus':SELECT_MODULUS,
            'selected_row_rule':'splitmix64 of (theta5 mask,a,alpha), residue one modulo32',
            'modular_ranks':ranks,
            'selected_payload':str(SELECTED_PAYLOAD.relative_to(ROOT)),
            'selected_payload_sha256':sha(SELECTED_PAYLOAD),
            'compact_rank_witness':{'rows':[[key[0][0],key[0][1],key[0][2],key[1]]
                                          for key in pivots],
                                    'columns':chosen,
                                    'determinant_mod_65521':determinant},
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (lowering.OUT,lowering.PAYLOAD,cd.GAMMA,cd.SCREEN)},
            'boundary':'Corrected primal 105-channel theta6 Spin9-scalar leading map at fixed null p. Target-singlet capacity is 88, so rank cannot exceed 88. The compact sampled minor lower-bounds rational rank. Theta8 and higher, C_sigma, Fhat and physical head remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'ranks':ranks,'determinant_mod_65521':determinant,
                      'max_source_support':max(source_support),
                      'max_selected_image_support':max(image_support)}))


if __name__=='__main__':main()
