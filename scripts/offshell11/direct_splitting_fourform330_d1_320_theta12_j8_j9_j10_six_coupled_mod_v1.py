#!/usr/bin/env python3
"""Couple old selected equations to high-grade theta12 corrections."""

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

def read(name):
    path=BASE/name;x=json.loads(path.read_text())
    assert x['passed'],name
    return x
def q(value):return Fraction(*value) if isinstance(value,list) else Fraction(value)
def pair(value):return [value.numerator,value.denominator]
def digest(path):return sha256(path.read_bytes()).hexdigest()

def target_rows(j,spinor):
    rows=[]
    if j==8:spec=(('16',((0,1),(2,-1))),)
    else:spec=(('16',tuple((i,1) for i in range(4))),
               ('128',tuple((i,1) for i in range(2))))
    for typ,covectors in spec:
        pair_data=read(f'theta11_pair_j{11-j}_{typ}.json')
        for pivot in pair_data['exterior_pivot_rows']:
            radical=tuple(pivot['active']);active=tuple(pivot['radical'])
            mask,phase=batch.pair.mapped_mask(radical,active,spinor)
            if j==8:choices=(covectors,)
            else:choices=tuple((x,) for x in covectors)
            for choice in choices:
                rows.append({'target_type':typ,'w_covectors':choice,
                             'physical_mask':mask,'physical_phase':phase,
                             'radical':list(radical),'active':list(active)})
    assert len(rows)=={8:12,9:60,10:18}[j]
    return rows

def basis(k,typ):
    low=12-k
    name=(f'theta12_source_highest_fast_k{low}_{typ}.json'
          if low>=2 else f'theta12_source_highest_k{low}_{typ}.json')
    original=read(name)
    sign=-1 if k*low%2 else 1
    return [[[active,radical,pair(sign*q(coeff))]
             for radical,active,coeff in vector]
            for vector in original['basis']]

def rank(columns,prime):
    pivots={}
    for column in columns:
        value=[x.numerator*pow(x.denominator,-1,prime)%prime for x in column]
        for p in sorted(pivots):
            if value[p]:
                s=value[p];value=[(a-s*b)%prime for a,b in zip(value,pivots[p])]
        head=next((i for i,x in enumerate(value) if x),None)
        if head is not None:
            inv=pow(value[head],-1,prime)
            pivots[head]=[x*inv%prime for x in value]
    return len(pivots)

def main():
    assert shutil.disk_usage(ROOT).free>=15*2**30
    prior=read('theta12_j6_j8_fixed2_joint_matrix_v1.json')
    source=read('theta12_j6_j8_whole38_joint_matrix_v1.json')
    high=read('theta10_six_highgrade_momentum_v1.json')
    j9=read('theta12_j9_correction_preflight_v1.json')
    pre=read('theta12_lift_preflight.json')
    spinor,inverse_spinor=old.source_maps()
    _,inverse_action=batch.probe.actions()
    paction={rho:(beta,sign) for beta,rho,sign in pre['momentum_active_spinor_entries']}
    targets8=target_rows(8,spinor);targets10=target_rows(10,spinor)
    labels=[];columns=[];support={}
    j9_labels=[tuple(v) for v in j9['source_labels']]
    j9_rows=[[q(v) for v in row] for row in j9['rows']]
    for k in (9,10,11):
        for typ,branches in (('36',('36',)),('84',('84p','84n')),
                             ('126',('126',))):
            for branch in branches:
                vectors=basis(k,typ)
                lower=[[Fraction(0)]*24 for _ in vectors]
                upper=[[Fraction(0)]*36 for _ in vectors]
                if k==9:
                    query=action.query(targets8,typ,branch,'d0',k,
                                       inverse_action,spinor,inverse_spinor,paction)
                    lower=[[v for row in col for v in row]
                           for col in old.evaluate(query,typ,vectors,12)]
                    support[f'{k}/{branch}/j8']=sum(len(r) for r in query.values())
                if k>=10:
                    query=action.query(targets10,typ,branch,'d0',k,
                                       inverse_action,spinor,inverse_spinor,paction)
                    upper=[[v for row in col for v in row]
                           for col in old.evaluate(query,typ,vectors,18)]
                    support[f'{k}/{branch}/j10']=sum(len(r) for r in query.values())
                for copy in range(len(vectors)):
                    label=(k,typ,branch,copy)
                    middle=([j9_rows[row][j9_labels.index(label)]
                             for row in range(120)] if k<=10 else [Fraction(0)]*120)
                    labels.append(label)
                    columns.append([Fraction(0)]*404+lower[copy]+middle+upper[copy])
    assert len(columns)==119
    nuisance=[[q(v) for v in col]+[Fraction(0)]*156
              for col in prior['nuisance_columns']]
    assert len(nuisance)==235
    source_by_label={int(label):[q(v) for v in col]
                     for label,col in zip(source['source_labels'],source['source_columns'])}
    source_columns=[]
    for free in range(44,50):
        low=source_by_label[free]
        assert all(v==0 for v in low)
        upper=[]
        for j in ('9','10'):
            part=high['responses'][j]
            sparse={i:(q(re),q(im)) for i,re,im
                    in part['nonzero_by_free'][str(free)]}
            for row in range(part['targets']):upper.extend(sparse.get(row,(Fraction(0),Fraction(0))))
        assert len(upper)==156
        source_columns.append(low+upper)
    all_corrections=nuisance+columns
    ranks={str(p):{'correction':rank(all_corrections,p),
                   'with_six_sources':rank(all_corrections+source_columns,p)}
           for p in (65521,65537,65539)}
    report={'schema':'strict330-theta12-j8-j9-j10-six-coupled-mod-v1','passed':True,
            'scope':'Necessary selected j6-j8 plus complete invariant j9/j10 coupled modular rank for six source-only p0 lines, all235 old nuisance and all119 k9/k10/k11 corrections. Prior all-target j<=8 and j11 spill are not certified. Modular ranks only until rational relation or separator.',
            'old_target_real_rows':428,'new_target_real_rows':156,
            'old_nuisance_columns':235,'highgrade_source_labels':[list(v) for v in labels],
            'highgrade_source_columns':119,'six_source_labels':list(range(44,50)),
            'query_support':support,'modular_ranks':ranks,
            'highgrade_column_rows':[[pair(v) for v in col] for col in columns],
            'bindings':{str((BASE/name).relative_to(ROOT)):digest(BASE/name)
                        for name in ('theta12_j6_j8_fixed2_joint_matrix_v1.json',
                                     'theta12_j6_j8_whole38_joint_matrix_v1.json',
                                     'theta10_six_highgrade_momentum_v1.json',
                                     'theta12_j9_correction_preflight_v1.json',
                                     'theta12_lift_preflight.json')},
            'script_sha256':digest(Path(__file__))}
    path=BASE/'theta12_j8_j9_j10_six_coupled_mod_v1.json'
    path.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(path.relative_to(ROOT)),
                      'sha256':digest(path),'ranks':ranks,'support':support}))

if __name__=='__main__':main()
