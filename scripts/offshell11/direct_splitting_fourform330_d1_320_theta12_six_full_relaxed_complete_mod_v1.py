#!/usr/bin/env python3
"""Add all omitted high corrections to the full j7-j10 six-line screen."""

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
import direct_splitting_fourform330_d1_320_theta12_six_full_j7_j10_mod_v1 as full
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch

def read(name):
    path=BASE/name;x=json.loads(path.read_text());assert x['passed'],name
    return x
def q(x):return Fraction(*x) if isinstance(x,list) else Fraction(x)
def pair(x):return [x.numerator,x.denominator]
def digest(path):return sha256(path.read_bytes()).hexdigest()

def rank(columns,prime):
    pivots={}
    for column in columns:
        vec=[x.numerator*pow(x.denominator,-1,prime)%prime for x in column]
        for p in sorted(pivots):
            if vec[p]:
                a=vec[p];vec=[(x-a*y)%prime for x,y in zip(vec,pivots[p])]
        p=next((i for i,x in enumerate(vec) if x),None)
        if p is not None:
            inv=pow(vec[p],-1,prime)
            pivots[p]=[x*inv%prime for x in vec]
    return len(pivots)

def main():
    assert shutil.disk_usage(ROOT).free>=15*2**30
    checkpoint=read('theta12_six_full_j7_j8_append_checkpoint_v1.json')
    prior=read('theta12_j6_j8_fixed2_joint_matrix_v1.json')
    joint=read('theta12_j8_j9_j10_six_coupled_mod_v1.json')
    source=read('theta12_j6_j8_whole38_joint_matrix_v1.json')
    high=read('theta10_six_highgrade_momentum_v1.json')
    shape=read('theta12_six_full_j7_j10_shape_preflight_v1.json')
    structural=read('theta12_j6_missing_family_support_v1.json')
    pre=read('theta12_lift_preflight.json')
    assert shape['combined_rows']==1172
    assert structural['omitted_unique_highest_columns']['k7_84p']==47
    spinor,inverse_spinor=old.source_maps()
    _,inverse_action=batch.probe.actions()
    paction={rho:(beta,sign) for beta,rho,sign in pre['momentum_active_spinor_entries']}
    old_append=[[q(v) for v in col] for col in checkpoint['old_append']]
    high_append=[[q(v) for v in col] for col in checkpoint['high_append']]
    source_append=[[q(v) for v in col] for col in checkpoint['six_append']]
    assert (len(old_append),len(high_append),len(source_append))==(235,119,6)
    assert all(len(col)==588 for col in old_append+high_append+source_append)
    old_columns=[[q(v) for v in col]+append+[Fraction(0)]*156
                 for col,append in zip(prior['nuisance_columns'],old_append)]
    high_columns=[[q(v) for v in col[:428]]+append+
                  [q(v) for v in col[428:]]
                  for col,append in zip(joint['highgrade_column_rows'],high_append)]
    source_map={int(label):[q(v) for v in col]
                for label,col in zip(source['source_labels'],source['source_columns'])}
    sources=[]
    for free,append in zip(range(44,50),source_append):
        upper=[]
        for grade in ('9','10'):
            part=high['responses'][grade]
            sparse={i:(q(re),q(im)) for i,re,im
                    in part['nonzero_by_free'][str(free)]}
            for i in range(part['targets']):upper.extend(sparse.get(i,(Fraction(0),Fraction(0))))
        sources.append(source_map[free]+append+upper)
    assert all(len(col)==1172 for col in old_columns+high_columns+sources)
    missing=[];labels=[];support={}
    for degree,typ,branch in ((7,'84','84p'),(7,'84','84n'),
                              (8,'36','36'),(8,'126','126')):
        low=12-degree
        basis=read(f'theta12_source_highest_fast_k{low}_{typ}.json')['basis']
        vectors=[[[active,radical,pair(q(v))]
                  for radical,active,v in vector] for vector in basis]
        responses=[[Fraction(0)]*588 for _ in vectors]
        for j in (7,8):
            if degree not in (j,j+1):continue
            target=full.targets(j,spinor)
            query=action.query(target,typ,branch,'d0',degree,
                               inverse_action,spinor,inverse_spinor,paction)
            values=old.evaluate(query,typ,vectors,len(target))
            offset=0 if j==7 else 356
            for col,part in zip(responses,values):
                flat=[v for row in part for v in row]
                col[offset:offset+len(flat)]=flat
            support[f'{degree}/{branch}/j{j}']=sum(len(r) for by in query.values()
                                                    for r in by.values())
        for copy,append in enumerate(responses):
            missing.append([Fraction(0)]*428+append+[Fraction(0)]*156)
            labels.append([degree,typ,branch,copy])
        print('BLOCK',degree,branch,len(vectors),support,flush=True)
    assert len(missing)==159 and all(len(col)==1172 for col in missing)
    corrections=old_columns+high_columns+missing
    ranks={str(p):{'correction':rank(corrections,p),
                   'with_six_sources':rank(corrections+sources,p)}
           for p in (65521,65537,65539)}
    report={'schema':'strict330-six-full-j7-j10-relaxed-complete-mod-v1','passed':True,
            'scope':'Relaxed necessary modular screen on selected j6 plus full invariant j7/j8/j9/j10 targets. Every correction branch through k11 that can reach these rows is present: 235 prior nuisance,119 k9..11 and159 newly added k7/84± and k8/36+126. The new159 are freely adjustable rather than constrained by old266 equations, so source membership is only necessary; nonmembership would be an obstruction. This is modular triage only, not characteristic-zero or full first-lift proof.',
            'target_real_rows':1172,'old_corrections':235,
            'high_corrections':119,'new_missing_corrections':159,
            'total_relaxed_corrections':513,'six_source_labels':list(range(44,50)),
            'new_missing_labels':labels,'new_missing_columns':[
                [pair(v) for v in col] for col in missing],
            'query_support_actual_cells':support,'modular_ranks':ranks,
            'bindings':{str((BASE/name).relative_to(ROOT)):digest(BASE/name)
                        for name in ('theta12_six_full_j7_j8_append_checkpoint_v1.json',
                                     'theta12_j6_j8_fixed2_joint_matrix_v1.json',
                                     'theta12_j8_j9_j10_six_coupled_mod_v1.json',
                                     'theta12_j6_j8_whole38_joint_matrix_v1.json',
                                     'theta10_six_highgrade_momentum_v1.json',
                                     'theta12_six_full_j7_j10_shape_preflight_v1.json',
                                     'theta12_j6_missing_family_support_v1.json')},
            'script_sha256':digest(Path(__file__))}
    path=BASE/'theta12_six_full_relaxed_complete_mod_v1.json'
    path.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(path.relative_to(ROOT)),
                      'sha256':digest(path),'ranks':ranks}))

if __name__=='__main__':main()
