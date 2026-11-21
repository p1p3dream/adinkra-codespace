#!/usr/bin/env python3
"""Full invariant j7/j8 momentum residual of five exact j9 backsolves."""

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

def read(name):
    path=BASE/name;x=json.loads(path.read_text());assert x['passed'],name
    return x
def q(value):return Fraction(*value) if isinstance(value,list) else Fraction(value)
def pair(value):return [value.numerator,value.denominator]
def digest(path):return sha256(path.read_bytes()).hexdigest()

def targets(j,spinor):
    result=[]
    for typ,copies in (('16',4),('128',2)):
        pair_receipt=read(f'theta11_pair_j{11-j}_{typ}.json')
        for copy in range(copies):
            for pivot in pair_receipt['exterior_pivot_rows']:
                radical=tuple(pivot['active']);active=tuple(pivot['radical'])
                mask,phase=batch.pair.mapped_mask(radical,active,spinor)
                result.append({'target_type':typ,'w_covectors':((copy,1),),
                               'physical_mask':mask,'physical_phase':phase,
                               'radical':list(radical),'active':list(active),
                               'w_copy':copy,'exterior_copy':pivot['copy']})
    assert len(result)=={7:178,8:116}[j]
    return result

def source_weights(relation,free):
    weights=defaultdict(Fraction)
    for index,outer in relation['fifty_joint_relations'][free]:
        if index<249:continue
        for i,inner in relation['p0_kernel_vectors'][index-249]:
            label=tuple(relation['source_labels'][i])
            weights[label]+=q(outer)*q(inner)
    return {label:value for label,value in weights.items() if value}

def main():
    assert shutil.disk_usage(ROOT).free>=15*2**30
    relation=read('theta10_j0123_lift_relation_basis.json')
    exact=read('theta12_j9_six_exact_gate_v1.json')
    coupled=read('theta12_j8_j9_j10_six_coupled_mod_v1.json')
    pre=read('theta12_lift_preflight.json')
    weights={free:source_weights(relation,free) for free in range(44,49)}
    correction_labels=[tuple(v) for v in coupled['highgrade_source_labels']]
    correction={free:{correction_labels[i]:q(v) for i,v in items}
                for free,items in zip(range(44,49),
                                      exact['five_backsolve_correction_weights'])}
    assert all(all(label[0]==9 for label in items) for items in correction.values())
    spinor,inverse_spinor=old.source_maps()
    _,inverse_action=batch.probe.actions()
    paction={rho:(beta,sign) for beta,rho,sign in pre['momentum_active_spinor_entries']}
    report={}
    for j in (7,8):
        target=targets(j,spinor)
        residual={free:[[Fraction(0),Fraction(0)] for _ in target]
                  for free in range(44,49)}
        terms=defaultdict(dict)
        for free,items in weights.items():
            for label,coefficient in items.items():
                if label[0]==j:terms[(label[1],label[2],'momentum')][free,label[3]]=coefficient
        if j==8:
            for free,items in correction.items():
                for label,coefficient in items.items():
                    terms[(label[1],label[2],'d0')][free,label[3]]=coefficient
        blocks={}
        for (typ,branch,mode),entries in sorted(terms.items()):
            degree=j if mode=='momentum' else 9
            query=action.query(target,typ,branch,mode,degree,
                               inverse_action,spinor,inverse_spinor,paction)
            if mode=='momentum':
                basis=read(f'theta10_source_highest_k{j}_{typ}.json')['basis']
            else:
                original=read(f'theta12_source_highest_fast_k3_{typ}.json')['basis']
                basis=[[[active,radical,pair(-q(value))]
                        for radical,active,value in vector] for vector in original]
            values=old.evaluate(query,typ,basis,len(target))
            for (free,copy),coefficient in entries.items():
                for row,value in enumerate(values[copy]):
                    residual[free][row][0]+=coefficient*value[0]
                    residual[free][row][1]+=coefficient*value[1]
            blocks[f'{mode}/{typ}/{branch}']={
                'query_cells':sum(len(r) for r in query.values()),
                'basis_copies':len(basis),'used_entries':len(entries)}
        report[str(j)]={'target_complex_dimension':len(target),'blocks':blocks,
                        'nonzero_by_free':{str(free):[[i,pair(value[0]),pair(value[1])]
                                                      for i,value in enumerate(residual[free])
                                                      if any(value)]
                                           for free in range(44,49)}}
    out={'schema':'strict330-theta12-five-full-j7-j8-v1','passed':True,
         'scope':'Full Spin9-invariant j7/j8 first-momentum residual for five selected source lines with their exact k9 corrections solving j9/j10. No complete first-lift claim until all other grades and physical covariance are bound.',
         'free_source_labels':list(range(44,49)),'responses':report,
         'bindings':{str((BASE/name).relative_to(ROOT)):digest(BASE/name)
                     for name in ('theta10_j0123_lift_relation_basis.json',
                                  'theta12_j9_six_exact_gate_v1.json',
                                  'theta12_j8_j9_j10_six_coupled_mod_v1.json',
                                  'theta12_lift_preflight.json')},
         'script_sha256':digest(Path(__file__))}
    path=BASE/'theta12_five_full_j7_j8_v1.json'
    path.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(path.relative_to(ROOT)),
                      'sha256':digest(path),
                      'nonzero':{j:{f:len(v) for f,v in part['nonzero_by_free'].items()}
                                 for j,part in report.items()}}))

if __name__=='__main__':main()
