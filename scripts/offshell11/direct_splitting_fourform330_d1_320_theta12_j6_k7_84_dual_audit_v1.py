#!/usr/bin/env python3
"""Test omitted k7/84 branches against saved j6 scalar target duals."""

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
def q(x):return Fraction(*x) if isinstance(x,list) else Fraction(x)
def pair(x):return [x.numerator,x.denominator]
def digest(path):return sha256(path.read_bytes()).hexdigest()

def targets(j,spinor):
    rows=[]
    if j==6:spec=(('16',(0,2)),('128',(1,)))
    else:spec=(('16',(1,3)),('128',(0,)))
    for typ,copies in spec:
        entry=read(f'theta11_pair_j{11-j}_{typ}.json')
        if j==6:order=((copy,pivot) for copy in copies
                       for pivot in entry['exterior_pivot_rows'])
        else:order=((copy,pivot) for pivot in entry['exterior_pivot_rows']
                    for copy in copies)
        for copy,pivot in order:
            radical=tuple(pivot['active']);active=tuple(pivot['radical'])
            mask,phase=batch.pair.mapped_mask(radical,active,spinor)
            rows.append({'target_type':typ,'w_covectors':((copy,1),),
                         'physical_mask':mask,'physical_phase':phase,
                         'radical':list(radical),'active':list(active)})
    assert len(rows)=={6:113,7:89}[j]
    return rows

def main():
    assert shutil.disk_usage(ROOT).free>=15*2**30
    dual=read('theta12_j6_j8_whole38_exact_scalar_duals_v1.json')
    pre=read('theta12_lift_preflight.json')
    spinor,inverse_spinor=old.source_maps()
    _,inverse_action=batch.probe.actions()
    paction={rho:(beta,sign) for beta,rho,sign in pre['momentum_active_spinor_entries']}
    original=read('theta12_source_highest_fast_k5_84.json')['basis']
    # Frozen j5/j6 adapters use this tuple swap with no further scale.
    basis=[[[active,radical,pair(q(coefficient))]
            for radical,active,coefficient in vector]
           for vector in original]
    assert len(basis)==47
    duals=[{i:q(v) for i,v in entries}
           for entries in dual['dual_sparse_rational_rows']]
    assert len(duals)==2
    report={}
    for branch in ('84p','84n'):
        all_blocks=[];support={}
        for j in (6,7):
            target=targets(j,spinor)
            query=action.query(target,'84',branch,'d0',7,
                               inverse_action,spinor,inverse_spinor,paction)
            values=old.evaluate(query,'84',basis,len(target))
            all_blocks.append([[v for row in column for v in row] for column in values])
            support[str(j)]=sum(len(r) for r in query.values())
        columns=[a+b+[Fraction(0)]*24 for a,b in zip(*all_blocks)]
        assert len(columns)==47 and all(len(col)==428 for col in columns)
        responses=[[sum(value*column[i] for i,value in d.items())
                    for column in columns] for d in duals]
        report[branch]={'query_support':support,
                        'dual_responses':[[pair(v) for v in row]
                                          for row in responses],
                        'nonzero_copy_indices':[
                            [i for i,v in enumerate(row) if v]
                            for row in responses],
                        'columns':[[pair(v) for v in col] for col in columns]}
        print('BRANCH',branch,support,
              [len(x) for x in report[branch]['nonzero_copy_indices']],flush=True)
    out={'schema':'strict330-j6-k7-84-raw-dual-audit-v1','passed':True,
         'scope':'Raw k7/84p,n continuation on saved 428 later selected rows and pairings with the two saved j6 scalar duals. This alone does not impose compatibility with the earlier 266 target rows, so it cannot validate or refute the all-correction scalar theorem.',
         'highest_copies_per_branch':47,'later_target_real_rows':428,
         'branches':report,
         'bindings':{str((BASE/name).relative_to(ROOT)):digest(BASE/name)
                     for name in ('theta12_j6_j8_whole38_exact_scalar_duals_v1.json',
                                  'theta12_lift_preflight.json',
                                  'theta12_source_highest_fast_k5_84.json')},
         'script_sha256':digest(Path(__file__))}
    path=BASE/'theta12_j6_k7_84_raw_dual_audit_v1.json'
    path.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(path.relative_to(ROOT)),
                      'sha256':digest(path),
                      'nonzero':{branch:[len(x) for x in block['nonzero_copy_indices']]
                                 for branch,block in report.items()}}))

if __name__=='__main__':main()
