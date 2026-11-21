#!/usr/bin/env python3
"""Complete preadjoint support inventory for omitted selected-j6 corrections."""

from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j6_full89_copy_response as action
import direct_splitting_fourform330_d1_320_theta12_j6_k7_84_dual_audit_v1 as prior
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch

def digest(path):return sha256(path.read_bytes()).hexdigest()
def read(name):
    path=BASE/name;x=json.loads(path.read_text());assert x['passed'],name
    return x

def full_pivot_target(j,typ,covectors,spinor):
    entry=read(f'theta11_pair_j{11-j}_{typ}.json')
    out=[]
    for pivot in entry['exterior_pivot_rows']:
        radical=tuple(pivot['active']);active=tuple(pivot['radical'])
        mask,phase=batch.pair.mapped_mask(radical,active,spinor)
        out.append({'target_type':typ,'w_covectors':covectors,
                    'physical_mask':mask,'physical_phase':phase,
                    'radical':list(radical),'active':list(active)})
    return out

def count(query):
    return sum(len(rows) for by in query.values() for rows in by.values())

def main():
    pre=read('theta12_lift_preflight.json')
    spinor,inverse_spinor=old.source_maps()
    _,inverse_action=batch.probe.actions()
    paction={rho:(beta,sign) for beta,rho,sign
             in pre['momentum_active_spinor_entries']}
    targets={6:prior.targets(6,spinor),7:prior.targets(7,spinor),
             8:full_pivot_target(8,'16',((0,1),(2,-1)),spinor)}
    assert [len(targets[j]) for j in (6,7,8)]==[113,89,12]
    missing=[]
    for branch in ('84p','84n'):
        for j in (6,7):missing.append((7,'84',branch,j,47))
    for branch,typ,copies in (('36','36',22),('126','126',43)):
        for j in (7,8):missing.append((8,typ,branch,j,copies))
    for branch,typ,copies in (('36','36',15),('84p','84',20),
                              ('84n','84',20),('126','126',23)):
        missing.append((9,typ,branch,8,copies))
    checks=[]
    for degree,typ,branch,j,copies in missing:
        query=action.query(targets[j],typ,branch,'d0',degree,
                           inverse_action,spinor,inverse_spinor,paction)
        actual=count(query)
        assert actual==0 and len(query)==0
        checks.append({'source_degree':degree,'branch':branch,
                       'target_degree':j,'source_copies':copies,
                       'actual_preadjoint_cells':actual})
    assert sum(copies for degree,typ,branch,j,copies in missing
               if j==min(x[3] for x in missing if x[0]==degree and x[2]==branch))==237
    # Positive controls force actual nonempty coefficients through the same
    # physical action/Hodge bridge, rather than counting allocated buckets.
    old_j6=(full_pivot_target(6,'16',((1,1),(3,-1)),spinor)+
            full_pivot_target(6,'128',((0,1),),spinor))
    control_7=count(action.query(old_j6,'84','84n','d0',7,
                                 inverse_action,spinor,inverse_spinor,paction))
    control_8={}
    for typ in ('36','126'):
        control_8[typ]=count(action.query(
            full_pivot_target(8,'16',((1,1),),spinor),typ,typ,'d0',8,
            inverse_action,spinor,inverse_spinor,paction))
    control_84n=count(action.query(targets[8],'84','84n','d0',8,
                                   inverse_action,spinor,inverse_spinor,paction))
    assert control_7==1040 and control_8=={'36':130,'126':328}
    assert control_84n==238
    report={'schema':'strict330-j6-missing-correction-family-support-v1','passed':True,
            'scope':'Every omitted k7/84±, k8/36+126, and k9/36+84±+126 correction branch has zero physical preadjoint coefficient support on the saved 113 omitted-j6, 89 complementary-j7, and 12 selected-j8 target channels it can reach. This proves zero extension on the later 428 selected rows independently of old-row compatibility; it does not prove full target closure or physical quotient.',
            'target_complex_dimensions':{'j6':113,'j7':89,'j8':12},
            'omitted_unique_highest_columns':{'k7_84p':47,'k7_84n':47,
                                               'k8_36':22,'k8_126':43,
                                               'k9_36':15,'k9_84p':20,
                                               'k9_84n':20,'k9_126':23,
                                               'total':237},
            'zero_support_checks':checks,
            'positive_control_actual_cells':{'k7_84n_old_j6':control_7,
                                             'k8_36_j8_W1':control_8['36'],
                                             'k8_126_j8_W1':control_8['126'],
                                             'k8_84n_selected_j8':control_84n},
            'bindings':{str((BASE/name).relative_to(ROOT)):digest(BASE/name)
                        for name in ('theta12_lift_preflight.json',
                                     'theta12_j6_k7_84_raw_dual_audit_v1.json',
                                     'theta12_j7_selected_permutation_preflight_v1.json')},
            'script_sha256':digest(Path(__file__))}
    path=BASE/'theta12_j6_missing_family_support_v1.json'
    path.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(path.relative_to(ROOT)),
                      'sha256':digest(path),'zero_checks':len(checks),
                      'missing_columns':237}))

if __name__=='__main__':main()
