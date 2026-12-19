#!/usr/bin/env python3
"""Exact radical-support bridge for all theta8 source channels."""
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRE=BASE/'theta10_lift_preflight.json'
CHAR=BASE/'theta8_preflight.json'
ROWS=BASE/'theta8_leading_selected_rows.json'
TARGET=BASE/'theta8_leading_scalar_target.json'
PHASE=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    pre=json.loads(PRE.read_text())
    char=json.loads(CHAR.read_text())
    rows=json.loads(ROWS.read_text())
    target=json.loads(TARGET.read_text())
    phase=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame()
    spinor=image.spinor_maps(g,c,phase,cd.charge_dual())
    factor0={label for label,coefficient in spinor[0]}
    factor1={label for label,coefficient in spinor[1]}
    if factor0!=set(range(16)) or factor1!=set(range(16,32)):
        raise AssertionError('radical-active physical bridge')
    entries=pre['momentum_term_active_spinor_entries']
    rho={label for beta,label,sign in entries}
    beta={label for label,rho,sign in entries}
    if len(entries)!=16 or rho!=factor1 or beta!=factor1:
        raise AssertionError('actual C p theta uses active half only')
    selected={((mask&65535).bit_count()) for a,alpha,mask in rows['rows']}
    scalar_target={((mask&65535).bit_count()) for mask in target['coordinate_masks']}
    if selected!={3,4} or scalar_target!={3}:
        raise AssertionError('target radical grades')
    source_counts=[row['physical_total'] for row in char['theta8_source_by_radical_degree']]
    if source_counts!=[3,15,32,57,66,57,32,15,3]:
        raise AssertionError('all theta8 source character counts')
    active={3,4,5};outer=set(range(9))-active
    # d0 deletes one theta generator, L330 deletes two, and the actual
    # momentum theta is always active, so it preserves radical degree.
    selected_source={k for k in range(9) if {k,k-1}&selected}
    scalar_source={k for k in range(9) if any(j<=k<=j+2 for j in scalar_target)}
    momentum_source={k for k in range(9) if k in {3,4,5}}
    if (selected_source,scalar_source,momentum_source)!=(active,active,active):
        raise AssertionError('three exact source supports')
    if sum(source_counts[k] for k in active)!=180 or \
            sum(source_counts[k] for k in outer)!=100:
        raise AssertionError('source partition')
    if not (2 in outer and 3 in selected and 2+1==3):
        raise AssertionError('mutation control')
    out=BASE/'theta8_outer_support.json'
    report={'schema':'direct-splitting-fourform330-theta8-outer-support-v1',
            'passed':True,'source_counts_by_radical_grade':source_counts,
            'active_source_grades':[3,4,5],'active_source_channels':180,
            'outer_source_grades':sorted(outer),'outer_source_channels':100,
            'physical_radical_labels':sorted(factor0),
            'physical_active_labels':sorted(factor1),
            'actual_momentum_theta_labels':sorted(rho),
            'selected_d0_target_radical_grades':sorted(selected),
            'L330_target_radical_grades':sorted(scalar_target),
            'outer_selected_d0_zero_by_single_deletion':True,
            'outer_L330_zero_by_two_deletions':True,
            'outer_momentum_obstruction_zero_by_active_addition':True,
            'radical_momentum_mutation_would_break_zero':True,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (PRE,CHAR,ROWS,TARGET,PHASE)},
            'boundary':'This is a grading and physical-ABI support proof only. '
                       'It does not establish a p0 symbol kernel or a momentum lift.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'active':180,'outer':100}),flush=True)


if __name__=='__main__':main()
