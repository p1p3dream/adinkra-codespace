#!/usr/bin/env python3
"""Bind complete theta-nine invariant target coordinates and fixed momentum defect."""
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
PRE=BASE/'theta10_lift_preflight.json'
W=BASE/'theta9_w320_dual_pairing.json'
SECTORS=((3,'128'),(3,'16'),(4,'128'),(4,'16'),(5,'128'),(5,'16'))


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    pre=json.loads(PRE.read_text());w=json.loads(W.read_text())
    if not (pre['passed'] and w['passed']):raise AssertionError('target contracts')
    bindings={str(p.relative_to(ROOT)):sha(p) for p in (PRE,W)}
    summary=[];total=0;nonzero=0
    for j,label in SECTORS:
        path=(BASE/'theta9_pair_j3_128.json' if (j,label)==(3,'128')
              else BASE/f'theta9_pair_j{j}_{label}_sector_v2.json')
        target=json.loads(path.read_text())
        expected=pre['theta9_target_by_radical_degree'][j][label]*(2 if label=='128' else 4)
        if not target['passed'] or target['paired_invariant_target_dimension']!=expected:
            raise AssertionError('sector dimension')
        pivots=target['exterior_pivot_rows']
        if len(pivots)!=expected//(2 if label=='128' else 4):
            raise AssertionError('exterior copy dimension')
        if not target['exterior_pivot_minor_diagonal_product']:
            raise AssertionError('exterior dual pairing degeneracy')
        if len({x['physical_mask'] for x in pivots})!=len(pivots):
            raise AssertionError('exterior pivot collision')
        values=target['projected_momentum_values']
        if len(values)!=expected or any(len(pair)!=2 for pair in values):
            raise AssertionError('momentum coordinate width')
        count=sum(any(pair) for pair in values)
        if count!=target['nonzero_projected_rows']:
            raise AssertionError('nonzero count')
        if target['physical_records_scanned']!=24411536:
            raise AssertionError('physical source coverage')
        summary.append({'j':j,'type':label,'target_singlets':expected,
                        'nonzero_defect_coordinates':count,
                        'first_nonzero':target['first_nonzero']})
        total+=expected;nonzero+=count
        bindings[str(path.relative_to(ROOT))]=sha(path)
    if total!=372 or nonzero!=114:raise AssertionError('complete target totals')
    if summary[4]['nonzero_defect_coordinates']!=0:
        raise AssertionError('j5/type128 fixed defect')
    report={'schema':'direct-splitting-fourform330-theta9-all372-target-binder-v1',
            'passed':True,'invariant_target_dimension':total,
            'nonzero_fixed_defect_coordinates':nonzero,'sectors':summary,
            'bindings':bindings,
            'proof_scope':'Exterior singleton pivots give nondegenerate pairing on each '
                          'abstract highest-copy space; W320 charge bilinear is '
                          'nondegenerate and supplies all four type16 and two type128 '
                          'highest covectors. Character inventory supplies exactly372 '
                          'target singlets in j3..j5.',
            'boundary':'Target coordinates and fixed momentum defect only. No theta10 '
                       'correction-image membership, off-support spill, higher momentum '
                       'lift, C_sigma or Fhat physical-head claim.'}
    out=BASE/'theta9_target_all372_binder.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'target_singlets':total,'nonzero_defect_coordinates':nonzero}),flush=True)


if __name__=='__main__':main()
