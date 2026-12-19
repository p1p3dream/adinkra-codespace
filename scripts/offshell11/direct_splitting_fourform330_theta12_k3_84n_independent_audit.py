#!/usr/bin/env python3
"""Direct physical k3/84n correction-column replay on all j2 targets."""
from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import hashlib
import json

import direct_splitting_fourform330_theta12_physical_columns_independent_audit as prior
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta4_image as bridge
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_k3_84n_copy0_physical_independent_audit.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    g,c,h=scalar.frame()
    phase=json.loads(prior.PHASE.read_text())['abstract_spinor_phase_from_physical']
    maps=bridge.spinor_maps(g,c,phase,charge.charge_dual())
    w=json.loads(prior.W320.read_text())
    query,blocks,hashes=prior.query_map(g,c,h,maps,w)
    highest_path=BASE/'theta12_source_highest_fast_k3_84.json'
    if not highest_path.exists():highest_path=BASE/'theta12_source_highest_k3_84.json'
    highest=json.loads(highest_path.read_text())
    _,transport=lowering.transport('84',[{'radical_degree':3,'copy':0,'seed':highest['basis'][0]}])
    external,nonself=prior.external_rows('84','84n')
    assert len(transport)==len(external)==84
    values=[[Fraction(0),Fraction(0)] for _ in range(60)]
    records=matched=hits=0
    first=None
    for extid,copies in enumerate(transport):
        for radical,active,numerator,denominator in copies[0]:
            records+=1
            entries=[maps[0][i] for i in radical]+[maps[1][i] for i in active]
            indices=[i for i,_ in entries]
            sign=prior.orient(indices)
            assert sign
            phase_pair=(sign,0)
            for _,v in entries:phase_pair=prior.mul(phase_pair,v)
            mask=sum(1<<i for i in indices)
            if not any((form,mask) in query for form,_ in external[extid]):continue
            matched+=1
            for form,ext_phase in external[extid]:
                for row,action in query.get((form,mask),()):
                    re,im=prior.mul(prior.mul(phase_pair,ext_phase),action)
                    values[row][0]+=Fraction(numerator*re,denominator)
                    values[row][1]+=Fraction(numerator*im,denominator)
                    hits+=1
                    if first is None and (re or im):
                        first={'external_index':extid,'row':row,'radical':radical,
                               'active':active,'unit_numerator_delta':[re,im]}
    for typ in ('16','128'):
        path=BASE/f'theta12_adjoint_k3_84n_j2_{typ}.json'
        data=json.loads(path.read_text())
        a,b=blocks[typ]
        expected=[[Fraction(*part) for part in pair]
                  for pair in data['projected_d0_values_rational_pairs'][0]]
        assert values[a:b]==expected
        hashes[str(path.relative_to(ROOT))]=sha(path)
    direct_path=BASE/'theta12_direct_k3_84n_copy0_j2_16.json'
    direct=json.loads(direct_path.read_text())
    assert direct['passed'] and direct['source_records_checked']==records
    a,b=blocks['16']
    expected=[[Fraction(*part) for part in pair]
              for pair in direct['projected_d0_values_rational_pairs']]
    assert values[a:b]==expected
    hashes[str(direct_path.relative_to(ROOT))]=sha(direct_path)
    assert records>0 and hits>0 and first is not None
    hashes[str(highest_path.relative_to(ROOT))]=sha(highest_path)
    hashes[str(prior.PHASE.relative_to(ROOT))]=sha(prior.PHASE)
    hashes[str(prior.W320.relative_to(ROOT))]=sha(prior.W320)
    receipt={'schema':'direct-splitting-fourform330-theta12-k3-84n-physical-independent-audit-v1',
             'passed':True,'abstract_records':records,'matched_masks':matched,
             'direct_action_hits':hits,'producer_type16_hits':direct['action_hits'],
             'nonself_hodge_pairs':nonself,
             'first_nonzero_mutation':first,'all60_j2_paired_coordinates_match':True,
             'nonzero_coordinates':sum(any(pair) for pair in values),
             'input_sha256':hashes,
             'scope':'Independent direct-forward physical transport and projected-D pairing for one k3/84n correction column, all j2 type16/128 coordinates. Hodge-paired external 84n, R/J spinor map, gamma action. One-column ABI canary, not a full correction-image theorem.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),records,hits)

if __name__=='__main__':main()
