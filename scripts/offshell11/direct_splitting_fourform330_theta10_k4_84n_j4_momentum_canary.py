#!/usr/bin/env python3
"""Direct original-transport k4/84n momentum cell on theta11 j4 target."""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json

import direct_splitting_fourform330_theta12_physical_columns_independent_audit as prior
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta4_image as bridge
import direct_splitting_fourform330_d1_320_theta11_residual_probe as probe
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta10_k4_84n_copy0_j4_16_momentum_independent_canary.json'

def sha(p):return sha256(p.read_bytes()).hexdigest()

def main():
    high_path=BASE/'theta10_source_highest_fast_k4_84.json'
    if not high_path.exists():high_path=BASE/'theta10_source_highest_k4_84.json'
    pair_path=BASE/'theta11_pair_j4_16.json'
    pre_path=BASE/'theta12_lift_preflight.json'
    dual_path=BASE/'theta9_w320_dual_pairing.json'
    primary_path=BASE/'theta10_momentum_pullback_k4_84n_j4_16.json'
    high,pair,pre,dual,primary=[json.loads(p.read_text()) for p in
                               (high_path,pair_path,pre_path,dual_path,primary_path)]
    assert all(x['passed'] for x in (high,pair,pre,dual,primary))
    pivot=pair['exterior_pivot_rows'][0]['physical_mask']
    covector=dual['highest_covectors']['16']['covector_rows'][0]
    _,inverse=probe.action_tables()
    paction={rho:(beta,sign) for beta,rho,sign in pre['momentum_active_spinor_entries']}
    query=defaultdict(list)
    for flat,wr,wi in covector:
        a,alpha=divmod(flat,32)
        for rho,(beta,psign) in paction.items():
            if not pivot>>rho&1:continue
            source_mask=pivot^(1<<rho)
            sign=-1 if (source_mask&((1<<rho)-1)).bit_count()&1 else 1
            for form,ar,ai in inverse[a,alpha,beta]:
                z=prior.mul((wr,wi),(ar,ai))
                z=(sign*psign*z[0],sign*psign*z[1])
                if z!=(0,0):query[form,source_mask].append(z)
    g,c,h=scalar.frame()
    phase=json.loads(prior.PHASE.read_text())['abstract_spinor_phase_from_physical']
    maps=bridge.spinor_maps(g,c,phase,charge.charge_dual())
    _,transport=lowering.transport('84',[{'radical_degree':4,'copy':0,'seed':high['basis'][0]}])
    external,nonself=prior.external_rows('84','84n')
    total=[Fraction(0),Fraction(0)]
    records=matched=hits=0;first=None
    for extid,copies in enumerate(transport):
        for radical,active,num,den in copies[0]:
            records+=1
            parts=[maps[0][i] for i in radical]+[maps[1][i] for i in active]
            labels=[i for i,_ in parts]
            orient=prior.orient(labels);assert orient
            spin=(orient,0)
            for _,factor in parts:spin=prior.mul(spin,factor)
            mask=sum(1<<i for i in labels)
            if not any((form,mask) in query for form,_ in external[extid]):continue
            matched+=1
            for form,form_factor in external[extid]:
                for action in query.get((form,mask),()):
                    re,im=prior.mul(prior.mul(spin,form_factor),action)
                    total[0]+=Fraction(num*re,den)
                    total[1]+=Fraction(num*im,den)
                    hits+=1
                    if first is None and (re or im):first=[extid,form,mask,re,im]
    expected=[Fraction(*x) for x in primary['projected_momentum_values_rational_pairs'][0][0]]
    assert total==expected==[Fraction(17424),Fraction(0)]
    assert records>0 and hits>0 and first is not None
    paths=[high_path,pair_path,pre_path,dual_path,primary_path,prior.PHASE,probe.ACTIONS]
    receipt={'schema':'direct-splitting-fourform330-theta10-k4-84n-j4-momentum-canary-v1',
             'passed':True,'target_type':'16','target_copy':0,'W320_copy':0,
             'source_records':records,'matched_masks':matched,'action_hits':hits,
             'value':[[x.numerator,x.denominator] for x in total],
             'nonself_hodge_pairs':nonself,'one_record_mutation':first,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in paths},
             'scope':'One original k4/84n copy0 highest-to-physical Hodge/RJ source and C Gamma p theta projected W320 momentum cell on j4/type16. One-cell ABI canary, not a whole-sector or full-lift audit.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),records,hits,total)

if __name__=='__main__':main()
