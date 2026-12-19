#!/usr/bin/env python3
"""Direct physical theta10 k2/84p scalar contraction on both j2 pivots."""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import hashlib
import itertools
import json

import direct_splitting_fourform330_theta12_physical_columns_independent_audit as prior
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta4_image as bridge
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta10_j2_k2_84p_copy0_scalar_physical_independent_audit.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    target_path=BASE/'theta10_scalar_target_all17_physical_pivots.json'
    highest_path=BASE/'theta10_source_highest_fast_k2_84.json'
    if not highest_path.exists():highest_path=BASE/'theta10_source_highest_k2_84.json'
    primary_path=BASE/'theta10_scalar_all_j2_k2_84p.json'
    target,highest,primary=[json.loads(p.read_text()) for p in
                            (target_path,highest_path,primary_path)]
    pivots=next(x['pivot_masks'] for x in target['by_radical_degree'] if x['radical_degree']==2)
    assert len(pivots)==2
    g,c,h=scalar.frame()
    gamma=[g[1]+g[6],g[1]-g[6],*h]
    metric=[1,-1]+[1]*9
    phase=json.loads(prior.PHASE.read_text())['abstract_spinor_phase_from_physical']
    maps=bridge.spinor_maps(g,c,phase,charge.charge_dual())
    _,transport=lowering.transport('84',[{'radical_degree':2,'copy':0,'seed':highest['basis'][0]}])
    external,nonself=prior.external_rows('84','84p')
    query=defaultdict(list)
    for formid,form in enumerate(itertools.combinations(range(11),4)):
        matrix=jet.matrices(gamma,c,metric,form)[0]
        for row,target_mask in enumerate(pivots):
            absent=[i for i in range(32) if not target_mask>>i&1]
            for a,b in itertools.combinations(absent,2):
                z=matrix[a,b]
                if not z:continue
                source_mask=target_mask|(1<<a)|(1<<b)
                pa=(source_mask&((1<<a)-1)).bit_count()
                pb=(source_mask&((1<<b)-1)).bit_count()
                derivative_sign=-1 if (pa+pb-1)&1 else 1
                zr,zi=prior.gaussian(derivative_sign*z)
                if zr or zi:query[formid,source_mask].append((row,(zr,zi)))
    values=[[Fraction(0),Fraction(0)] for _ in pivots]
    records=matched=hits=0;first=None
    for extid,copies in enumerate(transport):
        for radical,active,numerator,denominator in copies[0]:
            records+=1
            parts=[maps[0][i] for i in radical]+[maps[1][i] for i in active]
            indices=[i for i,_ in parts]
            sign=prior.orient(indices);assert sign
            spin=(sign,0)
            for _,z in parts:spin=prior.mul(spin,z)
            mask=sum(1<<i for i in indices)
            if not any((form,mask) in query for form,_ in external[extid]):continue
            matched+=1
            for form,ext_value in external[extid]:
                for row,action in query.get((form,mask),()):
                    re,im=prior.mul(prior.mul(spin,ext_value),action)
                    values[row][0]+=Fraction(numerator*re,denominator)
                    values[row][1]+=Fraction(numerator*im,denominator)
                    hits+=1
                    if first is None and (re or im):first=[extid,row,re,im]
    expected=[[Fraction(*x) for x in pair]
              for pair in primary['scalar_coordinate_values_rational_pairs'][0]]
    assert values==expected==[[Fraction(-32),Fraction(0)],[Fraction(64),Fraction(0)]]
    assert records>0 and hits>0 and first is not None
    paths=[target_path,highest_path,primary_path,prior.PHASE]
    receipt={'schema':'direct-splitting-fourform330-theta10-j2-k2-84p-source-canary-v1',
             'passed':True,'source_records':records,'matched_source_masks':matched,
             'direct_scalar_action_hits':hits,'nonself_hodge_pairs':nonself,
             'values':[[[v.numerator,v.denominator] for v in pair] for pair in values],
             'first_nonzero_unit_mutation':first,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in paths},
             'scope':'One original highest-to-physical k2/84p copy0 source, paired external Hodge, R/J, and direct C Gamma4 second derivative to both j2 scalar pivot masks. One-column physical ABI canary, not a full lift.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),records,hits)

if __name__=='__main__':main()
