#!/usr/bin/env python3
"""Independent direct physical k4/84n theta12 correction on j4."""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import hashlib
import itertools
import json

import numpy as np

import direct_splitting_fourform330_theta12_physical_columns_independent_audit as prior
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta4_image as bridge
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_k4_84n_copy0_j4_physical_independent_audit.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def query_j4(g,c,h,W):
    gamma=[g[1]+g[6],g[1]-g[6],*h]
    metric=[1,-1]+[1]*9
    action=sextic.projected_actions(gamma,c,metric,[c@x@(-c) for x in gamma])
    inverse=defaultdict(list)
    for formid,form in enumerate(itertools.combinations(range(11),4)):
        for beta,entries in enumerate(action[form]):
            for a,alpha,value in entries:
                v=prior.gaussian(value)
                if v!=(0,0):inverse[a,alpha,beta].append((formid,v))
    B=np.kron(np.diag(metric),-c)
    query=defaultdict(list);blocks={};row_id=0;hashes={}
    for typ in ('16','128'):
        pair_path=BASE/f'theta11_pair_j4_{typ}.json'
        pair=json.loads(pair_path.read_text())
        selected=W['blocks'][typ]['selected_independent_seed_indices']
        covectors=[]
        for idx in selected:
            vec=np.zeros(352,dtype=complex)
            for a,alpha,re,im in W['blocks'][typ]['projected_basis_sparse'][idx]:
                vec[a*32+alpha]=complex(re,im)
            covectors.append([(flat,prior.gaussian(v)) for flat,v in enumerate(vec@B) if v])
        start=row_id
        for cov in covectors:
            for pivot in pair['exterior_pivot_rows']:
                target_mask=pivot['physical_mask']
                for flat,wr in cov:
                    a,alpha=divmod(flat,32)
                    for beta in range(32):
                        if target_mask>>beta&1:continue
                        source_mask=target_mask|(1<<beta)
                        sign=-1 if (source_mask&((1<<beta)-1)).bit_count()&1 else 1
                        for form,ar in inverse[a,alpha,beta]:
                            x=prior.mul(wr,ar)
                            x=sign*x[0],sign*x[1]
                            if x!=(0,0):query[form,source_mask].append((row_id,x))
                row_id+=1
        blocks[typ]=(start,row_id)
        hashes[str(pair_path.relative_to(ROOT))]=sha(pair_path)
    assert row_id==178 and blocks=={'16':(0,72),'128':(72,178)}
    return query,blocks,hashes

def main():
    g,c,h=scalar.frame()
    phase=json.loads(prior.PHASE.read_text())['abstract_spinor_phase_from_physical']
    maps=bridge.spinor_maps(g,c,phase,charge.charge_dual())
    W=json.loads(prior.W320.read_text())
    query,blocks,hashes=query_j4(g,c,h,W)
    highest_path=BASE/'theta12_source_highest_fast_k4_84.json'
    highest=json.loads(highest_path.read_text())
    _,transport=lowering.transport('84',[{'radical_degree':4,'copy':0,'seed':highest['basis'][0]}])
    external,nonself=prior.external_rows('84','84n')
    assert len(transport)==len(external)==84
    values=[[Fraction(0),Fraction(0)] for _ in range(178)]
    records=matched=hits=0;first=None
    for extid,copies in enumerate(transport):
        for radical,active,numerator,denominator in copies[0]:
            records+=1
            entries=[maps[0][i] for i in radical]+[maps[1][i] for i in active]
            indices=[i for i,_ in entries]
            sign=prior.orient(indices);assert sign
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
                    if first is None and (re or im):first=[extid,row,re,im]
    for typ in ('16','128'):
        path=BASE/f'theta12_adjoint_k4_84n_j4_{typ}.json'
        data=json.loads(path.read_text());a,b=blocks[typ]
        expected=[[Fraction(*part) for part in pair]
                  for pair in data['projected_d0_values_rational_pairs'][0]]
        assert values[a:b]==expected
        hashes[str(path.relative_to(ROOT))]=sha(path)
    direct_path=BASE/'theta12_direct_k4_84n_copy0_j4_16.json'
    direct=json.loads(direct_path.read_text())
    assert direct['source_records_checked']==records
    assert values[:72]==[[Fraction(*part) for part in pair]
                         for pair in direct['projected_d0_values_rational_pairs']]
    hashes.update({str(p.relative_to(ROOT)):sha(p) for p in
                   (highest_path,direct_path,prior.PHASE,prior.W320)})
    assert records==1566784 and hits>=direct['action_hits']==2640 and first is not None
    receipt={'schema':'direct-splitting-fourform330-theta12-k4-84n-j4-independent-audit-v1',
             'passed':True,'source_records':records,'matched_masks':matched,
             'action_hits_both_target_types':hits,'producer_type16_hits':direct['action_hits'],
             'all178_complex_coordinates_match':True,
             'nonself_hodge_pairs':nonself,'first_nonzero_mutation':first,
             'input_sha256':hashes,
             'scope':'One nonzero k4/84n copy0 physical Hodge-paired R/J/projected-D canary on all j4 type16/128 invariant coordinates. Does not alone certify all249 correction columns.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),records,hits)

if __name__=='__main__':main()
