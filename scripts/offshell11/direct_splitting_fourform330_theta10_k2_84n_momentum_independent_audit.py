#!/usr/bin/env python3
"""Independent physical momentum pullback of a nontrivial k2/84n source copy."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta4_image as bridge
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge
from direct_splitting_fourform330_theta12_physical_columns_independent_audit import (
    external_rows, gaussian, mul, orient)

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'theta10_k2_84n_copy0_momentum_independent_audit.json'
PHASE = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
HIGHEST = BASE / 'theta10_source_highest_fast_k2_84.json'
W320 = BASE / 'theta9_w320_physical_highest.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    highest = json.loads(HIGHEST.read_text())
    W = json.loads(W320.read_text())
    assert highest['passed'] and W['passed']
    g,c,h = scalar.frame()
    phase = json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    maps = bridge.spinor_maps(g,c,phase,charge.charge_dual())
    metric = [1,-1]+[1]*9
    B = np.kron(np.diag(metric),-c)
    gamma = [g[1]+g[6],g[1]-g[6],*h]
    action = sextic.projected_actions(gamma,c,metric,
                                      [c@x@(-c) for x in gamma])
    inverse = defaultdict(list)
    for formid,form in enumerate(itertools.combinations(range(11),4)):
        for beta,entries in enumerate(action[form]):
            for a,alpha,value in entries:
                z=gaussian(value)
                if z != (0,0):inverse[a,alpha,beta].append((formid,z))
    momentum=c@g[1]
    paction=[(beta,rho,int(momentum[beta,rho]))
             for beta in range(32) for rho in range(32) if momentum[beta,rho]]
    assert len(paction)==16 and all(beta>=16 and rho>=16 for beta,rho,_ in paction)
    query=defaultdict(list)
    blocks={}
    paths=[HIGHEST,W320,PHASE]
    rowid=0
    for typ in ('16','128'):
        path=BASE/f'theta11_pair_j2_{typ}.json'
        pair=json.loads(path.read_text());assert pair['passed'];paths.append(path)
        covectors=[]
        for index in W['blocks'][typ]['selected_independent_seed_indices']:
            vector=np.zeros(352,dtype=complex)
            for a,alpha,re,im in W['blocks'][typ]['projected_basis_sparse'][index]:
                vector[a*32+alpha]=complex(re,im)
            covectors.append([(flat,gaussian(value)) for flat,value in enumerate(vector@B) if value])
        start=rowid
        for covector in covectors:
            for pivot in pair['exterior_pivot_rows']:
                target=pivot['physical_mask']
                for flat,wr in covector:
                    a,alpha=divmod(flat,32)
                    for beta,rho,psign in paction:
                        if not(target>>rho&1):continue
                        source=target^(1<<rho)
                        sign=-1 if (source&((1<<rho)-1)).bit_count()&1 else 1
                        for form,ar in inverse[a,alpha,beta]:
                            value=mul(wr,ar)
                            value=(sign*psign*value[0],sign*psign*value[1])
                            if value!=(0,0):query[form,source].append((rowid,value))
                rowid+=1
        blocks[typ]=(start,rowid)
    assert rowid==60
    _,transport=lowering.transport('84',[{'radical_degree':2,'copy':0,
                                         'seed':highest['basis'][0]}])
    external,nonself=external_rows('84','84n')
    assert len(transport)==len(external)==84
    values=[[Fraction(0),Fraction(0)] for _ in range(60)]
    records=matched=hits=0
    for extid,copies in enumerate(transport):
        for radical,active,num,den in copies[0]:
            records+=1
            mapped=[maps[0][i] for i in radical]+[maps[1][i] for i in active]
            labels=[i for i,_ in mapped]
            sign=orient(labels)
            assert sign
            spinphase=(sign,0)
            for _,value in mapped:spinphase=mul(spinphase,value)
            mask=sum(1<<i for i in labels)
            if not any((form,mask) in query for form,_ in external[extid]):continue
            matched+=1
            for form,phase_form in external[extid]:
                for row,factor in query.get((form,mask),()):
                    x=mul(mul(spinphase,phase_form),factor)
                    values[row][0]+=Fraction(num*x[0],den)
                    values[row][1]+=Fraction(num*x[1],den)
                    hits+=1
    for typ in ('16','128'):
        path=BASE/f'theta10_momentum_pullback_k2_84n_j2_{typ}.json'
        adj=json.loads(path.read_text())
        assert adj['passed']
        start,end=blocks[typ]
        expected=[[Fraction(*x) for x in pair]
                  for pair in adj['projected_momentum_values_rational_pairs'][0]]
        assert values[start:end]==expected
        paths.append(path)
    assert values[0]==[Fraction(1936),Fraction(0)]
    report={'schema':'direct-splitting-fourform330-theta10-k2-84n-momentum-independent-audit-v1',
            'passed':True,'abstract_transport_records':records,
            'queried_source_masks':matched,'direct_action_hits':hits,
            'nonself_hodge_pairs':nonself,'paired_target_coordinates':60,
            'first_coordinate':[1936,0],
            'scope':'One nonconsecutive k2/84n source copy independently transported through Hodge-paired external map, R·J spinor join and direct CΓp projected action to all j2 paired theta11 coordinates. It validates one momentum-pullback column, not the entire 64-column family.',
            'input_sha256':{str(path.relative_to(ROOT)):sha(path) for path in paths}}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
