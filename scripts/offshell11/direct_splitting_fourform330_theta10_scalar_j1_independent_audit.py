#!/usr/bin/env python3
"""Independent physical j1 scalar coordinate and whole-source rowspace check."""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import hashlib
import itertools
import json

import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta4_image as bridge
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge
import direct_splitting_fourform330_theta10_source_abi_independent_audit as abi
import direct_splitting_fourform330_theta10_whole_lift_independent_audit as whole

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta10_scalar_j1_independent_audit.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def q(x):return Fraction(x[0],x[1])

def main():
    pivot_path=BASE/'theta10_scalar_target_all17_physical_pivots.json'
    highest_path=BASE/'theta10_scalar_target_highest_j1.json'
    source_path=BASE/'theta10_source_highest_fast_k1_84.json'
    if not source_path.exists():source_path=BASE/'theta10_source_highest_k1_84.json'
    adj_path=BASE/'theta10_scalar_all_j1_k1_84p.json'
    producer_path=BASE/'theta10_scalar_j01_rowspace.json'
    phase_path=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    pivot,highest,source,adj,primary=[json.loads(p.read_text()) for p in
                                      (pivot_path,highest_path,source_path,adj_path,producer_path)]
    j1=pivot['by_radical_degree'][1]
    assert j1['invariant_dimension']==highest['invariant_dimension']==1
    target=j1['pivot_masks'][0]
    assert j1['pivot_values']==[[-1,0]] and target==129269760
    g,c,h=scalar.frame()
    phase=json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    maps=bridge.spinor_maps(g,c,phase,charge.charge_dual())
    physical=defaultdict(lambda:[0,0])
    for radical,active,coefficient in highest['basis'][0]:
        mask,(re,im)=abi.physical_spin_word(radical,active,maps)
        physical[mask][0]+=coefficient*re
        physical[mask][1]+=coefficient*im
    physical={m:tuple(v) for m,v in physical.items() if any(v)}
    assert len(physical)==1584 and physical[target]==(-1,0)
    # Rebuild the reverse Gamma4 contraction query for one target mask.
    gamma=[g[1]+g[6],g[1]-g[6],*h]
    form_ids={form:i for i,form in enumerate(itertools.combinations(range(11),4))}
    reverse={}
    for form,fid in form_ids.items():
        matrix=jet.matrices(gamma,c,[1,-1]+[1]*9,form)[0]
        for first,second in itertools.combinations((i for i in range(32) if not target>>i&1),2):
            ar,ai=bridge.gaussian(matrix[first,second])
            if not (ar or ai):continue
            source_mask=target|(1<<first)|(1<<second)
            pos1=(source_mask&((1<<first)-1)).bit_count()
            pos2=((source_mask^(1<<first))&((1<<second)-1)).bit_count()
            sgn=-1 if (pos1+pos2)&1 else 1
            reverse[fid,source_mask]=(sgn*ar,sgn*ai)
    columns=[{'radical_degree':1,'copy':0,'seed':source['basis'][0]}]
    summary,tensor=lowering.transport('84',columns)
    external,_=abi.external_rows('84','84p')
    assert len(tensor)==len(external)==84
    direct=[Fraction(0),Fraction(0)]
    hits=0
    for ext,entry in enumerate(tensor):
        for radical,active,numerator,denominator in entry[0]:
            mask,spin=abi.physical_spin_word(radical,active,maps)
            for form,extphase in external[ext]:
                action=reverse.get((form,mask))
                if action is None:continue
                re,im=abi.multiply(abi.multiply(spin,extphase),action)
                direct[0]+=Fraction(numerator*re,denominator)
                direct[1]+=Fraction(numerator*im,denominator)
                hits+=1
    assert direct==[Fraction(-512),Fraction(0)]
    assert [q(x) for x in adj['scalar_coordinate_values_rational_pairs'][0][0]]==direct
    assert hits>0
    # Independently assemble the complete j1 row and reduce against saved
    # already independently vetted p0 plus necessary theta12 obstruction rows.
    pre=json.loads((BASE/'theta10_lift_preflight.json').read_text())
    sources=[]
    for k in range(11):
        for typ in ('36','84','126'):
            for branch in (('84p','84n') if typ=='84' else (typ,)):
                sources.extend((k,typ,branch,i) for i in range(pre['theta10_source_by_radical_degree'][k][typ]))
    assert len(sources)==650 and [list(s) for s in sources]==primary['source_labels']
    index={x:i for i,x in enumerate(sources)}
    j1row={}
    paths={str(p.relative_to(ROOT)):sha(p) for p in (pivot_path,highest_path,source_path,
                                                     adj_path,producer_path,phase_path)}
    for k in (1,2,3):
        for typ in ('36','84','126'):
            for branch in (('84p','84n') if typ=='84' else (typ,)):
                count=pre['theta10_source_by_radical_degree'][k][typ]
                if not count:continue
                path=BASE/f'theta10_scalar_all_j1_k{k}_{branch}.json'
                data=json.loads(path.read_text())
                assert data['copies']==list(range(count))
                paths[str(path.relative_to(ROOT))]=sha(path)
                for copy,values in enumerate(data['scalar_coordinate_values_rational_pairs']):
                    assert len(values)==1 and q(values[0][1])==0
                    value=q(values[0][0])
                    if value:j1row[index[k,typ,branch,copy]]=value
    assert sorted((i,str(v)) for i,v in j1row.items())==[tuple(x) for x in primary['scalar_j1_nonzero_columns']]
    # The saved full p0/obstruction rowspace was independently regenerated in
    # the bound receipt; here replay a direct exact null-vector check.
    witness={i:Fraction(n,d) for i,n,d in primary['scalar_j1_normalized_kernel_witness']['support']}
    assert len(witness)==42
    assert sum(j1row.get(i,0)*v for i,v in witness.items())==1
    p0_rows=0
    for j in range(10):
        for target_type in ('16','128'):
            pair_path=whole.pair_path(j,target_type)
            target_data=json.loads(pair_path.read_text())
            dim=target_data['paired_invariant_target_dimension']
            sums=[[Fraction(0),Fraction(0)] for _ in range(dim)]
            paths[str(pair_path.relative_to(ROOT))]=sha(pair_path)
            for k in (j,j+1):
                for typ in ('36','84','126'):
                    for branch in (('84p','84n') if typ=='84' else (typ,)):
                        copies=[copy for copy in range(pre['theta10_source_by_radical_degree'][k][typ])
                                if index[k,typ,branch,copy] in witness]
                        if not copies:continue
                        path=BASE/f'theta10_adjoint_k{k}_{branch}_j{j}_{target_type}.json'
                        data=json.loads(path.read_text())
                        paths[str(path.relative_to(ROOT))]=sha(path)
                        for copy in copies:
                            scale=witness[index[k,typ,branch,copy]]
                            for t,(re,im) in enumerate(data['projected_d0_values_rational_pairs'][copy]):
                                sums[t][0]+=scale*q(re)
                                sums[t][1]+=scale*q(im)
            assert all(x==[0,0] for x in sums)
            p0_rows+=2*dim
    assert p0_rows==1320
    for row in primary['obstruction_rows']:
        assert sum(q(row[i])*v for i,v in witness.items())==0
    receipt={'schema':'direct-splitting-fourform330-theta10-scalar-j1-independent-audit-v1',
             'passed':True,'target_j1_dimension':1,'target_physical_support':len(physical),
             'target_pivot_mask':target,'target_pivot_value':physical[target],
             'direct_k1_84p_copy0_scalar':[[x.numerator,x.denominator] for x in direct],
             'direct_original_transport_action_hits':hits,
             'j1_nonzero_source_columns':len(j1row),'j1_witness_terms':len(witness),
             'j1_witness_scalar':1,'j1_witness_p0_real_rows_zero':p0_rows,
             'j1_witness_three_obstruction_responses':[0,0,0],
             'input_sha256':paths,
             'scope':'Independent j1 scalar target physical pivot and one full original-transport Hodge/RJ/Gamma4 source column. All650 j1 source coordinates are reassembled from bound adjoint receipts; the 42-term candidate is directly zero on all1320 p0 real rows and three lift-obstruction rows but has j1 scalar one. With separately audited p0-plus-obstruction rank598 this proves j1-augmented rank599. No first-lift or off-shell existence claim.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),direct,hits)

if __name__=='__main__':main()
