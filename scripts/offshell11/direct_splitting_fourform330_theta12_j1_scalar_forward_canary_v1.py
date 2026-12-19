#!/usr/bin/env python3
"""Independent physical forward control of the theta12 j1 scalar response."""
import argparse
import hashlib
import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta4_image as bridge
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge
import direct_splitting_fourform330_theta10_source_abi_independent_audit as abi

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
TARGET=BASE/'theta12_scalar_target_theta10_j1_basis_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(1,2,3,4))
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    parser.add_argument('copy',type=int)
    parser.add_argument('--j',type=int,choices=(1,2),default=1)
    args=parser.parse_args()
    if args.k not in (args.j,args.j+1,args.j+2):raise AssertionError('radical support')
    label='84' if args.branch.startswith('84') else args.branch
    source_path=BASE/f'theta12_source_highest_fast_k{args.k}_{label}.json'
    if not source_path.exists():source_path=BASE/f'theta12_source_highest_k{args.k}_{label}.json'
    source=json.loads(source_path.read_text())
    assert source['passed'] and 0<=args.copy<source['multiplicity']
    target_path=BASE/f'theta12_scalar_target_theta10_j{args.j}_basis_v1.json'
    target=json.loads(target_path.read_text())
    assert target['passed'] and target['coordinate_value']==([1,0] if args.j==1 else [2,0])
    pivot=target['coordinate_mask']
    g,c,h=scalar.frame()
    phase_path=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase=json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    maps=bridge.spinor_maps(g,c,phase,charge.charge_dual())
    gamma=[g[1]+g[6],g[1]-g[6],*h]
    reverse={}
    for fid,form in enumerate(itertools.combinations(range(11),4)):
        matrix=jet.matrices(gamma,c,[1,-1]+[1]*9,form)[0]
        for first,second in itertools.combinations((i for i in range(32) if not pivot>>i&1),2):
            ar,ai=bridge.gaussian(matrix[first,second])
            if not (ar or ai):continue
            smask=pivot|(1<<first)|(1<<second)
            pos1=(smask&((1<<first)-1)).bit_count()
            pos2=((smask^(1<<first))&((1<<second)-1)).bit_count()
            orientation=-1 if (pos1+pos2)&1 else 1
            reverse[fid,smask]=(orientation*ar,orientation*ai)
    _,tensor=lowering.transport(label,[{'radical_degree':args.k,
                                        'copy':args.copy,
                                        'seed':source['basis'][args.copy]}])
    external,_=abi.external_rows(label,args.branch)
    assert len(tensor)==len(external)
    result=[Fraction(0),Fraction(0)];records=hits=0;first_hit=None
    for ext,entry in enumerate(tensor):
        for radical,active,numerator,denominator in entry[0]:
            records+=1
            mask,spin=abi.physical_spin_word(radical,active,maps)
            for form,extphase in external[ext]:
                action=reverse.get((form,mask))
                if action is None:continue
                re,im=abi.multiply(abi.multiply(spin,extphase),action)
                result[0]+=Fraction(numerator*re,denominator)
                result[1]+=Fraction(numerator*im,denominator)
                hits+=1
                if first_hit is None:first_hit=[ext,form,mask,re,im]
    adj_path=BASE/f'theta12_j{args.j}_scalar_source_k{args.k}_{args.branch}_v1.json'
    adj=json.loads(adj_path.read_text())
    field=('scalar_values_rational_pairs' if args.j==1 else
           'scalar_pivot_values_rational_pairs')
    expected=[Fraction(*part) for part in adj[field][args.copy]]
    assert result==expected,(result,expected)
    out=BASE/f'theta12_j{args.j}_scalar_forward_k{args.k}_{args.branch}_copy{args.copy}_v1.json'
    report={'schema':f'direct-splitting-fourform330-theta12-j{args.j}-scalar-forward-canary-v1',
            'passed':True,'source_radical_degree':args.k,'branch':args.branch,'copy':args.copy,
            'source_records_checked':records,'action_hits':hits,'first_hit':first_hit,
            'direct_scalar_value':[[x.numerator,x.denominator] for x in result],
            'adjoint_equal':True,
            'bindings':{str(p.relative_to(ROOT)):sha(p)
                        for p in (target_path,source_path,phase_path,adj_path)},
            'boundary':'One exact original-forward source column; not a full source-row audit.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'records':records,'hits':hits,'value':str(result)}))


if __name__=='__main__':main()
