#!/usr/bin/env python3
"""Exact character and radical-support inventory for the 19-term first lift."""
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_higher_character as character
import direct_splitting_fourform330_scalar_gate as scalar

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
WITNESS=BASE/'theta10_full_symbol_rank.json'
PHYSICAL=BASE/'theta10_19term_gpu_output_validate.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def convolution(a,b):
    out=defaultdict(int)
    for x,u in a.items():
        for y,v in b.items():
            out[tuple(x[i]+y[i] for i in range(4))]+=u*v
    return out


def main():
    witness=json.loads(WITNESS.read_text())
    physical=json.loads(PHYSICAL.read_text())
    if not physical['passed'] or not witness['scalar_normalized_kernel_witness']:
        raise AssertionError('witness/physical evidence')
    radical=sorted({witness['source_labels'][i][0]
                    for i,_,_ in witness['scalar_normalized_kernel_witness']['support']})
    if radical!=[0,1,2]:raise AssertionError('leading radical support')
    weights=list(itertools.product((-1,1),repeat=4))
    one=[{(0,0,0,0):1}]+[{} for _ in range(12)]
    for weight in weights:
        for degree in range(12,0,-1):
            for old,count in list(one[degree-1].items()):
                new=tuple(old[i]+weight[i] for i in range(4))
                one[degree][new]=one[degree].get(new,0)+count
    rho,weyl=character.weyl_signed_rho()
    source=[]
    for k in range(13):
        product=convolution(one[k],one[12-k])
        row={label:character.multiplicity(product,rho,weyl,highest)
             for label,highest in character.TARGETS.items()}
        row['physical_total']=row['36']+2*row['84']+row['126']
        source.append(row)
    target=[]
    for j in range(12):
        product=convolution(one[j],one[11-j])
        m16=character.multiplicity(product,rho,weyl,(1,1,1,1))
        m128=character.multiplicity(product,rho,weyl,(3,1,1,1))
        target.append({'16':m16,'128':m128,
                       'W320_singlets':4*m16+2*m128})
    if any(row!=source[12-k] for k,row in enumerate(source)):
        raise AssertionError('source factor swap')
    if any(row!=target[11-j] for j,row in enumerate(target)):
        raise AssertionError('target factor swap')
    g,c,h=scalar.frame()
    momentum=c@g[1]
    paction=[[beta,rho_index,int(momentum[beta,rho_index])]
             for beta in range(32) for rho_index in range(32)
             if momentum[beta,rho_index]]
    if len(paction)!=16 or any(beta<16 or rho_index<16
                               for beta,rho_index,_ in paction):
        raise AssertionError('momentum radical preservation')
    residual_j=[0,1,2]
    necessary_k=[0,1,2,3]
    report={'schema':'direct-splitting-fourform330-theta12-lift-preflight-v1',
            'passed':True,'theta12_source_by_radical_degree':source,
            'theta11_target_by_radical_degree':target,
            'total_theta12_source_channels':sum(x['physical_total'] for x in source),
            'total_theta11_target_singlets':sum(x['W320_singlets'] for x in target),
            'leading_theta10_radical_degrees':radical,
            'momentum_active_spinor_entries':paction,
            'necessary_residual_radical_degrees':residual_j,
            'necessary_theta12_correction_radical_degrees':necessary_k,
            'necessary_theta12_source_channels':sum(source[k]['physical_total'] for k in necessary_k),
            'necessary_theta11_target_singlets':sum(target[j]['W320_singlets'] for j in residual_j),
            'bindings':{str(p.relative_to(ROOT)):sha(p) for p in (WITNESS,PHYSICAL)},
            'boundary':'Character and radical-support inventory only. The first momentum '
                       'defect and theta12 correction image are not computed. Zero on '
                       'necessary residual grades would not prove full lift because '
                       'off-support spill and outer correction channels remain.'}
    out=BASE/'theta12_lift_preflight.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'total_source':report['total_theta12_source_channels'],
                      'necessary_source':report['necessary_theta12_source_channels'],
                      'necessary_target':report['necessary_theta11_target_singlets']}))


if __name__=='__main__':main()
