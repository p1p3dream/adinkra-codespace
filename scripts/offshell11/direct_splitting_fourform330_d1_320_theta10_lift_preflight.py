#!/usr/bin/env python3
"""Exact character/support inventory for first lift of the theta-eight witness."""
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
WITNESS=BASE/'theta8_leading_28term_full_symbol_receipt.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def convolution(a,b):
    out=defaultdict(int)
    for x,u in a.items():
        for y,v in b.items():
            out[tuple(x[i]+y[i] for i in range(4))]+=u*v
    return out


def main():
    witness=json.loads(WITNESS.read_text())
    if not witness['passed'] or witness['source_radical_degrees']!=[3,4,5]:
        raise AssertionError('witness support')
    weights=list(itertools.product((-1,1),repeat=4))
    one=[{(0,0,0,0):1}]+[{} for _ in range(10)]
    for weight in weights:
        for degree in range(10,0,-1):
            for old,count in list(one[degree-1].items()):
                new=tuple(old[i]+weight[i] for i in range(4))
                one[degree][new]=one[degree].get(new,0)+count
    rho,weyl=character.weyl_signed_rho()
    source=[]
    for k in range(11):
        product=convolution(one[k],one[10-k])
        row={label:character.multiplicity(product,rho,weyl,highest)
             for label,highest in character.TARGETS.items()}
        row['physical_total']=row['36']+2*row['84']+row['126']
        source.append(row)
    target=[]
    for j in range(10):
        product=convolution(one[j],one[9-j])
        m16=character.multiplicity(product,rho,weyl,(1,1,1,1))
        m128=character.multiplicity(product,rho,weyl,(3,1,1,1))
        target.append({'16':m16,'128':m128,
                       'W320_singlets':4*m16+2*m128})
    g,c,h=scalar.frame()
    momentum=c@g[1]
    paction=[]
    for beta in range(32):
        for rho_index in range(32):
            value=momentum[beta,rho_index]
            if value:
                paction.append([beta,rho_index,int(value)])
    if len(paction)!=16 or any(beta<16 or rho_index<16
                                for beta,rho_index,_ in paction):
        raise AssertionError('momentum active support')
    if sum(row['physical_total'] for row in source)!=650:
        raise AssertionError('theta10 source count')
    if sum(row['W320_singlets'] for row in target)!=660:
        raise AssertionError('theta9 target count')
    necessary=list(range(3,7))
    if sum(source[k]['physical_total'] for k in necessary)!=444:
        raise AssertionError('necessary source count')
    out=BASE/'theta10_lift_preflight.json'
    report={'schema':'direct-splitting-fourform330-320-theta10-lift-preflight-v1',
            'passed':True,'theta10_source_by_radical_degree':source,
            'theta9_target_by_radical_degree':target,
            'total_theta10_source_channels':650,
            'total_theta9_target_singlets':660,
            'theta8_witness_source_radical_degrees':[3,4,5],
            'momentum_term_active_spinor_entries':paction,
            'momentum_residual_radical_degrees':[3,4,5],
            'necessary_theta10_source_radical_degrees':necessary,
            'necessary_theta10_source_channels':444,
            'necessary_theta9_target_singlets':sum(target[j]['W320_singlets']
                                                   for j in (3,4,5)),
            'bindings':{str(WITNESS.relative_to(ROOT)):sha(WITNESS)},
            'boundary':'Character and radical-support inventory only. It '
                       'does not compute the theta9 momentum residual, theta10 '
                       'ordinary-symbol image, a lift, C_sigma or Fhat.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'necessary_source_channels':444,
                      'necessary_target_singlets':report['necessary_theta9_target_singlets']}))


if __name__=='__main__':main()
