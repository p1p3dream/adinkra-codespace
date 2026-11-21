#!/usr/bin/env python3
"""Exact response of the s2 old-only row covector on k6 vector null-leg channels."""
import hashlib, json, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
HIGHEST = BASE/'coupled_vector_320_theta8_highest_k2_scalar_v1.json'
CHAR = BASE/'coupled_vector_320_theta8_character_v1.json'
REL = BASE/'coupled_vector_320_transverse_third_s2_exact_row_obstruction_v1.json'
OUT = BASE/'coupled_vector_320_transverse_third_s2_vector_k6_scalar_row_response_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def pair(value):
    return old.gaussian(value)

def mul(x,y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]

def main():
    assert not OUT.exists()
    highest = json.loads(HIGHEST.read_text())
    character = json.loads(CHAR.read_text())
    relation = json.loads(REL.read_text())
    assert all(item['passed'] for item in (highest,character,relation))
    assert highest['multiplicity'] == character['theta8_by_radical_degree'][6]['scalar_copies'] == 2
    target = {}
    for item in relation['primitive_integer_row_relation_terms']:
        a,alpha,mask,component=item['target']
        target.setdefault((a,alpha,mask),[]).append((component,item['coefficient']))
    masks={mask for _,_,mask in target}
    phase=json.loads((ROOT/'docs/11d-offshell-work/P06/'
                      'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                      'abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame()
    spinor=old.spinor_maps(g,c,phase,cd.charge_dual())
    gamma=[g[1]+g[6],g[1]-g[6]]+h
    metric=[1,-1]+[1]*9
    dual=[c@x@(-c) for x in gamma]
    actions={}
    for leg in (0,1):
        raw=[np.zeros((32,32),dtype=complex) for _ in range(11)]
        raw[leg]=c.astype(complex)
        projected,_=jet.project(raw,dual,metric)
        actions[leg]=[[(a,alpha,pair(projected[a][alpha,beta]))
                       for a in range(11) for alpha in range(32)
                       if projected[a][alpha,beta]]
                      for beta in range(32)]
    results=[]
    for copy, seed in enumerate(highest['basis']):
        swapped=[[active,radical,value,1] for radical,active,value in seed]
        assert all(len(r)==6 and len(a)==2 for r,a,_,_ in swapped)
        for leg in (0,1):
            source=old.source_column([swapped],[()],{():{leg:1}},spinor)
            response=0
            hits=0
            for (_,mask),value in source.items():
                remaining=mask
                while remaining:
                    bit=remaining&-remaining
                    beta=bit.bit_length()-1
                    remaining^=bit
                    lower=mask^bit
                    if lower not in masks:continue
                    orientation=-1 if (mask&(bit-1)).bit_count()&1 else 1
                    value_pair=pair(value)
                    for a,alpha,action in actions[leg][beta]:
                        row=target.get((a,alpha,lower))
                        if row is None:continue
                        image=mul(value_pair,action)
                        for component,weight in row:
                            response+=weight*orientation*image[component]
                            hits+=1
            results.append({'copy':copy,'null_leg':leg,
                            'physical_source_support':len(source),
                            'exact_row_response':response,
                            'contributing_action_hits':hits})
    report={
        'schema':'direct-splitting-coupled-vector-320-transverse-third-s2-vector-k6-scalar-row-response-v1',
        'passed':True,'channels':results,
        'any_nonzero_response':any(row['exact_row_response'] for row in results),
        'bindings':{str(p.relative_to(ROOT)):sha(p)
                    for p in (HIGHEST,CHAR,REL,Path(jet.__file__),Path(__file__))},
        'boundary':'Exact response of the old-only obstruction covector on the four k6 vector-parent null-leg channels. Nonzero response removes this particular separator but does not prove a full correction or coupled-parent lift. Zero response would leave other vector grades untested.'
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'channels':results}))

if __name__=='__main__':
    main()
