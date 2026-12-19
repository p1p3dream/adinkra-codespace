#!/usr/bin/env python3
"""Physical gamma-traceless W320 highest vectors for reduced theta-nine pairing."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_highest_gate as spin
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOURCE=BASE/'theta9_w320_ambient_highest.json'
PHASE=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
OUT=BASE/'theta9_w320_physical_highest.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(columns,prime=65521):
    imaginary=None
    for base in range(2,100):
        candidate=pow(base,(prime-1)//4,prime)
        if candidate*candidate%prime==prime-1:
            imaginary=candidate
            break
    if imaginary is None:raise AssertionError('no modular square root of -1')
    pivots={}
    for column in columns:
        row={i:(int(round(z.real))+imaginary*int(round(z.imag)))%prime
             for i,z in enumerate(column.flatten()) if z}
        row={i:v for i,v in row.items() if v}
        while row:
            lead=min(row)
            if lead not in pivots:
                pivots[lead]={i:v*pow(row[lead],-1,prime)%prime for i,v in row.items()}
                break
            factor=row[lead]
            prior=pivots[lead]
            row={i:(row.get(i,0)-factor*prior.get(i,0))%prime
                 for i in set(row)|set(prior)}
            row={i:v for i,v in row.items() if v}
    return len(pivots)


def main():
    abstract=json.loads(SOURCE.read_text())
    if not abstract['passed']:raise AssertionError('ambient highest')
    g,c,h=scalar.frame()
    phase=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    spinor=image.spinor_maps(g,c,phase,cd.charge_dual())
    gamma=[g[1]+g[6],g[1]-g[6]]+h
    metric=[1,-1]+[1]*9
    dual_gamma=[c@x@(-c) for x in gamma]
    vector=np.zeros((11,11),dtype=complex)
    vector[0,0]=1;vector[1,1]=1
    for i in range(9):
        for axis,value in adapter.vector_numerators(i):
            vector[2+axis,2+i]=value
    inverse=np.linalg.inv(vector)
    root_actions=[]
    for root in range(4):
        E=np.zeros((11,11),dtype=complex)
        for i in range(9):
            moved=spin.vector_raise(i,root)
            if moved is not None:E[2+moved[0],2+i]=moved[1]
        V=vector@E@inverse
        S=sum((V[2+i,2+j]/2*h[i]@h[j]
               for i in range(9) for j in range(i+1,9)),
              np.zeros((32,32),dtype=complex))
        root_actions.append((V,-S.T))
    blocks={}
    for label,item in abstract['blocks'].items():
        raw=[];projected=[];trace_support=[];root_residuals=[]
        for seed in item['basis']:
            u=np.zeros((11,32),dtype=complex)
            for ext,half,index,coefficient in seed:
                b,phase_pair=spinor[half][index]
                phase_value=complex(*phase_pair)
                dual=c[:,b]*phase_value
                for a in range(11):
                    if vector[a,ext]:u[a]+=coefficient*vector[a,ext]*dual
            raw.append(u)
            trace=sum((metric[a]*dual_gamma[a]@u[a] for a in range(11)),
                      np.zeros(32,dtype=complex))
            v=np.array([11*u[a]-dual_gamma[a]@trace for a in range(11)])
            projected.append(v)
            trace_support.append(int(np.count_nonzero(trace)))
            if np.any(sum((metric[a]*dual_gamma[a]@v[a] for a in range(11)),
                          np.zeros(32,dtype=complex))):
                raise AssertionError('projected gamma trace')
            checks=[]
            for V,dualS in root_actions:
                residual=V@v+np.array([dualS@v[a] for a in range(11)])
                checks.append(int(np.count_nonzero(residual)))
            root_residuals.append(checks)
        if any(any(row) for row in root_residuals):
            raise AssertionError(('physical highest root residual',label,root_residuals))
        expected=4 if label=='16' else 2
        ranks={str(prime):rank(projected,prime) for prime in (65521,65537)}
        if any(value!=expected for value in ranks.values()):
            raise AssertionError(('projected rank',label,ranks,expected))
        chosen=[]
        for index,column in enumerate(projected):
            if rank([projected[i] for i in chosen]+[column])>len(chosen):
                chosen.append(index)
        if len(chosen)!=expected:raise AssertionError('selected W320 basis')
        basis=[]
        for column in projected:
            basis.append([[a,alpha,*image.gaussian(column[a,alpha])]
                          for a in range(11) for alpha in range(32)
                          if column[a,alpha]])
        mutation=None
        first=projected[0]
        for a in range(11):
            for alpha in range(32):
                changed=first.copy();changed[a,alpha]+=1
                V,dualS=root_actions[0]
                residual=V@changed+np.array([dualS@changed[x] for x in range(11)])
                count=int(np.count_nonzero(residual))
                if count:
                    mutation=[a,alpha,count]
                    break
            if mutation is not None:break
        if mutation is None:raise AssertionError('highest mutation inactive')
        blocks[label]={'ambient_highest_multiplicity':len(raw),
                       'projected_highest_ranks':ranks,
                       'selected_independent_seed_indices':chosen,
                       'projected_basis_sparse':basis,
                       'trace_nonzero_entries_by_ambient_seed':trace_support,
                       'four_root_projected_residuals':root_residuals,
                       'projected_supports':[int(np.count_nonzero(v)) for v in projected],
                       'single_entry_root0_mutation':mutation}
    report={'schema':'direct-splitting-fourform330-theta9-w320-physical-highest-v1',
            'passed':True,'blocks':blocks,
            'bindings':{str(p.relative_to(ROOT)):sha(p) for p in (SOURCE,PHASE,cd.GAMMA,cd.SCREEN)},
            'boundary':'Physical W320 highest-rank and four-root checks only. A nondegenerate pairing with all theta-nine 16/128 highest copies and complete 372-row target basis remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'ranks':{k:v['projected_highest_ranks'] for k,v in blocks.items()}}))


if __name__=='__main__':main()
