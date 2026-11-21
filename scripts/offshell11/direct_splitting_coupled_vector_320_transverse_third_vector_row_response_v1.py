#!/usr/bin/env python3
"""Exact response of a vector9 theta8 family on a mixed old-only row separator."""
import argparse, gzip, hashlib, itertools, json, sys
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_third_old_theta8_k2k3_selected_batch_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def pair(value):
    return old.gaussian(value)

def mul(x,y):
    return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('power',type=int,choices=(1,2))
    parser.add_argument('grade',type=int,choices=(1,3,5))
    args=parser.parse_args()
    power,k=args.power,args.grade
    assert power==1 or k in (3,5)
    low=8-k if k==5 else k
    receipt_path=BASE/f'coupled_vector_320_theta8_vector_descent_k{low}_v1.json'
    relation_path=BASE/f'coupled_vector_320_transverse_third_s{power}_exact_row_obstruction_v1.json'
    char_path=BASE/'coupled_vector_320_theta8_character_v1.json'
    out=BASE/f'coupled_vector_320_transverse_third_s{power}_vector_k{k}_row_response_v1.json'
    assert not out.exists()
    receipt=json.loads(receipt_path.read_text())
    relation=json.loads(relation_path.read_text())
    character=json.loads(char_path.read_text())
    assert all(item['passed'] for item in (receipt,relation,character))
    assert receipt['copies']==character['theta8_by_radical_degree'][k]['vector9_copies']
    payload_path=ROOT/receipt['payload']
    assert sha(payload_path)==receipt['payload_sha256']
    with gzip.open(payload_path,'rt') as handle:
        payload=json.load(handle)['rows']
    target={}
    for item in relation['primitive_integer_row_relation_terms']:
        a,alpha,mask,component=item['target']
        target.setdefault((a,alpha,mask),[]).append((component,item['coefficient']))
    target_masks={mask for _,_,mask in target}
    allowed={mask|(1<<beta) for mask in target_masks
             for beta in range(32) if not(mask>>beta&1)
             and ((mask|(1<<beta))&65535).bit_count()==k}
    phase=json.loads((ROOT/'docs/11d-offshell-work/P06/'
                      'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                      'abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame()
    spinor=old.spinor_maps(g,c,phase,cd.charge_dual())
    gamma=[g[1]+g[6],g[1]-g[6]]+h
    metric=[1,-1]+[1]*9
    dual=[c@x@(-c) for x in gamma]
    actions={}
    for ext in range(2,11):
        raw=[np.zeros((32,32),dtype=complex) for _ in range(11)]
        raw[ext]=c.astype(complex)
        projected,_=jet.project(raw,dual,metric)
        actions[ext]=[[(a,alpha,pair(projected[a][alpha,beta]))
                       for a in range(11) for alpha in range(32)
                       if projected[a][alpha,beta]]
                      for beta in range(32)]
    exts=[(i,) for i in range(9)]
    transformed={ext:{2+axis:coefficient
                      for axis,coefficient in adapter.vector_numerators(ext[0])}
                 for ext in exts}
    results=[]
    for copy in range(receipt['copies']):
        rows=[[[active,radical,numerator,denominator]
               for radical,active,numerator,denominator in row[copy]]
              for row in payload] if k==5 else [row[copy] for row in payload]
        abstract=[item for row in rows for item in row]
        max_num=max(abs(item[2]) for item in abstract)
        max_den=max(item[3] for item in abstract)
        max_form=max(abs(pair(value)[0])+abs(pair(value)[1])
                     for ext in exts for value in transformed[ext].values())
        max_form_terms=max(len(x) for x in transformed.values())
        assembly_bound=len(abstract)*max_num*max_form*max_form_terms
        assert assembly_bound<2**53
        source=filtered.filtered_source(rows,exts,transformed,spinor,allowed)
        response=0
        hits=0
        for (ext,mask),value in source.items():
            remaining=mask
            while remaining:
                bit=remaining&-remaining
                beta=bit.bit_length()-1
                remaining^=bit
                lower=mask^bit
                if lower not in target_masks:continue
                orientation=-1 if (mask&(bit-1)).bit_count()&1 else 1
                source_pair=pair(value)
                for a,alpha,action in actions[ext][beta]:
                    item=target.get((a,alpha,lower))
                    if item is None:continue
                    image=mul(source_pair,action)
                    for component,weight in item:
                        response+=weight*orientation*image[component]
                        hits+=1
        results.append({'copy':copy,'filtered_physical_source_support':len(source),
                        'source_assembly_L1_bound':assembly_bound,
                        'maximum_abstract_denominator':max_den,
                        'exact_row_response':response,
                        'contributing_action_hits':hits})
        print('copy',copy,'source',len(source),'hits',hits,'response',response,flush=True)
    report={
        'schema':f'direct-splitting-coupled-vector-320-transverse-third-s{power}-vector-k{k}-row-response-v1',
        'passed':True,'source_radical_degree':k,
        'factor_swap_from_grade_three':k==5,
        'channels':results,
        'any_nonzero_response':any(item['exact_row_response'] for item in results),
        'bindings':{str(p.relative_to(ROOT)):sha(p)
                    for p in (receipt_path,payload_path,relation_path,char_path,
                              Path(adapter.__file__),Path(jet.__file__),Path(__file__))},
        'boundary':'Exact response to one old-only obstruction covector. A nonzero response removes that separator but does not prove a full vector correction or coupled-parent lift. Zero leaves other vector grades untested.'
    }
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'any_nonzero':report['any_nonzero_response']}))

if __name__=='__main__':
    main()
