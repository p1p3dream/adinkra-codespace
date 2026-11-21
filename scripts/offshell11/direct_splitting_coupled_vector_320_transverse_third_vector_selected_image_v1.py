#!/usr/bin/env python3
"""Exact selected vector9 theta8 image for a mixed third-order defect."""
import argparse, gzip, hashlib, json, itertools, sys
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_third_old_theta8_k2k3_selected_batch_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta8_selected_image as screen
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def norm(value):
    re,im=old.gaussian(value)
    return abs(re)+abs(im)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('power',type=int,choices=(1,2))
    parser.add_argument('grade',type=int,choices=(3,5))
    args=parser.parse_args()
    power,k=args.power,args.grade
    low=8-k if k==5 else k
    receipt_path=BASE/f'coupled_vector_320_theta8_vector_descent_k{low}_v1.json'
    defect_path=BASE/f'coupled_vector_320_transverse_third_s{power}_defect_sparse_v1.json.gz'
    response_path=BASE/f'coupled_vector_320_transverse_third_s{power}_vector_k{k}_row_response_v1.json'
    out=BASE/f'coupled_vector_320_transverse_third_s{power}_vector_k{k}_selected_image_v1.json'
    binary=BASE/f'coupled_vector_320_transverse_third_s{power}_vector_k{k}_selected_image_v1.json.gz'
    assert not out.exists() and not binary.exists()
    receipt=json.loads(receipt_path.read_text())
    response=json.loads(response_path.read_text())
    assert receipt['passed'] and response['passed'] and response['any_nonzero_response']
    payload_path=ROOT/receipt['payload']
    assert sha(payload_path)==receipt['payload_sha256']
    with gzip.open(payload_path,'rt') as handle:
        rows=json.load(handle)['rows']
    with gzip.open(defect_path,'rt') as handle:
        defect=json.load(handle)['rows']
    keys={(a,alpha,mask) for a,alpha,mask,_,_ in defect}
    assert len(keys)==(98858 if power==1 else 98128)
    masks={mask for _,_,mask in keys}
    allowed={mask|(1<<beta) for mask in masks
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
        actions[ext]=[[(a,alpha,complex(projected[a][alpha,beta]))
                       for a in range(11) for alpha in range(32)
                       if projected[a][alpha,beta]]
                      for beta in range(32)]
    max_action=max(norm(z) for ext in actions.values() for beta in ext
                   for _,_,z in beta)
    exts=[(i,) for i in range(9)]
    transformed={ext:{2+axis:coefficient
                      for axis,coefficient in adapter.vector_numerators(ext[0])}
                 for ext in exts}
    max_form=max(norm(value) for ext in exts for value in transformed[ext].values())
    max_form_terms=max(len(x) for x in transformed.values())
    columns=[]
    stats=[]
    for copy in range(receipt['copies']):
        abstract=([[[active,radical,numerator,denominator]
                    for radical,active,numerator,denominator in row[copy]]
                   for row in rows] if k==5 else [row[copy] for row in rows])
        flat=[item for row in abstract for item in row]
        assembly_bound=len(flat)*max(abs(item[2]) for item in flat)*max_form*max_form_terms
        assert assembly_bound<2**53
        source=filtered.filtered_source(abstract,exts,transformed,spinor,allowed)
        source_l1=sum(norm(value) for value in source.values())
        target_bound=source_l1*max_action
        assert target_bound<2**53
        image=screen.image(source,actions,keys,masks)
        columns.append({'grade':k,'type':'vector9','copy':copy,
                        'rows':[[a,alpha,mask,re,im]
                                for (a,alpha,mask),(re,im) in sorted(image.items())]})
        stats.append({'copy':copy,'filtered_source_support':len(source),
                      'selected_image_support':len(image),
                      'source_assembly_L1_bound':assembly_bound,
                      'target_intermediate_L1_bound':target_bound})
        print('copy',copy,'source',len(source),'image',len(image),flush=True)
    encoded=json.dumps({'schema':'coupled-vector-320-transverse-third-vector-selected-image-payload-v1',
                        'columns':columns},separators=(',',':')).encode()
    with binary.open('wb') as raw:
        with gzip.GzipFile(filename='',mode='wb',fileobj=raw,
                           mtime=0,compresslevel=6) as gz:
            gz.write(encoded)
    report={
        'schema':f'direct-splitting-coupled-vector-320-transverse-third-s{power}-vector-k{k}-selected-image-v1',
        'passed':True,'source_grade':k,'columns':len(columns),
        'selected_target_keys':len(keys),'stats':stats,
        'payload':str(binary.relative_to(ROOT)),'payload_sha256':sha(binary),
        'bindings':{str(p.relative_to(ROOT)):sha(p)
                    for p in (receipt_path,payload_path,defect_path,response_path,
                              Path(jet.__file__),Path(adapter.__file__),Path(__file__))},
        'boundary':'Exact-representable selected vector9 theta8 image. Full coupled correction solve, off-support spill and physical quotient remain separate.'
    }
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'payload_bytes':binary.stat().st_size}))

if __name__=='__main__':
    main()
