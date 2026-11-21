#!/usr/bin/env python3
"""Exact B5 Hom inventory for smallest same-grade fermion extension candidates."""
from __future__ import annotations
import hashlib,json
from collections import Counter
from pathlib import Path
import count_p04_invariant_channels as c
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion_rep_inventory.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    E=[c.exterior(k) for k in range(6)];V=E[1];S2=sum(E,Counter())
    W32=S2
    W320=c.convolve(V,S2);W320.subtract(S2)
    W1408=c.convolve(E[2],S2);W1408.subtract(c.convolve(V,S2))
    reps=[('S32','00001',32,W32),('gamma_traceless_vector_spinor320','10001',320,W320),
          ('gamma_traceless_twoform_spinor1408','01001',1408,W1408)]
    A={'scalar1':E[0],'form11':E[1],'form55':E[2],'form165':E[3]}
    for k in range(1,4):
      h=c.convolve(V,E[k]);h.subtract(E[k-1]);h.subtract(E[k+1]);A[f'hook{k}']=h
    rows=[]
    for name,h in A.items():
      row={'target':name,'dimension':sum(h.values()),'constant_Hom':{},'momentum_linear_Hom':{}}
      for wname,label,dim,sw in reps:
        row['constant_Hom'][wname]=c.invariant_dimension(c.convolve(h,sw))
        row['momentum_linear_Hom'][wname]=c.invariant_dimension(c.convolve(h,c.convolve(sw,V)))
      rows.append(row)
    assert [(x['target'],x['constant_Hom']['S32'],x['constant_Hom']['gamma_traceless_vector_spinor320'],x['constant_Hom']['gamma_traceless_twoform_spinor1408']) for x in rows]==[
      ('scalar1',1,0,0),('form11',1,1,0),('form55',1,1,1),('form165',1,1,1),
      ('hook1',0,1,0),('hook2',0,1,1),('hook3',0,1,1)]
    oldB=['scalar1','hook1','form165']
    candidate={'representation':'320 + 1408','dimension':1728,
               'A_to_A_rank_gap_from_previous_gate':1715,'dimension_slack':13,
               'old_boson_irrep_channels':oldB,
               'constant_coupling_to_scalar_old_metric':False,
               'constant_coupling_to_nontrace_metric_and_threeform':True,
               'constant_coupling_to_A_hooks_1_2_3':True,
               'momentum_linear_coupling_to_A_scalar':True,
               'claim':'Representation and dimension screen only; not a map, rank or closure witness'}
    receipt={'passed':True,'group':'complexified Spin(11), B5',
             'identity':'S tensor S = sum Lambda^k V (k=0..5); W320=V tensor S - S; W1408=Lambda2 V tensor S - V tensor S',
             'fermion_representations':[{'name':n,'highest_weight':l,'dimension':d} for n,l,d,w in reps],
             'rows':rows,'same_grade_degree_contract':{'old_boson_to_W':1,'W_to_old_boson':0,
                                                       'A_to_W':1,'W_to_A':0},
             'candidate':candidate,
             'scope':'Exact Hom multiplicities and dimensions. Nonzero channels do not imply sufficient simultaneous Clebsch ranks, gauge compatibility, or full Q closure.',
             'source_sha256':sha(ROOT/'scripts/offshell11/count_p04_invariant_channels.py')}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print([(r['target'],r['constant_Hom']) for r in rows])
if __name__=='__main__':main()
