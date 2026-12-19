#!/usr/bin/env python3
"""Independent exact three-Clebsch metric gauge minor and scope audit."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p04_aux330_composition_screen import ETA, gamma_data
from p04_aux330_variance_canary import spin_action, vector_action

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
TARGET=BASE/'new_fermion320_metric_gauge_minor.json'
CLEBSCH=BASE/'new_fermion320_six_clebsch.json'
INVENTORY=BASE/'new_fermion_rep_independent_audit.json'
OUT=BASE/'new_fermion320_metric_gauge_independent_audit.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    saved=json.loads(TARGET.read_text());assert saved['passed']
    clebsch=json.loads(CLEBSCH.read_text());assert clebsch['passed']
    inv=json.loads(INVENTORY.read_text());assert inv['passed']
    assert inv['Hom_rows']['form11']['constant_Hom']['gamma_traceless_vector_spinor320']==1
    assert inv['Hom_rows']['form11']['constant_Hom']['gamma_traceless_twoform_spinor1408']==0
    assert inv['Hom_rows']['scalar1']['momentum_linear_Hom']['gamma_traceless_vector_spinor320']==1
    assert inv['Hom_rows']['hook1']['momentum_linear_Hom']['gamma_traceless_vector_spinor320']==2
    G,C=gamma_data()
    def act_word(indices,spin):
        t,z=spin,1
        for index in reversed(indices):
            t,a=G[index][t];z*=a
        return t,z
    def metric_source(axes):
        a,b=axes
        return {(a,b):1} if a==b else {(a,b):1,(b,a):1}
    def raw_map(h,p,eps,map_index):
        out={}
        def put(u,t,value):out[u,t]=out.get((u,t),0)+value
        if map_index==0:
            for (u,a),value in h.items():
                if a==p:put(u,eps,ETA[a]*value)
        elif map_index==1:
            put(p,eps,sum(ETA[a]*value for (a,b),value in h.items() if a==b))
        else:
            for (u,a),value in h.items():
                t,z=act_word((a,p),eps);put(u,t,value*z)
        return {key:value for key,value in out.items() if value}
    def projected(axes,map_index):
        h=metric_source(axes)
        psi=[[0]*32 for _ in range(11)]
        for (u,t),value in raw_map(h,0,0,map_index).items():psi[u][t]+=value
        trace=[0]*32
        for u in range(11):
            for s,value in enumerate(psi[u]):
                t,z=G[u][s];trace[t]+=value*z
        out=[[11*psi[u][s] for s in range(32)] for u in range(11)]
        for u in range(11):
            for s,value in enumerate(trace):
                t,z=G[u][s]
                out[u][t]-=ETA[u]*z*value
        assert all(sum(G[u][s][1]*out[u][s] for u in range(11)
                       for s in range(32) if G[u][s][0]==t)==0 for t in range(32))
        return out
    probes=[((0,0),1,17,0),((0,1),1,17,0),((0,1),2,14,31)]
    rows=[]
    for axes,u,beta,spin in probes:
        charge_t,charge_sign=C[spin]
        assert charge_t==beta
        rows.append([ETA[u]*charge_sign*projected(axes,k)[u][spin]
                     for k in range(3)])
    assert rows==[[-1,-1,-1],[10,0,11],[-1,0,0]]==saved['exact_gauge_minor']
    a,b,c=rows
    determinant=(a[0]*(b[1]*c[2]-b[2]*c[1])
                 -a[1]*(b[0]*c[2]-b[2]*c[0])
                 +a[2]*(b[0]*c[1]-b[1]*c[0]))
    assert determinant==saved['exact_determinant']==11
    # One independent mixed-boost covariance canary for the Clifford map.
    h=metric_source((1,9));p=1;eps=29;root=(0,1)
    raw=raw_map(h,p,eps,2)
    lhs={}
    def accumulate(out,key,value):out[key]=out.get(key,0)+value
    for (u,s),value in raw.items():
        for t,z in vector_action(*root,u,False):accumulate(lhs,(t,s),value*z)
        t,z=spin_action(G,*root,s);accumulate(lhs,(u,t),value*z)
    rhs={}
    for (a,b),value in h.items():
        for ta,z in vector_action(*root,a,False):
            for key,x in raw_map({(ta,b):value*z},p,eps,2).items():accumulate(rhs,key,x)
        for tb,z in vector_action(*root,b,False):
            for key,x in raw_map({(a,tb):value*z},p,eps,2).items():accumulate(rhs,key,x)
    for tp,z in vector_action(*root,p,False):
        for key,x in raw_map(h,tp,eps,2).items():accumulate(rhs,key,z*x)
    te,z=spin_action(G,*root,eps)
    for key,x in raw_map(h,p,te,2).items():accumulate(rhs,key,z*x)
    assert {k:v for k,v in lhs.items() if v}=={k:v for k,v in rhs.items() if v}
    # For every beta and gauge spinor, Kpsi(e0) has only vector u=0.
    # Hence the form11-X0 transverse u=1,2 coordinates vanish in joint K_A.
    for beta in range(32):
        for epsilon in range(32):
            gauge=[[int(v==0 and s==epsilon) for s in range(32)]
                   for v in range(11)]
            for u in (1,2):
                assert ETA[u]*sum(sign*gauge[u][s]
                                  for s,(target,sign) in enumerate(C)
                                  if target==beta)==0
    assert saved['frozen_nongauge_cross_witness']['old_cross_coefficient']=='-1'
    receipt={'schema':'p04-new-fermion320-metric-gauge-independent-audit-v1',
             'passed':True,'metric_Hom_dimension':3,
             'constant_W320_to_form11_Hom':1,
             'constant_W1408_to_form11_Hom':0,
             'three_projected_gauge_rows':rows,'exact_determinant':determinant,
             'mixed_boost_metric_gamma_map_canary':'J01 covariance on h_(1,9), p=e1, epsilon29, recomputed from separate tensor and spin actions',
             'deduction':'For one W320 copy and fixed minimal K_A, the unique nonzero W320-to-form11 return coefficient requires every metric-to-W320 Clebsch coefficient to vanish. Then the frozen nongauge form11-X0 transverse -1 cannot be canceled. W1408 has no constant return channel.',
             'scope':'Bounded degree(1,0) metric source and fixed minimal auxiliary gauge/frozen old laws; not arbitrary auxiliary representations, higher degrees, enlarged gauge graphs, or full closure.',
             'input_sha256':{str(path.relative_to(ROOT)):sha(path)
                              for path in (TARGET,CLEBSCH,INVENTORY)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
