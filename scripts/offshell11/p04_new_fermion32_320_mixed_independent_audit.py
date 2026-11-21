#!/usr/bin/env python3
"""Independent all-cell W32 plus W320 transverse gauge and cross-row replay."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p04_aux330_composition_screen import ETA, gamma_data
from p04_aux330_variance_canary import spin_action, vector_action

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_p04_aux_mixed_h3_20261031'
TARGET=BASE/'new_fermion32_320_mixed_gauge.json'
INVENTORY=BASE/'new_fermion_rep_independent_audit.json'
OUT=BASE/'new_fermion32_320_mixed_independent_audit.json'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def det3(a):
    return (a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])
            -a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])
            +a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]))

def insert_mod(basis,row,prime):
    reduced=[value%prime for value in row]
    for pivot,known in sorted(basis.items()):
        factor=reduced[pivot]
        if factor:reduced=[(x-factor*y)%prime for x,y in zip(reduced,known)]
    pivot=next((i for i,value in enumerate(reduced) if value),None)
    if pivot is None:return False
    inverse=pow(reduced[pivot],-1,prime)
    new=[(x*inverse)%prime for x in reduced]
    for old_pivot,known in basis.items():
        factor=known[pivot]
        if factor:basis[old_pivot]=[(x-factor*y)%prime for x,y in zip(known,new)]
    basis[pivot]=new
    return True

def main():
    saved=json.loads(TARGET.read_text());assert saved['passed']
    inv=json.loads(INVENTORY.read_text());assert inv['passed']
    assert inv['Hom_rows']['scalar1']['momentum_linear_Hom']['S32']==1
    assert inv['Hom_rows']['hook1']['momentum_linear_Hom']['S32']==1
    assert inv['Hom_rows']['form11']['constant_Hom']['S32']==1
    G,C=gamma_data()
    def spinor_map(k,h,p,eps):
        out={}
        def put(t,value):out[t]=out.get(t,0)+value
        if k==0:
            factor=sum(ETA[u]*value for (u,v),value in h.items() if u==v)
            t,z=G[p][eps];put(t,factor*z)
        else:
            for (u,v),value in h.items():
                if v==p:
                    t,z=G[u][eps];put(t,ETA[v]*value*z)
        return {t:v for t,v in out.items() if v}
    # Independent Lie covariance canary on both complete W32 metric maps.
    covariance_checks=0
    h={(1,1):1};p=1;eps=29
    for a in range(11):
        for b in range(a+1,11):
            for k in range(2):
                lhs={}
                for s,value in spinor_map(k,h,p,eps).items():
                    t,z=spin_action(G,a,b,s)
                    lhs[t]=lhs.get(t,0)+value*z
                rhs={}
                def accumulate(src,factor=1):
                    for t,value in src.items():rhs[t]=rhs.get(t,0)+factor*value
                for u,v in h:
                    for tu,z in vector_action(a,b,u,False):
                        accumulate(spinor_map(k,{(tu,v):h[u,v]*z},p,eps))
                    for tv,z in vector_action(a,b,v,False):
                        accumulate(spinor_map(k,{(u,tv):h[u,v]*z},p,eps))
                for tp,z in vector_action(a,b,p,False):
                    accumulate(spinor_map(k,h,tp,eps),z)
                te,z=spin_action(G,a,b,eps)
                accumulate(spinor_map(k,h,p,te),z)
                assert {t:v for t,v in lhs.items() if v}=={t:v for t,v in rhs.items() if v}
                covariance_checks+=1
    assert covariance_checks==110
    def word(indices,spin):
        state,coefficient=spin,1
        for index in reversed(indices):
            state,value=G[index][state];coefficient*=value
        return state,coefficient
    def cg(a,spin):
        state,value=G[a][spin]
        target,z=C[state]
        return target,value*z
    def source(axes,alpha):
        a,b=axes
        h={(a,b):1} if a==b else {(a,b):1,(b,a):1}
        raw=[]
        for k in range(3):
            psi=[[0]*32 for _ in range(11)]
            if k==0:
                for (u,v),value in h.items():
                    if v==0:psi[u][alpha]+=ETA[v]*value
            elif k==1:
                psi[0][alpha]+=sum(ETA[u]*value for (u,v),value in h.items() if u==v)
            else:
                for (u,v),value in h.items():
                    t,z=word((v,0),alpha);psi[u][t]+=value*z
            trace=[0]*32
            for u in range(11):
                for s,value in enumerate(psi[u]):
                    t,z=G[u][s];trace[t]+=value*z
            out=[[11*psi[u][s] for s in range(32)] for u in range(11)]
            for u in range(11):
                for s,value in enumerate(trace):
                    t,z=G[u][s];out[u][t]-=ETA[u]*z*value
            raw.append(out)
        spinors=[[0]*32 for _ in range(2)]
        traceh=sum(ETA[u]*value for (u,v),value in h.items() if u==v)
        t,z=G[0][alpha];spinors[0][t]+=traceh*z
        for (u,v),value in h.items():
            if v==0:
                t,z=G[u][alpha];spinors[1][t]+=ETA[v]*value*z
        return raw,spinors
    # Build inverse charge dictionaries independently of producer.
    c_inverse={beta:(spin,z) for spin,(beta,z) in enumerate(C)}
    cg_inverse=[]
    for u in range(11):
        d={beta:(spin,z) for spin in range(32) for beta,z in [cg(u,spin)]}
        assert len(d)==32
        cg_inverse.append(d)
    coeff=(Fraction(1,2),Fraction(1,2),Fraction(-1,2),
           Fraction(0),Fraction(1,22))
    assert [str(x) for x in coeff]==saved['coefficient_vector']
    pivot_probe={(tuple(p[0]),p[1],p[2],p[3]):p[4]
                 for p in saved['joint_gauge_pivots']}
    pivot_rows=[]
    modular_bases={65521:{},65519:{}}
    transverse=longitudinal=cells=0
    first_long=None
    for v in range(11):
        axes=(0,v)
        for alpha in range(32):
            projected,spinors=source(axes,alpha)
            for u in range(11):
                for beta in range(32):
                    spin,sign=c_inverse[beta]
                    row=[ETA[u]*sign*item[u][spin] for item in projected]
                    spin2,sign2=cg_inverse[u][beta]
                    row.extend(11*sign2*item[spin2] for item in spinors)
                    residual=sum(a*b for a,b in zip(coeff,row))
                    cells+=1
                    if u:
                        transverse+=bool(residual)
                        for prime,basis in modular_bases.items():insert_mod(basis,row,prime)
                    elif residual:
                        longitudinal+=1
                        if first_long is None:first_long=(axes,alpha,beta,str(residual))
                    key=(axes,alpha,u,beta)
                    if key in pivot_probe:
                        assert row==pivot_probe[key]
                        pivot_rows.append(row)
    assert cells==123904 and transverse==0 and longitudinal==352
    assert {p:len(b) for p,b in modular_bases.items()}=={65521:3,65519:3}
    assert first_long==((0,0),0,17,'-11/2')
    assert pivot_rows==saved['joint_gauge_rows']
    assert det3([row[:3] for row in pivot_rows])==11
    cross_projected,cross_spinors=source((1,10),0)
    spin,sign=c_inverse[0];spin2,sign2=cg_inverse[1][0]
    cross=[ETA[1]*sign*item[1][spin] for item in cross_projected]
    cross.extend(11*sign2*item[spin2] for item in cross_spinors)
    assert cross==saved['frozen_cross_row']==[0,0,-11,0,0]
    assert sum(a*b for a,b in zip(coeff,cross))==Fraction(11,2)
    assert saved['new_cross_one_order_coefficient']=='1/2'
    assert saved['new_cross_two_order_coefficient']=='1'
    assert all(insert_mod(basis,cross,prime) and len(basis)==4
               for prime,basis in modular_bases.items())
    receipt={'schema':'p04-new-fermion32-320-mixed-independent-audit-v1',
             'passed':True,'exact_cells':cells,'transverse_cells':112640,
             'transverse_nonzero':transverse,'longitudinal_nonzero':longitudinal,
             'first_longitudinal':first_long,
             'pivot_rows':pivot_rows,'pivot_first_three_minor':11,
             'transverse_modular_ranks':{'65521':3,'65519':3},
             'augmented_cross_modular_ranks':{'65521':4,'65519':4},
             'cross_row':cross,'new_cross_one_order_coefficient':'1/2',
             'new_cross_two_order_coefficient':'1',
             'W32_Hom_dimensions':{'scalar_momentum_linear':1,'traceless_metric_momentum_linear':1,'form11_return_constant':1},
             'independent_W32_Lie_covariance_checks':covariance_checks,
             'scope':'Necessary transverse form11-X0 gauge test and one cross cell only. Full joint K_A membership, other A blocks, old boson return, W gauge, A-to-A rank and Q closure remain open.',
             'input_sha256':{str(path.relative_to(ROOT)):sha(path) for path in (TARGET,INVENTORY)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
