#!/usr/bin/env python3
"""Append only the constant count-five r0 block to the exact 104-row carry."""
from argparse import ArgumentParser
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
import gzip
import json
import resource
import subprocess

import p05_full32_cartan_85_joint_constant_r2 as A

K,V,LC,P,E,S,C,W,L,J,M,B,cl=A.K,A.V,A.LC,A.P,A.E,A.S,A.C,A.W,A.L,A.J,A.M,A.B,A.cl
CARRY='eef0df1b610870dfb5165eac35bb69f9e9f85655dd3ccbced5fb7a4c6e9f885c'


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    tm=monotonic()
    old=E.hash_check('p05_full32_cartan_85_joint_constant_r1-20261204.json',CARRY)
    assert len(old['rows'])==104 and old['linear_comparison']['rank']==old['linear_comparison']['augmented_rank']==82
    assert len(old['linear_comparison']['homogeneous_kernel_sparse'])==43
    prev=E.hash_check('p05_full32_cartan_85_joint_constant_r2_from_fixed_bank-20261204.json',old['original_receipt'])
    o=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',prev['original_receipt'])
    low=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',o['original_receipt'])
    bank5=LC.bank(E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',low['original_receipt']))
    def load(file,h,n):
        p=P/file
        assert K.sha(p)==h
        x=[{(r,u,tuple(m)):F(c) for (r,u,m),c in v} for v in json.loads(gzip.decompress(p.read_bytes()))['columns']]
        assert len(x)==n
        return x
    c0=old['source_basis_checkpoints']['count7_r0']
    c1=prev['source_basis_checkpoints']['count7_r1']
    assert c1['sha256']==old['saved_count7_r1'] and A.N7R2==old['saved_count7_r2']
    bank70=load(c0['file'],c0['sha256'],15)
    bank71=load(c1['file'],c1['sha256'],28)
    bank72=load(A.B7R2,A.N7R2,12)
    ids=list(map(tuple,old['column_ids']))
    assert len(ids)==125
    ids5=[(5,r,i) for r,v in sorted(bank5.items()) for i in range(len(v))]
    ids7=[(7,r,i) for r,n in enumerate((15,28,12)) for i in range(n)]
    poles=[('pole',0),('pole',1)]
    zero=[k for k in ids if k not in ids5+ids7+poles]
    assert len(zero)==34
    assert zero==list(map(tuple,old['proved_zero_ids']))
    mt=A.LiveMeter()
    k0,t0=A.chart(4,5,0,mt)
    assert t0['ideal']==16
    doc=dict(schema='p05-85-constant-r0-cumulative-augmentation-v1',original_receipt=CARRY,
             rows=old['rows'].copy(),column_ids=ids,completed_blocks=old['completed_blocks'].copy(),
             gate_decided=False,target_preflight=t0,proved_zero_ids=zero,
             source_basis_checkpoints=dict(count7_r0=c0,count7_r1=c1,
                 count7_r2=dict(file=A.B7R2,sha256=A.N7R2)),
             inherited_homogeneous_dimension=43,source_banks_rebuilt=False,
             linear_comparison=old['linear_comparison'])
    K.commit(a.out,doc)
    try:
        with TemporaryDirectory(prefix='p05-85-r0-') as td:
            exe=str(Path(td)/'kernel')
            subprocess.run(['c++','-O3','-std=c++17',str(Path(__file__).with_name(
                'p05_cartan_sparse_mod_kernel.cpp')),'-o',exe],check=True)
            mt.part='constant_r0_target_basis'
            def ck(bb):
                doc['target_preflight']=bb
                doc['cost_by_stage']=dict(mt.buckets)
                K.commit(a.out,doc)
            target,t0=A.global_ideal(4,5,0,k0,t0,exe,mt,ck)
        assert len(target)==16
        piv=M.Echelon()
        sites=[]
        for k,v in B.matrix(target).items():
            if piv.insert(v,len(sites)) is None:
                sites.append(k)
            if len(sites)==len(target):
                break
        assert len(sites)==16
        doc['target_evaluation_sites']=sites
        doc['target_basis_meta']=t0
        doc['target_evaluation_matrix']=[[str(z.get(k,0)) for z in target] for k in sites]
        K.commit(a.out,doc)
        mt.part='constant_r0_contractions'
        po=E.hash_check('p05_full32_cartan_85_joint_poles-20261204.json',K.POLE)
        wb,wbind=C.stored_wave()
        doc['actual_physical_binding']=wbind
        doc['pole_basis_receipt']=K.POLE
        _,pp,_=J.poles()
        tail=[L.lin(v,pp) for v in po['exact_negative_parameter_kernel']]
        b5=[v for r,bb in sorted(bank5.items()) for v in bb]
        b7=bank70+bank71+bank72
        co=b5+tail+[wb]
        f=M.Coefficients()
        cw,nodes,orb=W.orbit(f)
        hh0=K.actual_h_functionals(f,cw,orb)
        R=A.CheckedReader(nodes,co,mt)
        d1v=list(map(W.normal,co))
        op=V.compiler(mt)
        for r,u,m in sites:
            assert (r,len(m))==(0,11)
            mt.stage=('constant r0 target row',len(doc['rows']))
            Y0,Y1=op(u,m,r)
            F0=V.pre_d(Y0,0)
            F1=V.pre_d(Y1,0)
            F2=V.pre_d(Y1,1)
            H0,H1,H2=[[F(0)]*37 for _ in range(3)]
            for layer,q in ((F0,H0),(F1,H1),(F2,H2)):
                for (r0,u0,m0),c in layer.items():
                    ww=tuple(x-y for x,y in zip(cl.sum_weight(m0),L.weights[u0]))
                    for j,v in enumerate(R.ev(hh0.get((r0-2,ww),{}),u0,m0,r0-2)):
                        q[j]+=c*v
            def read(t,j):
                return sum(c*d1v[j].get((r,u,C.mask_word(m)),0) for (r,u,m),c in t.items())
            a0={}
            for j,k in enumerate(ids5):
                a0[k]=sum(v*b5[j].get(q,0) for q,v in F0.items())+read(Y1,j)-H1[j]
            z7={k:v for k,v in F1.items() if k[0]+16-len(k[2])==7}
            mt.inc(len(z7)*len(b7))
            for k,v in zip(ids7,b7):
                a0[k]=sum(c*v.get(q,0) for q,c in z7.items())
            for j in range(2):
                q=34+j
                a0[('pole',j)]=H0[q]-read(Y0,q)+H2[q]
            assert len(a0)==91
            y=read(Y0,36)-H0[36]-H2[36]
            doc['rows'].append(dict(target_coordinate=(5,r,u,m),
                nonzero_left=[(k,str(a0[k])) for k in ids if a0.get(k)],
                absent_by_proved_degree=zero,evaluated_left_columns=91,target=str(y)))
            mat=[]
            for row in doc['rows']:
                z={tuple(k):x for k,x in row['nonzero_left']}
                mat.append([z.get(i,'0') for i in ids]+[row['target']])
            x=K.kernel_ids(mat,ids)
            doc.update(linear_comparison=x,cost_by_stage=dict(mt.buckets))
            if x['rank']<x['augmented_rank']:
                left={i:{j:F(v[i]) for j,v in enumerate(mat) if F(v[i])} for i in range(125)}
                _,ker=cl.exact_kernel(left,len(mat))
                u0=next(v for v in ker if sum(a*F(b[-1]) for a,b in zip(v,mat)))
                z=[sum(a*F(b[i]) for a,b in zip(u0,mat)) for i in range(126)]
                assert not any(z[:-1]) and z[-1]
                doc.update(gate_decided=True,separator=dict(coefficients=u0,target=str(z[-1]),all_125_columns_checked=True))
            K.commit(a.out,doc)
            if doc['gate_decided']:
                break
        if len(doc['rows'])==120:
            doc['completed_blocks'].append(dict(total_count=5,lambda_radical_degree=0,
                                               independent_rows=16,target_basis_meta=t0))
            doc['constant_and_negative_layers_complete']=True
            doc['positive_order_membership_not_tested']=True
    except (S.Bound,C.Stop,subprocess.TimeoutExpired) as ex:
        doc['measured_blocker']=list(ex.args)
    doc.update(elapsed=monotonic()-tm,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
               metered_total=mt.work,cost_by_stage=dict(mt.buckets),no_old_104_rows_replayed=True,
               no_metric_or_other_labels=True)
    K.commit(a.out,doc)

if __name__=='__main__':
    main()
