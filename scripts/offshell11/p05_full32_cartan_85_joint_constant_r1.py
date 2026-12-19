#!/usr/bin/env python3
"""One fixed-bank r0 source and constant r1 target continuation after 69 rows."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from math import lcm
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
import gzip
import json
import resource
import subprocess

import p05_full32_cartan_85_joint_constant_r2 as A
import p05_full32_cartan_85_fixed_n7r1 as FB

Q,K,V,LC,P,E,S,C,W,L,J,M,B,cl=A.Q,A.K,A.V,A.LC,A.P,A.E,A.S,A.C,A.W,A.L,A.J,A.M,A.B,A.cl
put,accum=M.put,M.accum
CARRY='44f5a17e7a7362589592da42fe340e17949dae7524d160580a7bb7420eac9c2c'

def source(exe,mt,doc,out):
    meta=doc['source_preflight']
    n,g,r=7,3,0
    keys,_=A.chart(g,n,r,mt)
    # For r_lambda = 0, the whole equivariant polynomial depends only on
    # the active input. Its literal projected stabilizer is therefore valid.
    rt,sk=B.stabilizer(L.gs,K.ct.OLD_POINT[2:])
    assert rt==15
    groups=B.stabilizer_actions(L.gs,sk)
    mt.part='r0_trace_first_active_stabilizer'
    mt.stage='trace-first active stabilizer row construction'
    rows=defaultdict(dict)
    for s,(rad,spin,sa,sr) in enumerate(groups):
        ee={m:B.exterior(m,rad) for m in {m for u,m in keys}}
        cc=int(6*sa)
        mt.inc(sum(len(spin[u])+len(ee[m])+bool(cc) for u,m in keys))
        for i,(u,m) in enumerate(keys):
            for v,c in spin[u].items():
                put(rows[s,v,m],i,int(c))
            for v,c in ee[m].items():
                put(rows[s,u,v],i,2*c)
            if cc:
                put(rows[s,u,m],i,cc)
    vals=sorted((r for r in rows.values() if r),key=len)
    mod=65521
    free,ms=K.modker(vals,len(keys),exe,mod)
    meta.update(active_point_tangent_rank=rt,active_point_stabilizer_dim=len(sk),
                stabilizer_dimension_modular=len(free),stabilizer_rows=len(vals),
                stabilizer_nnz=sum(map(len,vals)))
    K.commit(out,doc)
    for p in (65537,65497,65479,None):
        try:
            fixed=[]
            for x in ms:
                v={i:K.small_recon(c,mod) for i,c in x.items()}
                h=lcm(*(c.denominator for c in v.values()))
                vv={i:int(h*c) for i,c in v.items()}
                if any(sum(c*vv.get(i,0) for i,c in r.items()) for r in vals):
                    raise ValueError
                fixed.append({keys[i]:c for i,c in vv.items() if c})
            break
        except ValueError:
            if p is None:
                raise S.Bound(('r0 exact stabilizer reconstruction',len(fixed),mod))
            ff,ys=K.modker(vals,len(keys),exe,p)
            assert ff==free
            inv=pow(mod,-1,p)
            ms=[{i:x.get(i,0)+mod*((y.get(i,0)-x.get(i,0))*inv%p)
                    for i in x.keys()|y.keys()} for x,y in zip(ms,ys)]
            mod*=p
    assert len(fixed)==len(free)>=15 and sum(map(len,fixed))<FB.LIVE
    meta.update(exact_stabilizer_vectors=len(fixed),stabilizer_modulus=mod,
                dense_modular_used_only_for_exact_reconstruction=True,
                fixed_evaluation_nnz=sum(map(len,fixed)))
    q=out.with_name(out.stem+'-stabilizer.json.gz')
    doc['fixed_stabilizer_bank']=dict(file=q.name,
        sha256=K.pstore(q,[{(0,*k):v for k,v in col.items()} for col in fixed],meta))
    K.commit(out,doc)
    I=FB.index_bank(fixed,mt)
    _,ker=FB.cut(fixed,I,mt,doc,out,r=0,goal=len(fixed)-15)
    assert len(ker)==15
    # The archived coefficient model gives i_k=0 on all bidegree-zero
    # cubic ideal generators, so this whole 15-space is the needed kernel.
    f=M.Coefficients()
    for ab in f.pairs:
        for j in range(32):
            k=(*ab,j)
            if all(i>=16 for i in next(iter(f.columns[k]))):
                assert not f.contract(f.project({k:F(1)}),1)
    mt.part='r0_final_expansion'
    cols=[]
    for i,x in enumerate(ker):
        mt.stage=('r0 one kernel expansion',i)
        v={}
        for c,q in zip(x,fixed):
            if c:
                mt.inc(len(q))
                accum(v,c,q)
        assert v
        cols.append({(0,*k):q for k,q in v.items()})
    doc['source_coordinate_kernel']=ker
    meta.update(ideal=15,coefficient_kernel=15,contraction_rank=0,root_rank=len(fixed)-15)
    q=out.with_name(out.stem+'-source-r0.json.gz')
    doc['source_basis_checkpoints']['count7_r0']=dict(file=q.name,
        sha256=K.pstore(q,cols,meta),metadata=meta)
    doc['cost_by_stage']=dict(mt.buckets)
    K.commit(out,doc)
    return cols

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    tm=monotonic()
    old=E.hash_check('p05_full32_cartan_85_joint_constant_r2_from_fixed_bank-20261204.json',CARRY)
    assert len(old['rows'])==69 and old['linear_comparison']['rank']==old['linear_comparison']['augmented_rank']==54
    o=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',old['original_receipt'])
    low=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',o['original_receipt'])
    bank5=LC.bank(E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',low['original_receipt']))
    def load(file,h,n):
        p=P/file
        assert K.sha(p)==h
        x=[{(r,u,tuple(m)):F(c) for (r,u,m),c in v} for v in json.loads(gzip.decompress(p.read_bytes()))['columns']]
        assert len(x)==n
        return x
    cp=old['source_basis_checkpoints']['count7_r1']
    bank71=load(cp['file'],cp['sha256'],28)
    bank72=load(A.B7R2,A.N7R2,12)
    ids=list(map(tuple,old['column_ids']))
    assert len(ids)==125
    ids5=[(5,r,i) for r,v in sorted(bank5.items()) for i in range(len(v))]
    ids7=[(7,r,i) for r,n in enumerate((15,28,12)) for i in range(n)]
    poles=[('pole',0),('pole',1)]
    zero=[k for k in ids if k not in ids5+ids7+poles]
    assert len(zero)==34
    assert all(all((7,0,i) in set(map(tuple,r['absent_by_proved_degree'])) for i in range(15)) for r in old['rows'])
    mt=A.LiveMeter()
    _,s0=A.chart(3,7,0,mt)
    k1,t0=A.chart(4,5,1,mt)
    assert (s0['ambient'],s0['Cartan'],t0['ideal'])==(22,7,35)
    doc=dict(schema='p05-85-constant-r1-cumulative-augmentation-v1',original_receipt=CARRY,
             rows=old['rows'].copy(),column_ids=ids,completed_blocks=old['completed_blocks'].copy(),
             gate_decided=False,source_preflight=s0,target_preflight=t0,proved_zero_ids=zero,
             source_basis_checkpoints={},saved_count7_r1=cp['sha256'],saved_count7_r2=A.N7R2,
             linear_comparison=old['linear_comparison'])
    K.commit(a.out,doc)
    try:
        with TemporaryDirectory(prefix='p05-85-r1-') as td:
            exe=str(Path(td)/'kernel')
            subprocess.run(['c++','-O3','-std=c++17',str(Path(__file__).with_name(
                'p05_cartan_sparse_mod_kernel.cpp')),'-o',exe],check=True)
            bank70=source(exe,mt,doc,a.out)
            mt.part='constant_r1_target_basis'
            def ck(bb):
                doc['target_preflight']=bb
                doc['cost_by_stage']=dict(mt.buckets)
                K.commit(a.out,doc)
            target,t0=A.global_ideal(4,5,1,k1,t0,exe,mt,ck)
        assert len(target)==35
        piv=M.Echelon()
        sites=[]
        for k,v in B.matrix(target).items():
            if piv.insert(v,len(sites)) is None:
                sites.append(k)
            if len(sites)==len(target):
                break
        assert len(sites)==35
        doc['target_evaluation_sites']=sites
        doc['target_basis_meta']=t0
        K.commit(a.out,doc)
        mt.part='constant_r1_contractions'
        po=E.hash_check('p05_full32_cartan_85_joint_poles-20261204.json',K.POLE)
        wb,wbind=C.stored_wave()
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
            assert (r,len(m))==(1,12)
            mt.stage=('constant r1 target row',len(doc['rows']))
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
        if len(doc['rows'])==104:
            doc['completed_blocks'].append(dict(total_count=5,lambda_radical_degree=1,
                                               independent_rows=35,target_basis_meta=t0))
            doc['next_target']='constant count-five r_lambda=0, 16 ideal coordinates; all required banks now present'
    except (S.Bound,C.Stop,subprocess.TimeoutExpired) as ex:
        doc['measured_blocker']=list(ex.args)
    doc.update(elapsed=monotonic()-tm,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
               metered_total=mt.work,cost_by_stage=dict(mt.buckets),no_old_69_rows_replayed=True,
               no_metric_or_other_labels=True)
    K.commit(a.out,doc)

if __name__=='__main__':
    main()
