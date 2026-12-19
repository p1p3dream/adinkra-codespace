#!/usr/bin/env python3
"""Checkpoint the constant r3 rows, then bind the separately constructed (7,2) bank."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
import gzip
import json
import resource
import subprocess

import p05_full32_cartan_85_joint_laurent_completion as LC
K,V,P,E,S,C,W,L,J,M,B,cl=LC.K,LC.V,LC.P,LC.E,LC.S,LC.C,LC.W,LC.L,LC.J,LC.M,LC.B,LC.cl
BASE='b0cab7096ab7041ef9f483d07b216a310291501df284a03979243371075fcae9'

def prepare(out):
    old=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',BASE)
    core=E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',old['original_receipt'])
    po=E.hash_check('p05_full32_cartan_85_joint_poles-20261204.json',K.POLE)
    train=LC.bank(core)
    labels=list(map(tuple,old['column_ids']))
    used=[(5,r,i) for r,cols in sorted(train.items()) for i in range(len(cols))]
    poles=[('pole',0),('pole',1)]
    missing=[(7,2,i) for i in range(12)]
    assert len(used)==34 and len(labels)==125
    assert all(k in labels for k in used+poles+missing)
    absent=[k for k in labels if k not in used+poles+missing]
    wb,wbind=C.stored_wave()
    _,pp,_=J.poles()
    tail=[L.lin(v,pp) for v in po['exact_negative_parameter_kernel']]
    co=[x for r,cols in sorted(train.items()) for x in cols]+tail+[wb]
    assert len(co)==37
    doc=dict(schema='p05-85-constant-r3-unsealed-target-rows-v1',original_receipt=BASE,
             original_common_rank=18,original_affine_direction_dimension=107,
             original_rows=26,original_rows_not_replayed=True,saved_input_bank_hashes={
                 **old['saved_r1_r2_basis'],'count5_r0':old['r0_saved_basis']},
             actual_physical_binding=wbind,negative_pole_basis=K.POLE,column_ids=labels,
             known_input_ids=used+poles,missing_input_ids=missing,
             proved_zero_ids=absent,prepared_rows=[],expected_block_rows=11,
             missing_bank='count-seven radical-lambda-degree-two regular even-kernel bank (12 columns)')
    K.commit(out,doc)
    ts=monotonic()
    bm,cm=S.Meter(),S.Meter()
    try:
        with TemporaryDirectory(prefix='p05-85-r3-target-') as td:
            exe=str(Path(td)/'kernel')
            subprocess.run(['c++','-O3','-std=c++17',str(
                Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')),'-o',exe],check=True)
            genuine,meta=K.global_values(4,5,3,exe,bm)
        assert len(genuine)==11
        ers=M.Echelon()
        sites=[]
        for k,v in B.matrix(genuine).items():
            if ers.insert(v,len(sites)) is None:
                sites.append(k)
            if len(sites)==len(genuine):
                break
        assert len(sites)==11
        doc.update(target_basis_meta=meta,target_evaluation_matrix=[
                   [str(z.get(k,0)) for z in genuine] for k in sites],
                   target_evaluation_sites=sites)
        K.commit(out,doc)
        f=M.Coefficients()
        cw,nodes,orb=W.orbit(f)
        h=K.actual_h_functionals(f,cw,orb)
        rd=J.Reader(nodes,co)
        normal=list(map(W.normal,co))
        op=V.compiler(cm)
        for r,u,m in sites:
            assert r==3 and len(m)==14
            d0,d1=op(u,m,r)
            sr0=V.pre_d(d0,0)
            sr1=V.pre_d(d1,0)
            sr2=V.pre_d(d1,1)
            missing_row={k:v for k,v in sr1.items() if k[0]==2 and k[0]+16-len(k[2])==7}
            # At this order the count-seven bank contributes only through
            # d0 acting on its leading seed. Its graph and reflected parts
            # start later. The two degree-lowering steps cannot reach
            # r_lambda=3 from a count-seven seed of r_lambda<2.
            H0,H1,H2=[[F(0)]*len(co) for _ in range(3)]
            for rr,vals in ((sr0,H0),(sr1,H1),(sr2,H2)):
                for (r0,u0,m0),c in rr.items():
                    wt=tuple(a-b for a,b in zip(cl.sum_weight(m0),L.weights[u0]))
                    for j,x in enumerate(rd.ev(h.get((r0-2,wt),{}),u0,m0,r0-2)):
                        vals[j]+=c*x
            def read(rows,j):
                return sum(c*normal[j].get((r,u,C.mask_word(m)),0) for (r,u,m),c in rows.items())
            a0={}
            for j,k in enumerate(used):
                a0[k]=sum(c*co[j].get(q,0) for q,c in sr0.items())+read(d1,j)-H1[j]
            for i in range(2):
                j=34+i
                a0[('pole',i)]=H0[j]-read(d0,j)+H2[j]
            y=read(d0,36)-H0[36]-H2[36]
            assert len(a0)==36
            doc['prepared_rows'].append(dict(target_coordinate=(5,r,u,m),
                      known_left=[(k,str(a0[k])) for k in labels if k in a0],
                      missing_stencil=M.packed(missing_row),target=str(y),
                      remaining_missing_ids=missing,missing_columns_filled=False))
            doc.update(basis_work=bm.work,contraction_work=cm.work+rd.work)
            if bm.work+cm.work+rd.work>K.CAP:
                raise S.Bound(('combined guard',bm.work,cm.work,rd.work))
            K.commit(out,doc)
        doc.update(complete_target_side=True,outstanding_submatrix=[11,12],
                   conditional_joint_rank_not_claimed=True)
    except (S.Bound,C.Stop,subprocess.TimeoutExpired) as e:
        doc['measured_blocker']=list(e.args)
    doc.update(elapsed=monotonic()-ts,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    K.commit(out,doc)

def finish(pre,b,out,h):
    old=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',BASE)
    pdata=pre.read_bytes()
    pp=json.loads(pdata)
    assert pp['complete_target_side']
    assert [list(i) for i in old['column_ids']]==pp['column_ids']
    ids=list(map(tuple,old['column_ids']))
    raw=b.read_bytes()
    assert sha256(raw).hexdigest()==h
    q=json.loads(gzip.decompress(raw))
    cols=[{(r,u,tuple(m)):F(x) for (r,u,m),x in c} for c in q['columns']]
    assert len(cols)==12 and all(r==2 and 16-len(m)+r==7 for col in cols for r,u,m in col)
    todo=list(map(tuple,pp['missing_input_ids']))
    known=list(map(tuple,pp['known_input_ids']))
    absent=list(map(tuple,pp['proved_zero_ids']))
    assert set(todo)=={(7,2,i) for i in range(12)}
    rows=list(old['rows'])
    new=[]
    cost=0
    for pp0 in pp['prepared_rows']:
        a0={tuple(k):F(v) for k,v in pp0['known_left']}
        assert set(a0)==set(known)
        st={(r,u,tuple(m)):F(c) for (r,u,m),c in pp0['missing_stencil']}
        for i,c in enumerate(cols):
            cost+=len(st)
            assert cost+pp['basis_work']+pp['contraction_work']<=K.CAP
            a0[7,2,i]=sum(b*c.get(k,0) for k,b in st.items())
        assert len(a0)==48
        new.append(dict(target_coordinate=pp0['target_coordinate'],
            nonzero_left=[(i,str(a0[i])) for i in ids if a0.get(i)],
            absent_by_proved_degree=absent,evaluated_left_columns=48,target=pp0['target']))
    rows+=new
    mm=[]
    for r in rows:
        rr={tuple(k):s for k,s in r['nonzero_left']}
        mm.append([rr.get(j,'0') for j in ids]+[r['target']])
    sol=K.kernel_ids(mm,ids)
    info=dict(schema='p05-85-r3-cumulative-constant-augmentation-v1',
              original_receipt=BASE,prepared_target_receipt=sha256(pdata).hexdigest(),
              ordered_count7_r2_bank=h,ordered_count7_r2_filename=b.name,
              original_26_rows_preserved=True,column_ids=ids,rows=rows,
              completed_blocks=old['completed_blocks']+[dict(total_count=5,lambda_radical_degree=3,
                     independent_rows=11,target_basis_meta=pp['target_basis_meta'])],
              linear_comparison=sol,new_bank_dot_products=cost,source_basis_reconstructed=False,
              gate_decided=False)
    if sol['rank']<sol['augmented_rank']:
        em={i:{j:F(r[i]) for j,r in enumerate(mm) if F(r[i])} for i in range(len(ids))}
        _,d=cl.exact_kernel(em,len(mm))
        v=next(w for w in d if sum(c*F(r[-1]) for c,r in zip(w,mm)))
        chk=[sum(c*F(r[i]) for c,r in zip(v,mm)) for i in range(126)]
        assert all(not c for c in chk[:-1]) and chk[-1]
        info.update(gate_decided=True,separator=dict(coefficients=v,target=str(chk[-1]),
                                            checked_all_125_columns=True))
    else:
        v=list(map(F,sol['particular']))
        assert all(sum(c*F(q) for c,q in zip(v,r[:-1]))==F(r[-1]) for r in mm)
        info['common_substitution_verified_on_all_rows']=len(mm)
    K.commit(out,info)

def main():
    ap=ArgumentParser(description=__doc__)
    sp=ap.add_subparsers(dest='cmd',required=True)
    p=sp.add_parser('prepare')
    p.add_argument('output',type=Path)
    p=sp.add_parser('finish')
    p.add_argument('prepared',type=Path)
    p.add_argument('bank',type=Path)
    p.add_argument('sha')
    p.add_argument('output',type=Path)
    a=ap.parse_args()
    assert not a.output.exists()
    if a.cmd=='prepare':
        prepare(a.output)
    else:
        finish(a.prepared,a.bank,a.output,a.sha)
if __name__=='__main__':
    main()
