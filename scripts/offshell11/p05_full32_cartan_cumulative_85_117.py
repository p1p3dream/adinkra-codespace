#!/usr/bin/env python3
"""One bounded genuine Casimir product, using its negative Laurent layers."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
import gzip
import json
from pathlib import Path
import resource
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

import p05_full32_cartan_85_joint_constant_r2 as A

K,V,LC,P,E,S,C,W,L,J,M,B,cl=A.K,A.V,A.LC,A.P,A.E,A.S,A.C,A.W,A.L,A.J,A.M,A.B,A.cl
BASE='b299d30d8c5c07bea7537cb3a5cf3d8f8c60194e8ed359301b5ed04c46d6ac85'
PENCIL='0b14b4c921f84b8111bd082fe525c82e9464cebd2781222226355fa5ae4021bc'
N=125


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    tm=monotonic()
    base=E.hash_check('p05_full32_cartan_85_joint_constant_r0-20261204.json',BASE)
    pc=E.hash_check('p05_full32_cartan_affine_casimir_pencil-20261204.json',PENCIL)
    assert pc['base_receipt']==BASE and pc['shifted_results']['117']['excluded_on_pinned_trait']
    carry=E.hash_check('p05_full32_cartan_85_joint_constant_r1-20261204.json',base['original_receipt'])
    prev=E.hash_check('p05_full32_cartan_85_joint_constant_r2_from_fixed_bank-20261204.json',carry['original_receipt'])
    r3=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',prev['original_receipt'])
    neg=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',r3['original_receipt'])
    r4=E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',neg['original_receipt'])
    ids=list(map(tuple,base['column_ids']))
    assert len(ids)==len(set(ids))==N and ids[-2:]==[('pole',0),('pole',1)]
    idx={k:i for i,k in enumerate(ids)}
    old_rows={i:row for i,row in enumerate(base['rows']) if row['target_coordinate'][0]==3}
    assert len(old_rows)==24
    assert Counter(row['target_coordinate'][1] for row in old_rows.values())=={0:7,1:11,2:6}
    mt=A.LiveMeter()
    doc=dict(schema='p05-cartan-cumulative-85-117-necessary-row-test-v1',
             base_receipt=BASE,singleton_pencil=PENCIL,column_ids=ids,
             roots=[85,117],product='A85^2-32*A85',
             domain_receipt=K.PARAM,pole_receipt=K.POLE,
             negative_layers=dict(expected_minus_two=2,expected_minus_one=24),
             source_basis_checkpoints=base['source_basis_checkpoints'],
             singleton_equations_not_replayed=True,
             projected_rectangle_not_squared=True,rows=[],gate_decided=False)
    def checkpoint():
        doc.update(metered_total=mt.work,cost_by_stage=dict(mt.buckets),elapsed=monotonic()-tm,
                   peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        K.commit(a.out,doc)
    checkpoint()
    try:
        arr=LC.bank(r4)
        ids5=[(5,r,i) for r,b in sorted(arr.items()) for i in range(len(b))]
        b5=[v for r,b in sorted(arr.items()) for v in b]
        ids7=[]
        b7=[]
        for r,num in enumerate((15,28,12)):
            info=base['source_basis_checkpoints'][f'count7_r{r}']
            path=P/info['file']
            assert K.sha(path)==info['sha256']
            cols=[{(r0,u,tuple(m)):F(c) for (r0,u,m),c in v}
                  for v in json.loads(gzip.decompress(path.read_bytes()))['columns']]
            assert len(cols)==num
            ids7.extend((7,r,i) for i in range(num))
            b7.extend(cols)
        assert len(b5)==34 and len(b7)==55
        tags=[*ids5,*ids7,('pole',0),('pole',1)]
        assert all(k in idx for k in tags)
        po=E.hash_check('p05_full32_cartan_85_joint_poles-20261204.json',K.POLE)
        _,pp,_=J.poles()
        tails=[L.lin(v,pp) for v in po['exact_negative_parameter_kernel']]
        w,bind=C.stored_wave()
        assert bind==base['actual_physical_binding']
        doc['actual_physical_binding']=bind
        co=b5+tails+[w]
        norm=list(map(W.normal,co))
        f=M.Coefficients()
        cw,nodes,orb=W.orbit(f)
        hh=K.actual_h_functionals(f,cw,orb)
        R=A.CheckedReader(nodes,co,mt)
        compiler=V.compiler(mt)

        @lru_cache(maxsize=4096)
        def q(n,r,u,m):
            # A85 stays compact-scalar equivariant, so this genuine-point
            # tangent rule is valid on the intermediate cochain as well.
            return compiler(u,C.mask_word(m),r,n)

        def compose(outer,n,k):
            ans={}
            for (r,u,m),c in outer.items():
                inner=q(n,r,u,m)[k]
                mt.inc(len(inner))
                M.accum(ans,c,inner)
            return ans

        mt.part='leading_target_chart'
        keys,meta=A.chart(4,1,0,mt)
        assert (meta['ambient'],meta['Cartan'],meta['ideal'])==(2,0,2)
        assert K.dim(4,1,1)==(0,0)
        with TemporaryDirectory(prefix='p05-85-117-') as td:
            exe=str(Path(td)/'kernel')
            subprocess.run(['c++','-O3','-std=c++17',str(Path(__file__).with_name(
                'p05_cartan_sparse_mod_kernel.cpp')),'-o',exe],check=True)
            def ck(s):
                doc['leading_target_preflight']=s
                checkpoint()
            leading,meta=A.global_ideal(4,1,0,keys,meta,exe,mt,ck)
        piv=M.Echelon()
        sites=[]
        for k,v in B.matrix(leading).items():
            if piv.insert(v,len(sites)) is None:
                sites.append(k)
            if len(sites)==2:
                break
        assert len(sites)==2
        doc['leading_evaluation_sites']=sites
        doc['leading_evaluation_matrix']=[[str(v.get(k,0)) for v in leading] for k in sites]
        doc['ordered_negative_targets']=[[None,(1,*k)] for k in sites]+[
            [i,row['target_coordinate']] for i,row in old_rows.items()]
        checkpoint()

        def read_covectors(U0,U1):
            F0=V.pre_d(U0,0)
            F1=V.pre_d(U1,0)
            F2=V.pre_d(U1,1)
            hs=[[F(0)]*37 for _ in range(3)]
            for vec,res in zip((F0,F1,F2),hs):
                for (r,u,m),c in vec.items():
                    t=tuple(x-y for x,y in zip(cl.sum_weight(m),L.weights[u]))
                    z=hh.get((r-2,t),{})
                    if z:
                        for i,x in enumerate(R.ev(z,u,m,r-2)):
                            res[i]+=c*x
            H0,H1,H2=hs
            def basic(U,j):
                return sum(c*norm[j].get((r,u,C.mask_word(m)),0) for (r,u,m),c in U.items())
            mt.inc(len(F0)*34+len(F1)*55+len(U0)*3+len(U1)*34)
            out={k:sum(c*v.get(t,0) for t,c in F0.items())+basic(U1,j)-H1[j]
                 for j,(k,v) in enumerate(zip(ids5,b5))}
            out.update({k:sum(c*v.get(t,0) for t,c in F1.items()) for k,v in zip(ids7,b7)})
            for j in (34,35):
                out[('pole',j-34)]=H0[j]-basic(U0,j)+H2[j]
            y=basic(U0,36)-H0[36]-H2[36]
            assert len(out)==91
            return [out.get(k,F(0)) for k in ids]+[y]

        def packed(v):
            return dict(nonzero_left=[(k,str(c)) for k,c in zip(ids,v) if c],target=str(v[-1]))

        # This checks the complete leading-order stencil on one actual
        # intermediate output. It is not a new physical singleton read.
        n,r,u,m=old_rows[next(iter(old_rows))]['target_coordinate']
        mt.part='operator_normalization_control'
        mt.stage='independent leading-stencil equality'
        assert q(n,r,u,sum(1<<j for j in m))[1]==K.compiler(mt)(u,tuple(m),r)
        doc['independent_leading_stencil_agreement']=True
        mat=[]
        for i,(old_id,site) in enumerate(doc['ordered_negative_targets']):
            n,r,u,m=site
            assert (n,len(m)) in ((1,15),(3,13+r))
            mt.part='literal_product_stencils'
            mt.stage=('product row',i,site)
            x0,xm=q(n,r,u,sum(1<<j for j in m))
            if n==1:
                U0=compose(xm,n+2,1)   # valuation 0 to valuation -2
                U1={}
            else:
                # Valuation 0 to -1: both ordered mixed products.
                U0=compose(x0,n,1)
                M.accum(U0,1,compose(xm,n+2,0))
                # Valuation 1 to -1: the two leading factors.
                U1=compose(xm,n+2,1)
            assert all(rr+16-mm.bit_count()==5 for rr,uu,mm in U0)
            assert all(rr+16-mm.bit_count()==7 for rr,uu,mm in U1)
            mt.part='literal_product_contractions'
            mt.stage=('product contractions',i,site)
            square=read_covectors(U0,U1)
            value=square.copy()
            if old_id is not None:
                row=old_rows[old_id]
                assert list(site)==row['target_coordinate']
                lin={tuple(k):F(v) for k,v in row['nonzero_left']}
                value=[x-32*y for x,y in zip(square,[lin.get(k,F(0)) for k in ids]+[F(row['target'])])]
            else:
                assert not any(c for k,c in zip(ids,square) if k[0]==7)
            mat.append(value)
            doc['rows'].append(dict(target_coordinate=site,order=(n-5)//2,linear_row_index=old_id,
                   a85_square=packed(square),**packed(value),stencil_support=[len(U0),len(U1)]))
            comp=K.kernel_ids(mat,ids)
            doc['linear_comparison']=comp
            if comp['rank']<comp['augmented_rank']:
                L0={k:{i:v[k] for i,v in enumerate(mat) if v[k]} for k in range(N)}
                _,ker=cl.exact_kernel(L0,len(mat))
                v=next(x for x in ker if sum(c*b[-1] for c,b in zip(x,mat)))
                action=[sum(c*b[j] for c,b in zip(v,mat)) for j in range(N+1)]
                assert not any(action[:-1]) and action[-1]
                doc.update(gate_decided=True,separator=dict(coefficients=v,target=str(action[-1]),
                                                           all_125_columns_checked=True))
            checkpoint()
            if doc['gate_decided']:
                break

        if len(doc['rows'])==26 and not doc['gate_decided']:
            # Price only the leading pair on the next constant row; no
            # positive-jet values or new banks are constructed.
            mt.part='first_constant_missing_map_price'
            row=next(row for row in base['rows'] if row['target_coordinate'][:2]==[5,0])
            n,r,u,m=row['target_coordinate']
            mt.stage=('price missing order-two input',row['target_coordinate'])
            _,xm=q(n,r,u,sum(1<<j for j in m))
            U2=compose(xm,n+2,1)
            fs=V.pre_d(U2,0)
            r9=Counter(rr for rr,uu,mm in fs if rr+16-len(mm)==9)
            doc['first_constant_missing_map']=dict(target_coordinate=row['target_coordinate'],
                     highest_valuation_input=2,highest_valuation_input_stencil_nnz=len(U2),
                     count_nine_d0_pullback_count_by_r=dict(r9),
                     required_regular_count9_bank_ids=[k for k in ids if k[0]==9 and k[1] in r9],
                     also_requires='mixed and zero valuation Casimir product stencils and literal lower jets',
                     no_constant_row_evaluated=True)
    except (S.Bound,C.Stop,subprocess.TimeoutExpired) as ex:
        doc['measured_blocker']=list(ex.args)
    finally:
        checkpoint()


if __name__=='__main__':
    main()
