#!/usr/bin/env python3
"""One bounded constant-layer price and supported-row continuation."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
import gzip
import json
from pathlib import Path
import resource
from time import monotonic

import p05_full32_cartan_cumulative_85_117_suffix as X

K,V,LC,P,E,S,C,W,L,J,M,cl,A,H=X.K,X.V,X.LC,X.P,X.E,X.S,X.C,X.W,X.L,X.J,X.M,X.cl,X.A,X.H
N=125
CARRY='1a55b4e4056cb7f089103f238148f8ae66ce631116e2621d4ea1e34de00f6c9a'
mpack,gzwrite,accum=X.mpack,X.gzwrite,X.accum


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--setup-checkpoint',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    tick=monotonic()
    carry=E.hash_check('p05_full32_cartan_cumulative_85_117_suffix-20261204.json',CARRY)
    base=E.hash_check('p05_full32_cartan_85_joint_constant_r0-20261204.json',H.BASE)
    old=E.hash_check('p05_full32_cartan_85_joint_constant_r1-20261204.json',base['original_receipt'])
    prev=E.hash_check('p05_full32_cartan_85_joint_constant_r2_from_fixed_bank-20261204.json',old['original_receipt'])
    r3=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',prev['original_receipt'])
    neg=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',r3['original_receipt'])
    r4=E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',neg['original_receipt'])
    assert carry['complete_negative_layer'] and len(carry['rows'])==26
    assert carry['column_ids']==base['column_ids']
    assert carry['linear_comparison']['rank']==carry['linear_comparison']['augmented_rank']==25
    assert len(carry['linear_comparison']['homogeneous_kernel_sparse'])==100
    ids=list(map(tuple,carry['column_ids']))
    ix={k:i for i,k in enumerate(ids)}
    assert len(ids)==len(ix)==N and ids[-2:]==[('pole',0),('pole',1)]
    def unpack(row):
        z={tuple(k):F(c) for k,c in row['nonzero_left']}
        return [z.get(k,F(0)) for k in ids]+[F(row['target'])]
    def packed(v):
        return dict(nonzero_left=[(k,str(c)) for k,c in zip(ids,v) if c],target=str(v[-1]))
    panel=list(map(unpack,carry['rows']))
    const=[(i,row['target_coordinate']) for i,row in enumerate(base['rows']) if row['target_coordinate'][0]==5]
    first=next((i,s) for i,s in const if s[:2]==[5,0])
    rest=sorted((q for q in const if q!=first),key=lambda a:(-a[1][1],a[0]))
    schedule=[first,*rest]
    mt=A.LiveMeter()
    prior=None
    if a.setup_checkpoint is not None:
        raw=a.setup_checkpoint.read_bytes()
        old_setup=json.loads(raw)
        assert old_setup['carry_receipt']==CARRY and not old_setup['priced_sites']
        assert old_setup['rows']==carry['rows'] and not old_setup['full_stencil_checkpoints']
        mt.part='prior_setup_cost'
        mt.stage='charge prior setup; no product rows had been evaluated'
        mt.inc(old_setup['metered_total'])
        prior=dict(file=a.setup_checkpoint.name,sha256=sha256(raw).hexdigest(),
                   old_setup_cost=mt.work,price_or_product_rows_replayed=0)
    doc=dict(schema='p05-cumulative-85-117-constant-v1',carry_receipt=CARRY,base_receipt=H.BASE,
        column_ids=ids,rows=carry['rows'].copy(),linear_comparison=carry['linear_comparison'],
        original_negative_rows_untouched=True,first_site=first,site_queue=schedule,
        checked_no_negative_or_positive_order_replay=True,work_cap=S.CAP,
        inherited_directions=100,gate_decided=False,priced_sites={},full_stencil_checkpoints={},
        source_basis_checkpoints=carry['source_basis_checkpoints'],
        preflight=dict(prior_setup=prior),
        signed_volume_receipt=E.EIGEN,new_count9_banks_built=False,
        product_modes=dict(mode1_is_valuation_minus1=True,
            input0=[(0,0),(1,-1),(-1,1)],input1=[(0,1),(1,0)],input2=[(1,1)]))
    active=None
    def checkpoint():
        doc.update(metered_total=mt.work,cost_by_stage=dict(mt.buckets),
                   elapsed=monotonic()-tick,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        K.commit(a.out,doc)
    checkpoint()
    try:
        E.hash_check('p05_full32_cartan_pinned_theta_eigenlifts-20261204.json',E.EIGEN)
        bank5=LC.bank(r4)
        c5=[v for r,b in sorted(bank5.items()) for v in b]
        labels5=[(5,r,i) for r,b in sorted(bank5.items()) for i in range(len(b))]
        c7=[]
        labels7=[]
        for r,n in enumerate((15,28,12)):
            meta=doc['source_basis_checkpoints'][f'count7_r{r}']
            path=P/meta['file']
            assert K.sha(path)==meta['sha256']
            b=[{(r0,u,tuple(m)):F(x) for (r0,u,m),x in v}
               for v in json.loads(gzip.decompress(path.read_bytes()))['columns']]
            assert len(b)==n
            c7.extend(b)
            labels7.extend((7,r,i) for i in range(n))
        assert len(c5)==34 and len(c7)==55
        mt.part='source_support_index'
        mt.stage='exact saved source incidence'
        def index(cols):
            out=defaultdict(list)
            for i,col in enumerate(cols):
                mt.inc(len(col))
                for k,c in col.items():
                    out[k].append((i,c))
            return out
        i5,i7=index(c5),index(c7)
        doc['preflight']['exact_regular_support_incidence']=[sum(map(len,i5.values())),sum(map(len,i7.values()))]
        doc['preflight']['distinct_regular_support_sites']=[len(i5),len(i7)]
        po=E.hash_check('p05_full32_cartan_85_joint_poles-20261204.json',K.POLE)
        _,pp,_=J.poles()
        tail=[L.lin(v,pp) for v in po['exact_negative_parameter_kernel']]
        w,bind=C.stored_wave()
        assert bind==carry['actual_physical_binding']==base['actual_physical_binding']
        doc['actual_physical_binding']=bind
        aux=tail+[w]
        n5=list(map(W.normal,c5))
        na=list(map(W.normal,aux))
        f=M.Coefficients()
        cw,nodes,orb=W.orbit(f)
        hh=K.actual_h_functionals(f,cw,orb)
        groups=defaultdict(list)
        for n,b in ((3,aux),(5,c5)):
            for j,col in enumerate(b):
                for r in {r for r,u,m in col if r+16-len(m)==n}:
                    groups[n,r].append(j)
        readers={}
        def geth(n,r):
            k=(n,r)
            if k not in readers:
                b={3:aux,5:c5,7:c7}[n]
                readers[k]=A.CheckedReader(nodes,[b[j] for j in groups[k]],mt)
            return readers[k]

        def section(vec,n):
            # H has coefficient radical degree +2 and theta degree unchanged,
            # so the leaf count is the actual input count, lower by two.
            out=[F(0)]*{3:3,5:34,7:55}[n]
            for (r,u,m),c in vec.items():
                rr=r-2
                assert rr+16-len(m)==n
                ids0=groups[n,rr]
                if not ids0:
                    continue
                wt=tuple(x-y for x,y in zip(cl.sum_weight(m),L.weights[u]))
                h=hh.get((rr,wt),{})
                if h:
                    z=geth(n,rr).ev(h,u,m,rr)
                    mt.inc(len(ids0))
                    for j,x in zip(ids0,z):
                        out[j]+=c*x
            return out

        def normal(vec,bank):
            out=[F(0)]*len(bank)
            for (r,u,m),c in vec.items():
                key=(r,u,C.mask_word(m))
                mt.inc(len(bank))
                for j,v in enumerate(bank):
                    x=v.get(key)
                    if x:
                        out[j]+=c*x
            return out

        def direct(vec,ind,n):
            out=[F(0)]*n
            for k,c in vec.items():
                js=ind.get(k,())
                mt.inc(len(js))
                for j,x in js:
                    out[j]+=c*x
            return out


        q=X.compiler(mt)
        mt.part='equivariant_factor_control'
        mt.stage=('first constant site sign and all three valuations',first)
        i,(n,r,u,m)=first
        mask=sum(1<<j for j in m)
        ctrl=V.compiler(mt)(u,tuple(m),r,n,include_positive=True)
        assert tuple(q(n,r,u,mask,j) for j in (0,1,-1))==ctrl
        doc['first_site_three_factor_stencils_agree']=True
        checkpoint()

        def refl_pullback(vec):
            R={}
            for (r,u,m),c in vec.items():
                if r:
                    continue
                assert 16-len(m)==9
                orig,sg=J.EV.signed_complement(sum(1<<j for j in m))
                assert orig.bit_count()==9
                put_key=(0,u,C.mask_word(orig))
                assert 16-len(put_key[2])==7
                X.put(R,put_key,c*sg*(-1)**u.bit_count())
            return R

        def physical(U0,U1,U2,f2):
            p00=V.pre_d(U0,0)
            p10=V.pre_d(U1,0)
            p11=V.pre_d(U1,1)
            p21=V.pre_d(U2,1)
            h0=section(p00,3)
            h1=section(p10,5)
            h2=section(p11,3)
            h21=section(p21,5)
            h20=section(f2,7)
            b0=normal(U0,na)
            b1=normal(U1,n5)
            b2=normal(U2,n7)
            d05=direct(p00,i5,34)
            d07=direct(p10,i7,55)
            refl=direct(refl_pullback(f2),i7,55)
            out={k:v+a-b-c for k,v,a,b,c in zip(labels5,d05,b1,h1,h21)}
            out.update({k:v+a-b+c for k,v,a,b,c in zip(labels7,d07,b2,h20,refl)})
            out.update({('pole',j):h0[j]-b0[j]+h2[j] for j in (0,1)})
            return [out.get(k,F(0)) for k in ids]+[b0[2]-h0[2]-h2[2]]

        n7=list(map(W.normal,c7))
        # Extend the coefficient-section reader to leading count-seven inputs.
        for j,col in enumerate(c7):
            for r in {r for r,u,m in col if r+16-len(m)==7}:
                groups[7,r].append(j)

        for site_no,(old_id,site) in enumerate(schedule):
            n,r,u,m=site
            mm=sum(1<<j for j in m)
            assert n==5 and len(m)==11+r
            assert site==base['rows'][old_id]['target_coordinate']
            mt.part='constant_valuation_two_price'
            mt.stage=('outer leading factor',old_id,site)
            active=dict(old_id=old_id,site=site,partials={})
            def product(om,im):
                v=q(n,r,u,mm,om)
                y={}
                j=0
                label=f'{om},{im}'
                active['partials'][label]=[mpack(v),j,y]
                for (rt,ut,mt0),x in v.items():
                    mt.stage=('genuine inner factor',old_id,site,label,j,(rt,ut,mt0))
                    w0=q(n+2*om,rt,ut,mt0,im)
                    mt.inc(len(w0))
                    accum(y,x,w0)
                    j+=1
                    active['partials'][label][1]=j
                return y

            U2=product(1,1)
            f2=V.pre_d(U2,0)
            assert all(r0+16-len(m0)==9 for r0,u0,m0 in f2)
            counts=Counter(r0 for r0,u0,m0 in f2)
            missing=[k for k in ids if k[0]==9 and counts[k[1]]]
            f2ref=refl_pullback(f2)
            refl=direct(f2ref,i7,55)
            sp=a.out.with_name(a.out.stem+f'-site{old_id}-valuation2.json.gz')
            meta=gzwrite(sp,dict(target=site,input_valuation2=mpack(U2),d0_pullback=mpack(f2),
                                reflected_count7_pullback=mpack(f2ref)))
            doc['priced_sites'][old_id]=dict(site=site,artifact=meta,
                valuation2_stencil_nnz=len(U2),d0_pullback_counts_by_r=dict(sorted(counts.items())),
                unresolved_count9_ids=missing,raw_support_only_not_nonvanishing_on_kernel=True,
                reflected_count7_left=[(k,str(v)) for k,v in zip(labels7,refl) if v])
            checkpoint()
            if missing:
                if site_no==0:
                    z={}
                    for r0 in sorted({k[1] for k in missing}):
                        keys,t0=A.chart(3,9,r0,mt)
                        t0.update(expected_plus_columns=sum(k[1]==r0 for k in missing))
                        pool=set(keys)
                        t0['raw_site_overlap']=sum(r==r0 and (u,m) in pool for r,u,m in f2)
                        z[r0]=t0
                    doc['first_site_count9_bank_preflight']=z
                    doc['first_site_remaining_map']='restrict the saved d0 pullback to the actual count-nine contraction kernel and plus half when self-reflected'
                    checkpoint()
                active=None
                continue
            mt.part='constant_remaining_product_stencils'
            U0=product(0,0).copy()
            accum(U0,1,product(1,-1))
            accum(U0,1,product(-1,1))
            U1=product(0,1).copy()
            accum(U1,1,product(1,0))
            assert all(r0+16-m0.bit_count()==5 for r0,u0,m0 in U0)
            assert all(r0+16-m0.bit_count()==7 for r0,u0,m0 in U1)
            sp=a.out.with_name(a.out.stem+f'-site{old_id}-valuation01.json.gz')
            doc['full_stencil_checkpoints'][old_id]=gzwrite(sp,dict(target=site,
                                  input_valuation0=mpack(U0),input_valuation1=mpack(U1)))
            checkpoint()
            mt.part='constant_sparse_contractions'
            mt.stage=('complete literal constant row',old_id,site)
            square=physical(U0,U1,U2,f2)
            val=[v-32*x for v,x in zip(square,unpack(base['rows'][old_id]))]
            assert not any(v for k,v in zip(ids,val) if k[0]==9)
            doc['rows'].append(dict(target_coordinate=site,order=0,linear_row_index=old_id,
                                    a85_square=packed(square),**packed(val),
                                    stencil_support=[len(U0),len(U1),len(U2)]))
            panel.append(val)
            comp=K.kernel_ids(panel,ids)
            doc['linear_comparison']=comp
            if comp['rank']<comp['augmented_rank']:
                left={j:{i:v[j] for i,v in enumerate(panel) if v[j]} for j in range(N)}
                _,ker=cl.exact_kernel(left,len(panel))
                z=next(v for v in ker if sum(c*b[-1] for c,b in zip(v,panel)))
                y=[sum(c*b[j] for c,b in zip(z,panel)) for j in range(N+1)]
                assert not any(y[:-1]) and y[-1]
                doc.update(gate_decided=True,separator=dict(coefficients=z,target=str(y[-1]),
                                                            all_125_columns_checked=True))
            active=None
            checkpoint()
            if doc['gate_decided']:
                break
    except (S.Bound,C.Stop) as ex:
        doc['measured_blocker']=list(ex.args)
        if active is not None:
            for v in active['partials'].values():
                v[-1]=mpack(v[-1])
            f=a.out.with_name(a.out.stem+'-partial.json.gz')
            doc['reusable_partial_stencils']=gzwrite(f,active)
    finally:
        checkpoint()


if __name__=='__main__':
    main()
