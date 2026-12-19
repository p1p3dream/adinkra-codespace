#!/usr/bin/env python3
"""Complete only the six unread (9,2)-only constant sites."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource
from time import monotonic

import p05_full32_cartan_cumulative_85_117_n9r2_resume as R

X,H,K,V,LC,P,E,S,C,W,L,J,M,B,cl,A,FB=R.X,R.H,R.K,R.V,R.LC,R.P,R.E,R.S,R.C,R.W,R.L,R.J,R.M,R.B,R.cl,R.A,R.FB
put,accum=M.put,M.accum
mpack,gzwrite=R.mpack,R.gzwrite
CARRY='0a184e1e526a74d5f5fe8560b238a12b089f3859c3993e1c09af2d2bea400848'
BANK='9992dd7e4ef7182424945d39c85875e511c8d92ddc96f222a23fb35ce8e6de38'
SITE32='e77b3aabd8572c21899ddbe2dcb9fe1b5d3b423ab08d03ce86432ec3f81bae39'
NC=125


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    clock=monotonic()
    saved=E.hash_check('p05_full32_cartan_cumulative_85_117_n9r2_resume-20261204.json',CARRY)
    carry=E.hash_check('p05_full32_cartan_cumulative_85_117_constant-20261204.json',R.Y.CARRY)
    base=E.hash_check('p05_full32_cartan_85_joint_constant_r0-20261204.json',H.BASE)
    old=E.hash_check('p05_full32_cartan_85_joint_constant_r1-20261204.json',base['original_receipt'])
    prev=E.hash_check('p05_full32_cartan_85_joint_constant_r2_from_fixed_bank-20261204.json',old['original_receipt'])
    r3=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',prev['original_receipt'])
    neg=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',r3['original_receipt'])
    r4=E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',neg['original_receipt'])
    assert saved['carry_receipt']==R.Y.CARRY and len(saved['rows'])==36
    assert saved['rows'][:30]==carry['rows'] and saved['column_ids']==carry['column_ids']==base['column_ids']
    assert saved['stacked_exact_rank']==96 and saved['coefficient_contraction_rank']==21
    cmp=saved['linear_comparison']
    assert cmp['rank']==cmp['augmented_rank']==35 and len(cmp['homogeneous_kernel_sparse'])==90
    ids=list(map(tuple,saved['column_ids']))
    ix={k:i for i,k in enumerate(ids)}
    assert len(ids)==len(ix)==NC and ids[-2:]==[('pole',0),('pole',1)]
    labels9=[k for k in ids if k[:2]==(9,2)]
    assert labels9==[(9,2,i) for i in range(17)]
    plan=saved['remaining_supported_sites']
    assert plan==[32,33,34,35,36,48]
    mt=A.LiveMeter()
    active=None
    doc=dict(schema='p05-cumulative-85-117-six-9r2-only-sites-v1',carry_receipt=CARRY,
        pricing_receipt=R.Y.CARRY,base_receipt=H.BASE,rows=saved['rows'].copy(),column_ids=ids,
        linear_comparison=cmp,ordered_source_bank=saved['ordered_source_bank'],
        fixed_stabilizer_bank=saved['fixed_stabilizer_bank'],
        source_basis_checkpoints=saved['source_basis_checkpoints'],new_stencils={},
        supported_site_order=plan,preflight={},gate_decided=False,inherited_homogeneous_directions=90,
        no_fixed_source_or_root_rebuild=True,no_prefix_or_previous_valuation2_replay=True,
        no_9r1_or_positive_order=True)
    def checkpoint():
        doc.update(cost_by_stage=dict(mt.buckets),metered_total=mt.work,
                   elapsed=monotonic()-clock,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        K.commit(a.out,doc)
    def load(meta,required=None):
        b=(P/meta['file']).read_bytes()
        h=sha256(b).hexdigest()
        assert h==meta['sha256'] and (required is None or h==required)
        return json.loads(gzip.decompress(b))
    checkpoint()
    try:
        bd=load(saved['ordered_source_bank'],BANK)
        assert bd['column_ids']==list(map(list,labels9))
        assert bd['fixed_bank_receipt']==saved['fixed_stabilizer_bank']['sha256']
        Nk=[list(map(F,v)) for v in bd['columns']]
        assert len(Nk)==17 and all(len(v)==113 for v in Nk)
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

        def physical(U0,U1,U2,f2,n9):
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
            out.update(zip(labels9,n9))
            out.update({('pole',j):h0[j]-b0[j]+h2[j] for j in (0,1)})
            return [out.get(k,F(0)) for k in ids]+[b0[2]-h0[2]-h2[2]]

        n7=list(map(W.normal,c7))
        # Extend the coefficient-section reader to leading count-seven inputs.
        for j,col in enumerate(c7):
            for r in {r for r,u,m in col if r+16-len(m)==7}:
                groups[7,r].append(j)


        def packed(v):
            return dict(nonzero_left=[(k,str(c)) for k,c in zip(ids,v) if c],target=str(v[-1]))
        def unpack(row):
            v={tuple(k):F(c) for k,c in row['nonzero_left']}
            return [v.get(k,F(0)) for k in ids]+[F(row['target'])]
        mat=list(map(unpack,saved['rows']))
        q=X.X.compiler(mt)
        fixed_key=None
        for old_id in plan:
            item=carry['priced_sites'][str(old_id)]
            assert item['unresolved_count9_ids']==list(map(list,labels9))
            site=item['site']
            assert site==base['rows'][old_id]['target_coordinate']
            n,r,u,m=site
            assert n==5
            src=item['artifact']
            src0=load(src)
            assert src0['target']==site
            U2={tuple(k):F(x) for k,x in src0['input_valuation2']}
            F2={(r,u,tuple(w)):F(x) for (r,u,w),x in src0['d0_pullback']}
            assert not any(r==1 for r,u,w in F2)
            if old_id==32:
                st=saved['new_stencils']['32']
                other=load(st,SITE32)
                assert other['target']==site and other['source_valuation2_receipt']==src['sha256']
                U0={tuple(k):F(x) for k,x in other['input_valuation0']}
                U1={tuple(k):F(x) for k,x in other['input_valuation1']}
                n9=list(map(F,other['ordered_9r2_read']))
                assert len(n9)==17
                doc['archived_site32_complete_input_receipts']=[st['sha256'],src['sha256']]
                doc['new_stencils'][old_id]=st
                mt.inc(len(U0)+len(U1)+len(U2)+len(F2)+len(n9))
            else:
                if fixed_key is None:
                    mt.stage='read-only index of saved fixed bank'
                    fixed=[{(u,tuple(m)):F(x) for (r,u,m),x in row}
                           for row in load(saved['fixed_stabilizer_bank'])['columns']]
                    assert len(fixed)==113
                    fixed_key=FB.index_bank(fixed,mt)
                mt.part='literal_9r2_row_restrictions'
                mt.stage=('saved valuation2 restriction',old_id)
                n9_fixed=[F(0)]*113
                for (r0,u0,m0),x in F2.items():
                    if r0!=2:
                        continue
                    members=fixed_key.get((u0,m0),())
                    mt.inc(len(members))
                    for j,c in members:
                        n9_fixed[j]+=x*c
                n9=[]
                for row in Nk:
                    mt.inc(sum(bool(x) for x in row))
                    n9.append(sum(a*v for a,v in zip(row,n9_fixed) if a and v))
                mt.part='new_valuation01_stencils'
                ma=sum(1<<j for j in m)
                active=dict(site=site,old_id=old_id,source_valuation2_receipt=src['sha256'],parts={})
                def product(om,im):
                    z=q(n,r,u,ma,om)
                    ans={}
                    obj=[mpack(z),0,ans]
                    tag=f'{om},{im}'
                    active['parts'][tag]=obj
                    for (rr,uu,mm),c in z.items():
                        mt.stage=('inner new valuation01 factor',old_id,tag,obj[1],(rr,uu,mm))
                        wr=q(n+2*om,rr,uu,mm,im)
                        mt.inc(len(wr))
                        accum(ans,c,wr)
                        obj[1]+=1
                    return ans
                U0=product(0,0).copy()
                accum(U0,1,product(1,-1))
                accum(U0,1,product(-1,1))
                U1=product(0,1).copy()
                accum(U1,1,product(1,0))
                sp=a.out.with_name(a.out.stem+f'-site{old_id}-valuation01.json.gz')
                doc['new_stencils'][old_id]=gzwrite(sp,dict(target=site,
                    input_valuation0=mpack(U0),input_valuation1=mpack(U1),
                    source_valuation2_receipt=src['sha256'],
                    leaf_9r2_fixed_support=[(j,str(v)) for j,v in enumerate(n9_fixed) if v],
                    ordered_9r2_read=list(map(str,n9))))
            checkpoint()
            mt.part='site32_missing_physical_contraction' if old_id==32 else 'new_full_sparse_row_contraction'
            mt.stage=('constant row contraction',old_id,site)
            sq=physical(U0,U1,U2,F2,n9)
            row=[v-32*w for v,w in zip(sq,unpack(base['rows'][old_id]))]
            assert not any(x for k,x in zip(ids,row) if k[:2]==(9,1))
            doc['rows'].append(dict(target_coordinate=site,order=0,linear_row_index=old_id,
                a85_square=packed(sq),**packed(row),stencil_support=[len(U0),len(U1),len(U2)]))
            mat.append(row)
            comp=K.kernel_ids(mat,ids)
            doc['linear_comparison']=comp
            if comp['rank']<comp['augmented_rank']:
                L0={j:{i:v[j] for i,v in enumerate(mat) if v[j]} for j in range(NC)}
                _,ker=cl.exact_kernel(L0,len(mat))
                l=next(z for z in ker if sum(c*b[-1] for c,b in zip(z,mat)))
                y=[sum(c*b[j] for c,b in zip(l,mat)) for j in range(NC+1)]
                assert not any(y[:-1]) and y[-1]
                doc.update(gate_decided=True,separator=dict(coefficients=l,target=str(y[-1]),
                                                            all_125_columns_checked=True))
            active=None
            checkpoint()
            if doc['gate_decided']:
                break
        if len(doc['rows'])==42 and not doc['gate_decided']:
            candidates=[int(i) for i,q in carry['priced_sites'].items()
                        if any(k[:2]==[9,1] for k in q['unresolved_count9_ids'])]
            assert len(candidates)==43 and 104 in candidates
            doc['next_missing_map']=dict(source_count=9,radical_lambda_degree=1,
                ambient=62,Cartan=22,ideal=40,expected_contraction_rank=6,
                full_contraction_kernel=34,right_volume_trace_on_kernel=0,expected_plus_columns=17,
                already_priced_sites_needing_source=sorted(candidates),
                first_requested_site=104,unpriced_constant_sites=96-len(carry['priced_sites']))
    except (S.Bound,C.Stop) as ex:
        doc['measured_blocker']=list(ex.args)
        if active is not None:
            for v in active['parts'].values():
                v[-1]=mpack(v[-1])
            doc['reusable_partial_stencils']=gzwrite(a.out.with_name(a.out.stem+'-partial.json.gz'),active)
    finally:
        doc['remaining_supported_sites']=plan[len(doc['rows'])-36:]
        checkpoint()

if __name__=='__main__':
    main()
