#!/usr/bin/env python3
"""Resume site 102 at its archived native count-seven cursor."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource
from time import monotonic

import p05_full32_cartan_cumulative_85_117_site104_finish as Y
import p05_full32_cartan_cumulative_85_117_suffix as ST

R,K,V,LC,P,E,S,C,W,L,J,M,cl,A,H=Y.R,Y.K,Y.V,Y.LC,Y.P,Y.E,Y.S,Y.C,Y.W,Y.L,Y.J,Y.M,Y.cl,Y.A,Y.H
FB=R.FB
put,accum=M.put,M.accum
mpack,gzwrite=R.mpack,R.gzwrite
CARRY='0b35b7c541325ce4a35f1f7bc6f36622734894dccf77e71f13fd7f150b92c035'
PART='81be1dafbe2cdd5812eccbe783d75de24ad317ac7d95dd64a182a8315ee4204d'
VALUATION2='df97c792e6a5568d70663371d755a9067132fff7002869de062cf12c78cd29e0'
LOWER='b2f3a2aded2affda1e8ec2e735281d30c29121c548076fc9868be3ef6a3c64be'
N=125


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    start=monotonic()
    carry=E.hash_check('p05_full32_cartan_cumulative_85_117_singletons_site96-20261204.json',CARRY)
    prior99=E.hash_check('p05_full32_cartan_cumulative_85_117_singletons_site91-20261204.json',carry['carry_receipt'])
    prior94=E.hash_check('p05_full32_cartan_cumulative_85_117_singletons-20261204.json',prior99['carry_receipt'])
    assert carry['rows'][:99]==prior99['rows'] and prior99['rows'][:94]==prior94['rows']
    prior85=E.hash_check('p05_full32_cartan_cumulative_85_117_mixed_site79-20261204.json',prior94['carry_receipt'])
    assert carry['rows'][:94]==prior94['rows'] and prior94['rows'][:85]==prior85['rows']
    oldcarry=E.hash_check('p05_full32_cartan_cumulative_85_117_site104_finish-20261204.json',
                         'ebc10000812e5e0c7c29d66d02c5e357648c98b1aa3085fe8247ce16e32043df')
    assert carry['rows'][:85]==prior85['rows'] and prior85['rows'][:43]==oldcarry['rows'] and prior85['prepriced_batch_complete']
    assert carry['pricing_receipt']==oldcarry['pricing_receipt']
    price=E.hash_check('p05_full32_cartan_cumulative_85_117_constant-20261204.json',carry['pricing_receipt'])
    base=E.hash_check('p05_full32_cartan_85_joint_constant_r0-20261204.json',carry['base_receipt'])
    old=E.hash_check('p05_full32_cartan_85_joint_constant_r1-20261204.json',base['original_receipt'])
    prev=E.hash_check('p05_full32_cartan_85_joint_constant_r2_from_fixed_bank-20261204.json',old['original_receipt'])
    r3=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',prev['original_receipt'])
    neg=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',r3['original_receipt'])
    r4=E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',neg['original_receipt'])
    assert len(carry['rows'])==105
    ids=list(map(tuple,carry['column_ids']))
    assert len(ids)==len(set(ids))==N and ids[-2:]==[('pole',0),('pole',1)]
    comp=carry['linear_comparison']
    assert comp['rank']==comp['augmented_rank']==104 and len(comp['homogeneous_kernel_sparse'])==21
    assert oldcarry['self_reflected_input_normalization']=='G(w), not (1+J)G(w)'
    linked={int(r):tuple(pair) for r,pair in carry['ordered_count9_banks'].items()}
    assert linked[1][1]['sha256']=='31f75d17a7f1b87c2534e9a22cea9b1bad54f83f56c234f8c94be890557ce312'
    assert linked[2][1]['sha256']=='9992dd7e4ef7182424945d39c85875e511c8d92ddc96f222a23fb35ce8e6de38'
    manifest=prior85['unpriced_constant_manifest']
    full=[row['singleton_row_index'] for row in manifest['with_singleton_rows']]
    assert full==list(range(82,104))+list(range(105,117))
    plan=carry['remaining_singleton_sites']
    assert plan==full[20:]==[102,103]+list(range(105,117))
    assert len(plan)==14 and len(manifest['without_singleton_rows'])==3
    for i,rec in zip(full,manifest['with_singleton_rows']):
        assert rec['target_coordinate']==base['rows'][i]['target_coordinate']
        assert rec['target_coordinate'][0]==5 and str(i) not in price['priced_sites']
    prior_stop=carry['measured_blocker'][0][0]
    assert prior_stop==['full sparse section input',102,'count7_section',755,
                         [2,36,[0,2,3,5,11,12,13,14,15]]]
    assert carry['reusable_partial_work']['sha256']==PART
    mt=A.LiveMeter()
    active=None
    doc=dict(schema='p05-cumulative-85-117-site102-resume-with-singletons-v1',
        carry_receipt=CARRY,base_receipt=carry['base_receipt'],pricing_receipt=carry['pricing_receipt'],
        ordered_count9_banks=linked,shared_input_sources=carry['shared_input_sources'],
        singleton_site_order=plan,rows=carry['rows'].copy(),column_ids=ids,
        linear_comparison=comp,gate_decided=False,complete_artifacts={},valuation2_artifacts={},
        inherited_homogeneous_directions=21,no_source_stencil_or_prefix_replay=True,
        no_unseen_singleton_or_positive_order_work=True,inherited_partial_receipt=PART,
        held_without_singleton_rows=manifest['without_singleton_rows'],
        new_partial_order='native v.items() tuples in actual iteration order; zero-based cursor')
    def checkpoint():
        K.commit(a.out,doc | dict(metered_total=mt.work,cost_by_stage=dict(mt.buckets),
                elapsed=monotonic()-start,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
    checkpoint()
    def load(meta):
        b=(P/meta['file']).read_bytes()
        assert sha256(b).hexdigest()==meta['sha256']
        return json.loads(gzip.decompress(b))
    try:
        E.hash_check('p05_full32_cartan_pinned_theta_eigenlifts-20261204.json',E.EIGEN)
        archived=load(carry['reusable_partial_work'])
        assert archived['old_id']==102 and archived['site']==base['rows'][102]['target_coordinate']
        assert set(archived['physical'])=={'auxiliary_section','count5_section'}
        assert len(archived['physical']['auxiliary_section'])==3
        assert len(archived['physical']['count5_section'])==34
        assert set(archived['physical_progress'])=={'count7_section'}
        native102=archived['physical_progress']['count7_section']
        assert native102['kind']=='section' and native102['source_count']==7
        assert native102['cursor']==755 and len(native102['entries'])==3145
        assert len(native102['accumulator'])==55 and native102['entries'][755]==[prior_stop[-1],'6']
        v102=carry['valuation2_artifacts']['102']
        w102=carry['complete_artifacts']['102']
        assert v102['sha256']==archived['valuation2_receipt']==VALUATION2
        assert w102['sha256']==LOWER
        saved2=load(v102)
        saved01=load(w102)
        assert saved2['target']==saved01['target']==archived['site']
        assert saved01['valuation2_receipt']==VALUATION2
        assert all(saved01[k]==v for k,v in archived['restrictions'].items())
        doc['site102_archived_inputs']=dict(partial_receipt=PART,valuation2_receipt=VALUATION2,
            lower_receipt=LOWER,completed_sections_reused=['auxiliary_section','count5_section'],
            native_count7_cursor=755)
        checkpoint()
        rs={}
        masks={}
        bases={}
        for r,(fm,om) in linked.items():
            v=load(fm)['columns']
            b0=load(om)
            assert b0['fixed_bank_receipt']==fm['sha256'] and b0['column_ids']==[[9,r,i] for i in range(17)]
            if r==1:
                assert b0['normalization']=='G(w)'
            masks[r]=len(v)
            fixed=[{(u,tuple(m)):F(c) for (r0,u,m),c in row} for row in v]
            mt.stage=('share read-only fixed incidence',r)
            rs[r]=FB.index_bank(fixed,mt)
            bases[r]=[list(map(F,row)) for row in b0['columns']]
            assert len(bases[r])==17 and all(len(row)==len(v) for row in bases[r])
        b5=LC.bank(r4)
        c5=[v for _,bb in sorted(b5.items()) for v in bb]
        ids5=[(5,r,i) for r,bb in sorted(b5.items()) for i in range(len(bb))]
        c7=[]
        ids7=[]
        for r,n in enumerate((15,28,12)):
            b=load(carry['shared_input_sources'][f'count7_r{r}'])['columns']
            cols=[{(rr,u,tuple(m)):F(x) for (rr,u,m),x in v} for v in b]
            assert len(cols)==n
            c7.extend(cols)
            ids7.extend((7,r,i) for i in range(n))
        po=E.hash_check('p05_full32_cartan_85_joint_poles-20261204.json',K.POLE)
        _,pp,_=J.poles()
        w,bind=C.stored_wave()
        assert bind==oldcarry['actual_physical_binding']==base['actual_physical_binding']
        aux=[L.lin(z,pp) for z in po['exact_negative_parameter_kernel']]+[w]
        banks={3:aux,5:c5,7:c7}
        groups=defaultdict(list)
        for n,bank in banks.items():
            for j,v in enumerate(bank):
                for d0 in {r for r,u,m in v if r+16-len(m)==n}:
                    groups[n,d0].append(j)
        f=M.Coefficients()
        cw,nodes,orb=W.orbit(f)
        hh=K.actual_h_functionals(f,cw,orb)
        readers={}
        def get(n,r):
            if (n,r) not in readers:
                readers[n,r]=A.CheckedReader(nodes,[banks[n][j] for j in groups[n,r]],mt)
            return readers[n,r]
        def section(vector,n,component):
            out=[F(0)]*len(banks[n])
            entries=list(vector.items())
            startpos=0
            if active['old_id']==102 and component=='count7_section':
                z=native102
                native=[((r,u,tuple(m)),F(x)) for (r,u,m),x in z['entries']]
                startpos=z['cursor']
                if (len(dict(native))!=len(native) or dict(entries)!=dict(native)
                    or native[startpos]!=((2,36,(0,2,3,5,11,12,13,14,15)),F(6))):
                    doc['cursor_ambiguity']=dict(site=102,component=component,cursor=startpos,
                                                 retained_exact_archived_input=True)
                    raise S.Bound(('site102 count-seven cursor could not be certified',102))
                assert len(ids7)==55 and [k for k in ids if k[0]==7]==ids7
                out=list(map(F,z['accumulator']))
                sp=a.out.with_name(a.out.stem+'-site102-native-physical-cursor.json.gz')
                doc['site102_physical_cursor_certificate']=gzwrite(sp,dict(target=active['site'],
                    physical_component=component,source_ids=ids7,archived_partial_receipt=PART,
                    archived_lower_receipt=LOWER,archived_valuation2_receipt=VALUATION2,
                    native_entries_matched=len(native),zero_based_cursor=startpos,
                    first_unread_key=native[startpos][0],first_unread_coefficient=str(native[startpos][1]),
                    processed_keys=[k for k,x in native[:startpos]],seed_count7_accumulator=z['accumulator'],
                    use_archived_native_order=True,reconstituted_coefficient_map_equal=True,
                    reconstituted_insertion_order_also_equal=entries==native))
                entries=native
                checkpoint()
            obj=dict(kind='section',source_count=n,entries=[[k,str(x)] for k,x in entries],
                     cursor=startpos,accumulator=out)
            active['physical_progress'][component]=obj
            for pos,((r,u,m),x) in enumerate(entries[startpos:],startpos):
                mt.stage=('full sparse section input',active['old_id'],component,pos,(r,u,m))
                d0=r-2
                assert d0+16-len(m)==n
                use=groups[n,d0]
                if use:
                    wt=tuple(a-b for a,b in zip(cl.sum_weight(m),L.weights[u]))
                    h=hh.get((d0,wt),{})
                    if h:
                        y=get(n,d0).ev(h,u,m,d0)
                        mt.inc(len(use))
                        for j,v in zip(use,y):
                            out[j]+=v*x
                obj['cursor']=pos+1
            return out
        @lru_cache(maxsize=65536)
        def field_incidence(n,r,u,m):
            use=groups[n,r]
            mt.inc(len(use))
            return tuple((j,x) for j in use if (x:=banks[n][j].get((r,u,m))))
        def dot_rows(vector,n,component):
            out=[F(0)]*len(banks[n])
            entries=list(vector.items())
            obj=dict(kind='direct',source_count=n,entries=[[k,str(x)] for k,x in entries],
                     cursor=0,accumulator=out)
            active['physical_progress'][component]=obj
            for pos,((r,u,m),x) in enumerate(entries):
                mt.stage=('full sparse direct input',active['old_id'],component,pos,(r,u,m))
                assert r+16-len(m)==n
                use=field_incidence(n,r,u,m)
                mt.inc(len(use))
                for j,v in use:
                    out[j]+=v*x
                obj['cursor']=pos+1
            return out
        def combine(*vecs):
            z={}
            for v in vecs:
                accum(z,1,v)
            return z

        q=ST.compiler(mt)
        def unpack(r):
            d={tuple(k):F(v) for k,v in r['nonzero_left']}
            return [d.get(k,F(0)) for k in ids]+[F(r['target'])]
        def packed(v):
            return dict(nonzero_left=[(k,str(x)) for k,x in zip(ids,v) if x],target=str(v[-1]))
        matrix=list(map(unpack,carry['rows']))

        @lru_cache(maxsize=64)
        def restrict(r,entries):
            z=[F(0)]*masks[r]
            for (_,u,m),x in entries:
                sites=rs[r].get((u,m),())
                mt.inc(len(sites))
                for j,c in sites:
                    z[j]+=c*x
            o=[]
            for row in bases[r]:
                mt.inc(sum(bool(x) for x in row))
                o.append(sum(x*y for x,y in zip(row,z) if x and y))
            return z,o

        @lru_cache(maxsize=65536)
        def reflected_key(u,m):
            assert len(m)==7
            mp,sg=J.EV.signed_complement(sum(1<<j for j in m))
            out=(0,u,C.mask_word(mp))
            assert len(out[2])==9
            return out,sg*(-1)**u.bit_count()

        for i in plan:
            site=base['rows'][i]['target_coordinate']
            n,r,u,m=site
            assert n==5
            ma=sum(1<<j for j in m)
            active=dict(site=site,old_id=i,parts={},physical={},physical_progress={})
            before=mt.work
            mt.part='valuation_two_literal_stencils'
            def product(om,im):
                label=f'{om},{im}'
                v=q(n,r,u,ma,om)
                native=list(v.items())
                moving=[[k,str(x)] for k,x in native]
                z={}
                obj=[moving,0,z]
                active['parts'][label]=obj
                for k,x in native:
                    rr,uu,mm=k
                    mt.stage=('outstanding inner factor',i,label,obj[1],k)
                    wr=q(n+2*om,rr,uu,mm,im)
                    mt.inc(len(wr))
                    accum(z,x,wr)
                    obj[1]+=1
                return z

            if i==102:
                U2={tuple(k):F(x) for k,x in saved2['input_valuation2']}
                F2={(r,u,tuple(m)):F(x) for (r,u,m),x in saved2['d0_pullback']}
                refl={(r,u,tuple(m)):F(x) for (r,u,m),x in saved2['reflected_count7_pullback']}
                U0={tuple(k):F(x) for k,x in saved01['input_valuation0']}
                U1={tuple(k):F(x) for k,x in saved01['input_valuation1']}
                rs0=archived['restrictions']
                provisional=[tuple(list(map(F,rs0[f'{part}_9r{r0}_read'])) for part in ('fixed','ordered'))
                             for r0 in (1,2)]
                assert all(len(v[0])==masks[r0] and len(v[1])==17 for r0,v in zip((1,2),provisional))
                doc['valuation2_artifacts'][i]=v102
                doc['complete_artifacts'][i]=w102
                active['valuation2_receipt']=VALUATION2
                active['restrictions']=rs0
                assert set(archived['parts'])=={'0,0','0,1','1,-1','-1,1','1,0','1,1'}
                for label,(outer,done,acc) in archived['parts'].items():
                    assert done==len(outer)
                    active['parts'][label]=[outer,done,{tuple(k):F(x) for k,x in acc}]
                mt.part='load_archived_site102_stencils'
                mt.stage='reuse all sealed site102 stencils and restrictions'
                mt.inc(len(U0)+len(U1)+len(U2)+len(F2))
            else:
                U2=product(1,1)
                F2=V.pre_d(U2,0)
                assert all(r+16-len(m)==9 for r,u,m in F2)
                refl={}
                for (rr,uu,w),v in F2.items():
                    if rr==0:
                        k,sg=reflected_key(uu,w)
                        mt.inc()
                        put(refl,k,sg*v)
                sp=a.out.with_name(a.out.stem+f'-site{i}-valuation2.json.gz')
                v2m=gzwrite(sp,dict(target=site,input_valuation2=mpack(U2),d0_pullback=mpack(F2),
                                    reflected_count7_pullback=mpack(refl)))
                doc['valuation2_artifacts'][i]=v2m
                active['valuation2_receipt']=v2m['sha256']
                checkpoint()
                mt.part='ordered_count9_restrictions'
                mt.stage=('both ordered count9 reads',i,site)
                provisional=[restrict(r0,tuple((k,x) for k,x in F2.items() if k[0]==r0)) for r0 in (1,2)]
                rs0={f'fixed_9r{r0}_read':list(map(str,t[0])) for r0,t in zip((1,2),provisional)}
                rs0.update({f'ordered_9r{r0}_read':list(map(str,t[1])) for r0,t in zip((1,2),provisional)})
                active['restrictions']=rs0
                mt.part='lower_valuation_stencils'
                U0=product(0,0).copy()
                accum(U0,1,product(1,-1))
                accum(U0,1,product(-1,1))
                U1=product(0,1).copy()
                accum(U1,1,product(1,0))
                sp=a.out.with_name(a.out.stem+f'-site{i}-valuation01.json.gz')
                doc['complete_artifacts'][i]=gzwrite(sp,dict(target=site,
                        valuation2_receipt=v2m['sha256'],input_valuation0=mpack(U0),
                        input_valuation1=mpack(U1),**rs0))
            checkpoint()
            mt.part='full_sparse_physical_contraction'
            p00,p01=V.pre_d(U0,0),V.pre_d(U0,1)
            p10,p11=V.pre_d(U1,0),V.pre_d(U1,1)
            p21=V.pre_d(U2,1)
            terms={}
            if i==102:
                for name in ('auxiliary_section','count5_section'):
                    terms[name]=list(map(F,archived['physical'][name]))
                    active['physical'][name]=archived['physical'][name]
            tasks=[('auxiliary_section',section,combine(p00,p11),3),
                   ('count5_section',section,combine(p10,p21),5),
                   ('count7_section',section,F2,7),
                   ('auxiliary_normal',dot_rows,p01,3),
                   ('count5_direct',dot_rows,combine(p00,p11),5),
                   ('count7_direct_including_signed_reflection',dot_rows,combine(p10,p21,refl),7)]
            for k,action,vector,dim in tasks:
                if k in terms:
                    continue
                mt.stage=('full sparse physical term',i,k)
                terms[k]=action(vector,dim,k)
                active['physical'][k]=list(map(str,terms[k]))
                active['physical_progress'].pop(k)
            out={k:x-y for k,x,y in zip(ids5,terms['count5_direct'],terms['count5_section'])}
            out.update({k:x-y for k,x,y in zip(ids7,terms['count7_direct_including_signed_reflection'],terms['count7_section'])})
            for r0,(_,v) in zip((1,2),provisional):
                out.update({(9,r0,j):x for j,x in enumerate(v)})
            x,y=terms['auxiliary_normal'],terms['auxiliary_section']
            out.update({('pole',j):y[j]-x[j] for j in (0,1)})
            assert len(out)==N
            square=[out[k] for k in ids]+[x[2]-y[2]]
            val=[x-32*y for x,y in zip(square,unpack(base['rows'][i]))]
            matrix.append(val)
            doc['rows'].append(dict(target_coordinate=site,order=0,linear_row_index=i,
                a85_square=packed(square),**packed(val),stencil_support=[len(U0),len(U1),len(U2)],
                component_vectors=active['physical'],incremental_work=mt.work-before))
            comp=K.kernel_ids(matrix,ids)
            doc['linear_comparison']=comp
            if comp['rank']<comp['augmented_rank']:
                L0={j:{i:v[j] for i,v in enumerate(matrix) if v[j]} for j in range(N)}
                _,ker=cl.exact_kernel(L0,len(matrix))
                v=next(q for q in ker if sum(c*r[-1] for c,r in zip(q,matrix)))
                y=[sum(c*r[j] for c,r in zip(v,matrix)) for j in range(N+1)]
                assert not any(y[:-1]) and y[-1]
                doc.update(gate_decided=True,separator=dict(coefficients=v,target=str(y[-1]),
                                                            all_125_columns_checked=True))
            active=None
            doc['direct_incidence_cache']=field_incidence.cache_info()._asdict()
            doc['ordered_restriction_cache']=restrict.cache_info()._asdict()
            checkpoint()
            if doc['gate_decided']:
                break
    except (S.Bound,C.Stop) as ex:
        doc['measured_blocker']=list(ex.args)
        if active is not None:
            for q in active['parts'].values():
                q[-1]=mpack(q[-1])
            for z in active['physical_progress'].values():
                z['accumulator']=list(map(str,z['accumulator']))
            doc['reusable_partial_work']=gzwrite(a.out.with_name(a.out.stem+'-partial.json.gz'),active)
    finally:
        doc['remaining_singleton_sites']=plan[len(doc['rows'])-105:]
        checkpoint()

if __name__=='__main__':
    main()
