#!/usr/bin/env python3
"""Resume site 68 from its native physical cursor; complete only prepriced sites."""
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
CARRY='79373bb3df6f6da9088e486f559e054c377e6d66cf258f8c59175ea9666740ce'
PART='bee6cbedc20b493d5e388ef865b75ffd50921765e1eb96be23091961ff759453'
LOWER='a9003b1fa860225f7ed65033c60fb8ac127ce368fff0939e5745ce066be3a14e'
N=125


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--cursor-check-stop',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    start=monotonic()
    carry=E.hash_check('p05_full32_cartan_cumulative_85_117_mixed_site40-20261204.json',CARRY)
    prev61=E.hash_check('p05_full32_cartan_cumulative_85_117_mixed_resume-20261204.json',carry['carry_receipt'])
    prev53=E.hash_check('p05_full32_cartan_cumulative_85_117_mixed-20261204.json',prev61['carry_receipt'])
    oldcarry=E.hash_check('p05_full32_cartan_cumulative_85_117_site104_finish-20261204.json',prev53['carry_receipt'])
    assert carry['rows'][:61]==prev61['rows'] and prev61['rows'][:53]==prev53['rows']
    assert prev53['rows'][:43]==oldcarry['rows']
    assert carry['reusable_partial_work']['sha256']==PART
    price=E.hash_check('p05_full32_cartan_cumulative_85_117_constant-20261204.json',carry['pricing_receipt'])
    base=E.hash_check('p05_full32_cartan_85_joint_constant_r0-20261204.json',carry['base_receipt'])
    old=E.hash_check('p05_full32_cartan_85_joint_constant_r1-20261204.json',base['original_receipt'])
    prev=E.hash_check('p05_full32_cartan_85_joint_constant_r2_from_fixed_bank-20261204.json',old['original_receipt'])
    r3=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',prev['original_receipt'])
    neg=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',r3['original_receipt'])
    r4=E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',neg['original_receipt'])
    assert len(carry['rows'])==69
    ids=list(map(tuple,carry['column_ids']))
    assert len(ids)==len(set(ids))==N and ids[-2:]==[('pole',0),('pole',1)]
    comp=carry['linear_comparison']
    assert comp['rank']==comp['augmented_rank']==68 and len(comp['homogeneous_kernel_sparse'])==57
    assert oldcarry['self_reflected_input_normalization']=='G(w), not (1+J)G(w)'
    linked={int(r):tuple(pair) for r,pair in carry['ordered_count9_banks'].items()}
    assert linked[1][1]['sha256']=='31f75d17a7f1b87c2534e9a22cea9b1bad54f83f56c234f8c94be890557ce312'
    assert linked[2][1]['sha256']=='9992dd7e4ef7182424945d39c85875e511c8d92ddc96f222a23fb35ce8e6de38'
    plan=[]
    done={row['linear_row_index'] for row in carry['rows'] if row['order']==0}
    for ii,rec in price['priced_sites'].items():
        j=int(ii)
        if j in done:
            continue
        assert len(rec['unresolved_count9_ids'])==34
        assert rec['site']==base['rows'][j]['target_coordinate']
        counts=rec['d0_pullback_counts_by_r']
        plan.append((sum(counts.get(str(r),0) for r in (1,2)),j))
    plan.sort()
    assert len(plan)==16 and plan[0][1]==68
    assert [i for _,i in plan]==carry['remaining_prepriced_sites']
    prior_stop=carry['measured_blocker'][0][0]
    assert prior_stop==['full sparse section input',68,'count5_section',74,
                         [2,63,[0,1,2,3,4,5,7,9,10,12,15]]]
    mt=A.LiveMeter()
    validation_stop=None
    if a.cursor_check_stop is not None:
        z=a.cursor_check_stop.read_bytes()
        prior=json.loads(z)
        assert prior['carry_receipt']==CARRY and prior['rows']==carry['rows']
        assert prior['cursor_ambiguity']['site']==68
        assert 'site68_physical_cursor_certificate' not in prior
        mt.part='charged_order_validation_setup'
        mt.stage='charge rejected rebuilt order before any physical continuation'
        mt.inc(prior['metered_total'])
        validation_stop=dict(file=a.cursor_check_stop.name,sha256=sha256(z).hexdigest(),
                              charged_work=mt.work,no_added_physical_terms=True)
    active=None
    doc=dict(schema='p05-cumulative-85-117-site68-physical-cursor-resume-v1',
        carry_receipt=CARRY,base_receipt=carry['base_receipt'],pricing_receipt=carry['pricing_receipt'],
        ordered_count9_banks=linked,shared_input_sources=carry['shared_input_sources'],
        metered_preflight_order=plan,rows=carry['rows'].copy(),column_ids=ids,
        linear_comparison=comp,gate_decided=False,complete_artifacts={},
        inherited_homogeneous_directions=57,no_source_stencil_or_prefix_replay=True,
        no_unpriced_or_positive_order_work=True,inherited_partial_receipt=PART,
        new_partial_order='native v.items() tuples in actual iteration order; zero-based cursor',
        rejected_rebuilt_order_checkpoint=validation_stop)
    def checkpoint():
        K.commit(a.out,doc | dict(metered_total=mt.work,cost_by_stage=dict(mt.buckets),
                elapsed=monotonic()-start,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
    checkpoint()
    def load(meta):
        b=(P/meta['file']).read_bytes()
        assert sha256(b).hexdigest()==meta['sha256']
        return json.loads(gzip.decompress(b))
    try:
        archived=load(carry['reusable_partial_work'])
        assert archived['old_id']==68 and set(archived['physical'])=={'auxiliary_section'}
        assert len(archived['physical']['auxiliary_section'])==3
        assert set(archived['physical_progress'])=={'count5_section'}
        archived_count5=archived['physical_progress']['count5_section']
        assert archived_count5['kind']=='section' and archived_count5['source_count']==5
        assert archived_count5['cursor']==74 and len(archived_count5['entries'])==6325
        assert len(archived_count5['accumulator'])==34
        assert archived_count5['entries'][74]==[prior_stop[-1],'-234']
        s68=carry['complete_artifacts']['68']
        assert s68['sha256']==LOWER
        low68=load(s68)
        assert low68['target']==archived['site']
        assert low68['valuation2_receipt']==archived['valuation2_receipt']
        assert all(low68[k]==v for k,v in archived['restrictions'].items())
        doc['site68_archived_inputs']=dict(partial_receipt=PART,lower_receipt=LOWER,
              valuation2_receipt=archived['valuation2_receipt'],auxiliary_section_reused=True,
              count5_section_resume_offset=74)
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
            start=0
            if active['old_id']==68 and component=='count5_section':
                z=archived_count5
                native=[((r,u,tuple(m)),F(x)) for (r,u,m),x in z['entries']]
                start=z['cursor']
                # The archive supplies native order explicitly. Rebuilding
                # from sorted saved lower stencils binds the coefficient map,
                # not that order. Continue the archived sequence itself.
                if (len(dict(native))!=len(native) or dict(entries)!=dict(native)
                    or native[start] != ((2,63,(0,1,2,3,4,5,7,9,10,12,15)),F(-234))):
                    doc['cursor_ambiguity']=dict(site=68,component=component,old_cursor=start,
                        archived_input_retained=True)
                    raise S.Bound(('site68 count-five cursor could not be certified',68))
                assert len(ids5)==34 and [i for i,k in enumerate(ids) if k[0]==5]==[ids.index(k) for k in ids5]
                assert all(len(b5[r])==n for r,n in enumerate((11,17,6)))
                out=list(map(F,z['accumulator']))
                b0=dict(target=active['site'],source_ids=ids5,physical_component=component,
                     archived_partial_receipt=PART,archived_lower_receipt=LOWER,
                     native_entries_matched=len(entries),zero_based_cursor=start,
                     use_archived_native_order=True,reconstituted_coefficient_map_equal=True,
                     reconstituted_insertion_order_also_equal=entries==native,
                     first_unread_key=native[start][0],first_unread_coefficient=str(native[start][1]),
                     processed_keys=[k for k,v in native[:start]],seed_count5_accumulator=z['accumulator'])
                sp=a.out.with_name(a.out.stem+'-site68-native-physical-cursor.json.gz')
                doc['site68_physical_cursor_certificate']=gzwrite(sp,b0)
                checkpoint()
                entries=native
            obj=dict(kind='section',source_count=n,entries=[[k,str(x)] for k,x in entries],
                     cursor=start,accumulator=out)
            active['physical_progress'][component]=obj
            for pos,((r,u,m),x) in enumerate(entries[start:],start):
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

        for _,i in plan:
            item=price['priced_sites'][str(i)]
            a2=load(item['artifact'])
            site=item['site']
            assert site==base['rows'][i]['target_coordinate']==a2['target']
            n,r,u,m=site
            assert n==5
            U2={tuple(k):F(x) for k,x in a2['input_valuation2']}
            F2={(r,u,tuple(m)):F(x) for (r,u,m),x in a2['d0_pullback']}
            refl={(r,u,tuple(m)):F(x) for (r,u,m),x in a2['reflected_count7_pullback']}
            active=dict(site=site,old_id=i,valuation2_receipt=item['artifact']['sha256'],parts={},physical={},physical_progress={})
            before=mt.work
            mt.part='ordered_count9_restrictions'
            mt.stage=('both ordered count9 reads',i,site)
            if i==68:
                assert archived['valuation2_receipt']==item['artifact']['sha256']
                rs0=archived['restrictions']
                provisional=[tuple(list(map(F,rs0[f'{part}_9r{r0}_read'])) for part in ('fixed','ordered'))
                             for r0 in (1,2)]
                assert all(len(t[0])==masks[r0] and len(t[1])==17
                           for r0,t in zip((1,2),provisional))
            else:
                provisional=[restrict(r0,tuple((k,x) for k,x in F2.items() if k[0]==r0)) for r0 in (1,2)]
                rs0={f'fixed_9r{r0}_read':list(map(str,t[0])) for r0,t in zip((1,2),provisional)}
                rs0.update({f'ordered_9r{r0}_read':list(map(str,t[1])) for r0,t in zip((1,2),provisional)})
            active['restrictions']=rs0
            mt.part='lower_valuation_stencils'
            ma=sum(1<<j for j in m)
            if i==68:
                assert archived['site']==site and low68['target']==site
                assert low68['valuation2_receipt']==item['artifact']['sha256']
                U0={tuple(k):F(x) for k,x in low68['input_valuation0']}
                U1={tuple(k):F(x) for k,x in low68['input_valuation1']}
                assert len(U0)==len(low68['input_valuation0']) and len(U1)==len(low68['input_valuation1'])
                doc['complete_artifacts'][i]=s68
                active['reused_stencils']=s68
                mt.part='load_archived_site68_stencils'
                mt.stage='reuse sealed site68 inputs'
                mt.inc(len(U0)+len(U1)+len(U2)+len(F2))
            else:
                def product(om,im):
                    v=q(n,r,u,ma,om)
                    native=list(v.items())
                    moving=[[k,str(x)] for k,x in native]
                    z={}
                    label=f'{om},{im}'
                    obj=[moving,0,z]
                    active['parts'][label]=obj
                    for k,x in native:
                        rr,uu,mm=k
                        mt.stage=('mixed-support inner factor',i,label,obj[1],k)
                        wr=q(n+2*om,rr,uu,mm,im)
                        mt.inc(len(wr))
                        accum(z,x,wr)
                        obj[1]+=1
                    return z
                U0=product(0,0).copy()
                accum(U0,1,product(1,-1))
                accum(U0,1,product(-1,1))
                U1=product(0,1).copy()
                accum(U1,1,product(1,0))
                sp=a.out.with_name(a.out.stem+f'-site{i}-valuation01.json.gz')
                doc['complete_artifacts'][i]=gzwrite(sp,dict(target=site,
                        valuation2_receipt=item['artifact']['sha256'],input_valuation0=mpack(U0),
                        input_valuation1=mpack(U1),**rs0))
            checkpoint()
            mt.part='full_sparse_physical_contraction'
            p00,p01=V.pre_d(U0,0),V.pre_d(U0,1)
            p10,p11=V.pre_d(U1,0),V.pre_d(U1,1)
            p21=V.pre_d(U2,1)
            terms={}
            if i==68:
                terms['auxiliary_section']=list(map(F,archived['physical']['auxiliary_section']))
                active['physical']['auxiliary_section']=archived['physical']['auxiliary_section']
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
        doc['remaining_prepriced_sites']=[i for _,i in plan[len(doc['rows'])-69:]]
        checkpoint()

if __name__=='__main__':
    main()
