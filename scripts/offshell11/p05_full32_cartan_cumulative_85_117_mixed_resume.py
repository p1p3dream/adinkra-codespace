#!/usr/bin/env python3
"""Resume native site-61 cursor and no other prepriced inputs already read."""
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
CARRY='133344de0811708178f892b7bab2f309be7ff0c7abfaa34631bd4afae34073bd'
PART='99701d4dd7825999d98a04c501a058a01ec777a9ff6e5ba73d58ae07fe46b672'
N=125


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    start=monotonic()
    carry=E.hash_check('p05_full32_cartan_cumulative_85_117_mixed-20261204.json',CARRY)
    oldcarry=E.hash_check('p05_full32_cartan_cumulative_85_117_site104_finish-20261204.json',carry['carry_receipt'])
    assert carry['rows'][:43]==oldcarry['rows']
    assert carry['reusable_partial_work']['sha256']==PART
    price=E.hash_check('p05_full32_cartan_cumulative_85_117_constant-20261204.json',carry['pricing_receipt'])
    base=E.hash_check('p05_full32_cartan_85_joint_constant_r0-20261204.json',carry['base_receipt'])
    old=E.hash_check('p05_full32_cartan_85_joint_constant_r1-20261204.json',base['original_receipt'])
    prev=E.hash_check('p05_full32_cartan_85_joint_constant_r2_from_fixed_bank-20261204.json',old['original_receipt'])
    r3=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',prev['original_receipt'])
    neg=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',r3['original_receipt'])
    r4=E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',neg['original_receipt'])
    assert len(carry['rows'])==53
    ids=list(map(tuple,carry['column_ids']))
    assert len(ids)==len(set(ids))==N and ids[-2:]==[('pole',0),('pole',1)]
    comp=carry['linear_comparison']
    assert comp['rank']==comp['augmented_rank']==52 and len(comp['homogeneous_kernel_sparse'])==73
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
    assert len(plan)==32 and plan[0][1]==61
    assert [i for _,i in plan]==carry['remaining_prepriced_sites']
    prior_stop=carry['measured_blocker'][0][0]
    assert prior_stop==['mixed-support inner factor',61,'0,0',37,[1,111,60862]]
    mt=A.LiveMeter()
    active=None
    doc=dict(schema='p05-cumulative-85-117-prepriced-mixed-native-cursor-resume-v1',
        carry_receipt=CARRY,base_receipt=carry['base_receipt'],pricing_receipt=carry['pricing_receipt'],
        ordered_count9_banks=linked,shared_input_sources=carry['shared_input_sources'],
        metered_preflight_order=plan,rows=carry['rows'].copy(),column_ids=ids,
        linear_comparison=comp,gate_decided=False,complete_artifacts={},
        inherited_homogeneous_directions=73,no_source_stencil_or_prefix_replay=True,
        no_unpriced_or_positive_order_work=True,inherited_partial_receipt=PART,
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
        archived=load(carry['reusable_partial_work'])
        assert archived['old_id']==61 and set(archived['parts'])=={'0,0'}
        oldpart=archived['parts']['0,0']
        assert len(oldpart[0])==57 and oldpart[1]==37 and len(oldpart[2])==659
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
        def section(vector,n):
            out=[F(0)]*len(banks[n])
            for (r,u,m),x in vector.items():
                d0=r-2
                assert d0+16-len(m)==n
                use=groups[n,d0]
                if not use:
                    continue
                wt=tuple(a-b for a,b in zip(cl.sum_weight(m),L.weights[u]))
                h=hh.get((d0,wt),{})
                if h:
                    y=get(n,d0).ev(h,u,m,d0)
                    mt.inc(len(use))
                    for j,v in zip(use,y):
                        out[j]+=v*x
            return out
        @lru_cache(maxsize=65536)
        def field_incidence(n,r,u,m):
            use=groups[n,r]
            mt.inc(len(use))
            return tuple((j,x) for j in use if (x:=banks[n][j].get((r,u,m))))
        def dot_rows(vector,n):
            out=[F(0)]*len(banks[n])
            for (r,u,m),x in vector.items():
                assert r+16-len(m)==n
                use=field_incidence(n,r,u,m)
                mt.inc(len(use))
                for j,v in use:
                    out[j]+=v*x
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
            active=dict(site=site,old_id=i,valuation2_receipt=item['artifact']['sha256'],parts={},physical={})
            before=mt.work
            mt.part='ordered_count9_restrictions'
            mt.stage=('both ordered count9 reads',i,site)
            if i==61:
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
            def product(om,im):
                v=q(n,r,u,ma,om)
                native=list(v.items())
                moving=[[k,str(x)] for k,x in native]
                z={}
                cursor=0
                label=f'{om},{im}'
                if i==61 and (om,im)==(0,0):
                    packed_outer,offset,accumulator=oldpart
                    mv={tuple(k):F(x) for k,x in packed_outer}
                    raw_next=tuple(prior_stop[-1])
                    if (mv!=v or len(native)!=57 or offset!=37
                        or native[offset][0]!=raw_next or len({k for k,x in native[:offset]})!=offset
                        or archived['site']!=site):
                        doc['cursor_ambiguity']=dict(site=i,original_offset=offset,
                              original_first_unread=raw_next,archived_reads_retained=True)
                        raise S.Bound(('native cursor could not be certified',i))
                    body=dict(target=site,outer_native_order=moving,
                        inherited_sorted_terms=packed_outer,processed_keys=[k for k,x in native[:offset]],
                        next_unread=raw_next,zero_based_cursor=offset,
                        partial_accumulator_receipt=PART,partial_accumulator_nnz=len(accumulator),
                        compiler_file_sha256=sha256(Path(ST.__file__).read_bytes()).hexdigest())
                    meta=a.out.with_name(a.out.stem+'-site61-native-cursor.json.gz')
                    doc['native_cursor_certificate']=gzwrite(meta,body)
                    z={tuple(k):F(x) for k,x in accumulator}
                    assert len(z)==659
                    cursor=offset
                    checkpoint()
                obj=[moving,cursor,z]
                active['parts'][label]=obj
                for k,x in native[cursor:]:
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
            tasks=[('auxiliary_section',lambda:section(combine(p00,p11),3)),
                   ('count5_section',lambda:section(combine(p10,p21),5)),
                   ('count7_section',lambda:section(F2,7)),
                   ('auxiliary_normal',lambda:dot_rows(p01,3)),
                   ('count5_direct',lambda:dot_rows(combine(p00,p11),5)),
                   ('count7_direct_including_signed_reflection',lambda:dot_rows(combine(p10,p21,refl),7))]
            for k,t in tasks:
                mt.stage=('full sparse physical term',i,k)
                terms[k]=t()
                active['physical'][k]=list(map(str,terms[k]))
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
            doc['reusable_partial_work']=gzwrite(a.out.with_name(a.out.stem+'-partial.json.gz'),active)
    finally:
        doc['remaining_prepriced_sites']=[i for _,i in plan[len(doc['rows'])-53:]]
        checkpoint()

if __name__=='__main__':
    main()
