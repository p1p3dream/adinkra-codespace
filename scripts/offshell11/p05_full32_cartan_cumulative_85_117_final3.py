#!/usr/bin/env python3
"""Read the last three genuine constant sites with both literal operators."""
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
from p05_full32_cartan_85_joint_low_augmentation_audit import rank

R,K,V,LC,P,E,S,C,W,L,J,M,cl,A,H=Y.R,Y.K,Y.V,Y.LC,Y.P,Y.E,Y.S,Y.C,Y.W,Y.L,Y.J,Y.M,Y.cl,Y.A,Y.H
FB=R.FB
put,accum=M.put,M.accum
mpack,gzwrite=R.mpack,R.gzwrite
CARRY='f66022406c82eae705304dfb1808f21cb69de160c291e0e66a92933f6cfff0de'
AD_PRICE='65de8e54407863d50f140115b0657ec850c5fb409f69bbaf624a35386f0379ce'
N=125


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    start=monotonic()
    carry=E.hash_check('p05_full32_cartan_cumulative_85_117_singletons_site111-20261204.json',CARRY)
    prior113=E.hash_check('p05_full32_cartan_cumulative_85_117_singletons_site102-20261204.json',carry['carry_receipt'])
    prior105=E.hash_check('p05_full32_cartan_cumulative_85_117_singletons_site96-20261204.json',prior113['carry_receipt'])
    prior99=E.hash_check('p05_full32_cartan_cumulative_85_117_singletons_site91-20261204.json',prior105['carry_receipt'])
    assert carry['rows'][:113]==prior113['rows'] and prior113['rows'][:105]==prior105['rows']
    assert prior105['rows'][:99]==prior99['rows']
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
    assert len(carry['rows'])==119
    ids=list(map(tuple,carry['column_ids']))
    assert len(ids)==len(set(ids))==N and ids[-2:]==[('pole',0),('pole',1)]
    comp=carry['linear_comparison']
    assert comp['rank']==comp['augmented_rank']==118 and len(comp['homogeneous_kernel_sparse'])==7
    assert oldcarry['self_reflected_input_normalization']=='G(w), not (1+J)G(w)'
    linked={int(r):tuple(pair) for r,pair in carry['ordered_count9_banks'].items()}
    assert linked[1][1]['sha256']=='31f75d17a7f1b87c2534e9a22cea9b1bad54f83f56c234f8c94be890557ce312'
    assert linked[2][1]['sha256']=='9992dd7e4ef7182424945d39c85875e511c8d92ddc96f222a23fb35ce8e6de38'
    manifest=prior85['unpriced_constant_manifest']
    full=[row['singleton_row_index'] for row in manifest['with_singleton_rows']]
    assert full==list(range(82,104))+list(range(105,117))
    assert not carry['remaining_singleton_sites'] and not carry['gate_decided']
    assert {r['linear_row_index'] for r in carry['rows'] if r['order']==0}=={
        i for i,row in enumerate(base['rows']) if row['target_coordinate'][0]==5}
    chart=base['target_evaluation_sites']
    target_matrix=base['target_evaluation_matrix']
    assert base['target_basis_meta']['ideal']==16
    assert len(chart)==len(target_matrix)==len({tuple((r,u,tuple(w))) for r,u,w in chart})==16
    assert all(len(row)==16 for row in target_matrix) and rank([list(map(F,row)) for row in target_matrix])==16
    plan=list(enumerate(carry['held_without_singleton_rows'],13))
    assert len(plan)==3
    assert [site for i,site in plan]==manifest['without_singleton_rows']==[[5,*x] for x in chart[13:]]
    assert all(site[:3]==[5,0,61] and site not in [r['target_coordinate'] for r in base['rows']] for i,site in plan)
    mt=A.LiveMeter()
    active=None
    doc=dict(schema='p05-cumulative-85-117-three-unbacked-constant-v1',
        carry_receipt=CARRY,base_receipt=carry['base_receipt'],pricing_receipt=carry['pricing_receipt'],
        ordered_count9_banks=linked,shared_input_sources=carry['shared_input_sources'],
        final_three_plan=plan,rows=carry['rows'].copy(),column_ids=ids,
        linear_comparison=comp,gate_decided=False,complete_artifacts={},valuation2_artifacts={},
        literal_linear_artifacts={},inherited_homogeneous_directions=7,
        inherited_affine_projection=[],no_source_bank_or_prefix_replay=True,
        target_dual_binding=dict(base_receipt=carry['base_receipt'],rank=16,size=16,
            final_rows=[dict(index=i,target_coordinate=site,evaluation_vector=target_matrix[i]) for i,site in plan]),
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

        origin=list(map(F,comp['particular']))
        index={k:j for j,k in enumerate(ids)}
        inherited=[]
        for sparse in comp['homogeneous_kernel_sparse']:
            v=[F(0)]*N
            for k,x in sparse:
                v[index[tuple(k)]]=F(x)
            inherited.append(v)
        assert len(inherited)==rank(inherited)==7
        normal_bank={n:list(map(W.normal,banks[n])) for n in (3,5)}
        def direct_normal(Y,n):
            out=[F(0)]*len(banks[n])
            for (r,u,m),c in Y.items():
                k=r,u,C.mask_word(m)
                mt.inc(len(out))
                for j,z in enumerate(normal_bank[n]):
                    out[j]+=c*z.get(k,0)
            return out

        for i,site in plan:
            n,r,u,m=site
            assert n==5
            ma=sum(1<<j for j in m)
            active=dict(site=site,old_id=i,parts={},physical={},physical_progress={})
            before=mt.work
            mt.part='literal_linear_A85'
            mt.stage=('linear A85 covectors at exact final-three site',i,site)
            Y0,Y1=(q(n,r,u,ma,k) for k in (0,1))
            F0,F1,F2a=V.pre_d(Y0,0),V.pre_d(Y1,0),V.pre_d(Y1,1)
            N0=V.pre_d(Y0,1)
            lt={}
            for name,func,vec,d in (
                    ('linear_count5_direct',dot_rows,F0,5),
                    ('linear_count5_normal',dot_rows,F2a,5),
                    ('linear_count5_section',section,F1,5),
                    ('linear_count7_direct',dot_rows,F1,7),
                    ('linear_aux_section0',section,F0,3),
                    ('linear_aux_section1',section,F2a,3),
                    ('linear_aux_normal',dot_rows,N0,3)):
                lt[name]=func(vec,d,name)
                active['physical'][name]=list(map(str,lt[name]))
                active['physical_progress'].pop(name)
            mt.stage=('literal normal transpose check',i,site)
            assert lt['linear_count5_normal']==direct_normal(Y1,5)
            assert lt['linear_aux_normal']==direct_normal(Y0,3)
            lan={k:x+y-z for k,x,y,z in zip(ids5,lt['linear_count5_direct'],
                                            lt['linear_count5_normal'],lt['linear_count5_section'])}
            lan.update(zip(ids7,lt['linear_count7_direct']))
            aa=[x+y-z for x,y,z in zip(lt['linear_aux_section0'],
                                    lt['linear_aux_section1'],lt['linear_aux_normal'])]
            lan.update({('pole',j):aa[j] for j in (0,1)})
            assert len(lan)==91 and set(ids).difference(lan)=={k for k in ids if k[0]==9}
            linear=[lan.get(k,F(0)) for k in ids]+[-aa[2]]
            sp=a.out.with_name(a.out.stem+f'-chart{i}-linear-a85.json.gz')
            doc['literal_linear_artifacts'][i]=gzwrite(sp,dict(target=site,chart_index=i,
                covector0=mpack(Y0),covector_minus1=mpack(Y1),literal_linear_row=packed(linear),
                components={k:list(map(str,v)) for k,v in lt.items()},
                zero_ids_by_grade=[k for k in ids if k[0]==9],
                independent_normal_transpose_agreement=True))
            checkpoint()
            mt.part='valuation_two_literal_stencils'
            def product(om,im):
                label=f'{om},{im}'
                v=q(n,r,u,ma,om)
                native=list(v.items())
                moving=[[k,str(x)] for k,x in native]
                z={}
                cursor=0
                obj=[moving,cursor,z]
                active['parts'][label]=obj
                for k,x in native[cursor:]:
                    rr,uu,mm=k
                    mt.stage=('outstanding inner factor',i,label,obj[1],k)
                    wr=q(n+2*om,rr,uu,mm,im)
                    mt.inc(len(wr))
                    accum(z,x,wr)
                    obj[1]+=1
                return z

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
            val=[x-32*y for x,y in zip(square,linear)]
            matrix.append(val)
            doc['rows'].append(dict(target_coordinate=site,order=0,linear_row_index=None,target_chart_index=i,literal_a85=packed(linear),
                a85_square=packed(square),**packed(val),stencil_support=[len(U0),len(U1),len(U2)],
                component_vectors=active['physical'],incremental_work=mt.work-before))
            doc['inherited_affine_projection'].append([str(z) for z in [
                *(sum(x*y for x,y in zip(v,val[:-1])) for v in inherited),
                val[-1]-sum(x*y for x,y in zip(origin,val[:-1]))]])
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
        if len(doc['rows'])==122 and not doc['gate_decided']:
            mt.part='positive_order_structural_price_only'
            mt.stage='order plus one target (7,0) preflight; no cochain evaluation'
            doc['constant_and_negative_complete']=True
            ap=E.hash_check('p05_full32_cartan_85_joint_ad_price-20261204.json',AD_PRICE)
            out=[x for x in ap['output_blocks'] if x['count']==7]
            assert [x['r'] for x in out]==list(range(5))
            keys,meta=A.chart(4,7,0,mt)
            assert meta['ideal']==out[0]['odd_domain']==24 and len(keys)==meta['trace_zero_coordinates']
            steps=0
            for rad,spin,sa,sr in L.acts:
                ext={w:A.B.exterior(w,rad) for u,w in keys}
                moves=sum(len(spin[u])+len(ext[w])+bool(4*sa) for u,w in keys)
                mt.inc(moves)
                steps+=moves
            doc['positive_order_structural_price']=dict(order=1,first_target=[7,0],all_count7_blocks=out,
                source_dimension_receipt=AD_PRICE,target_chart=meta,raw_stabilizer_transition_upper=steps,
                literal_positive_target_basis_built=False,positive_physical_rows_read=0,
                remaining_work_not_bounded_by_transition_count=True,
                product_covector_input_orders={
                    0:[[-1,0],[0,-1]],1:[[-1,1],[0,0],[1,-1]],
                    2:[[0,1],[1,0]],3:[[1,1]]},
                product_input_counts=[5,7,9,11],linear_input_orders=[0,1,2])
    except (S.Bound,C.Stop) as ex:
        doc['measured_blocker']=list(ex.args)
        if active is not None:
            for q in active['parts'].values():
                q[-1]=mpack(q[-1])
            for z in active['physical_progress'].values():
                z['accumulator']=list(map(str,z['accumulator']))
            doc['reusable_partial_work']=gzwrite(a.out.with_name(a.out.stem+'-partial.json.gz'),active)
    finally:
        doc['remaining_unbacked_sites']=plan[len(doc['rows'])-119:]
        checkpoint()

if __name__=='__main__':
    main()
