#!/usr/bin/env python3
"""Resume (9,2) on the saved 20-coordinate kernel and finish supported rows."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import gzip
from hashlib import sha256
import json
import resource
from time import monotonic

import p05_full32_cartan_cumulative_85_117_n9r2 as Y

X,H,K,V,LC,P,E,S,C,W,L,J,M,B,cl,A,FB=(Y.X,Y.H,Y.K,Y.V,Y.LC,Y.P,Y.E,Y.S,Y.C,Y.W,Y.L,Y.J,Y.M,Y.B,Y.cl,Y.A,Y.FB)
put,accum=M.put,M.accum
mpack,gzwrite=Y.mpack,Y.gzwrite
CAPSTOP='10639abab29532d2e0efb02ab3c81f2a6065963c6e276415b4c02fc326b5c9ce'
PART='2afb5b7384a789bc32ff7cbcc836b7967e9a112ab7d50ca89c1a47d063df7d57'
NC=125


def finish(saved,partial,index,mt,doc,checkpoint):
    """Evaluate candidates on the actual 20 coordinates; transpose only gains."""
    f=M.Coefficients()
    cw,nodes,orb=W.orbit(f)
    con=W.target_rows(f,cw,orb)[1]
    maps=[cl.pc.transpose([dict(v) for v in g]) for g in W.SP]
    ext=[cl.pc.transpose(g) for g in W.MAP]
    polars=[[(i,row[j]) for i,row in enumerate(partial) if row[j]] for j in range(113)]

    @lru_cache(maxsize=65536)
    def exterior(g,m):
        return tuple(B.exterior(m,ext[g]).items())

    def corner(label,u,m):
        r,w=label
        assert r==2
        return tuple(a-b for a,b in zip(cl.sum_weight(m),L.weights[u]))==w

    @lru_cache(maxsize=85000)
    def sample(j,u,m):
        p,g=nodes[j]
        q={}
        if p is None:
            if not corner(g,u,m):
                return q
            for k,x in index.get((u,m),()):
                mt.inc(len(polars[k]))
                for i,y in polars[k]:
                    put(q,i,x*y)
        else:
            ls=maps[g][u]
            es=exterior(g,m)
            mt.inc(len(ls)+len(es))
            for vv,c in ls.items():
                r=sample(p,vv,m)
                mt.inc(len(r))
                accum(q,c,r)
            for mm,c in es:
                r=sample(p,u,mm)
                mt.inc(len(r))
                accum(q,c,r)
        return q

    @lru_cache(maxsize=35000)
    def transpose(j,u,m):
        p,g=nodes[j]
        q={}
        if p is None:
            if corner(g,u,m):
                q[u,m]=F(1)
        else:
            ls=maps[g][u]
            es=exterior(g,m)
            mt.inc(len(ls)+len(es))
            for vv,c in ls.items():
                r=transpose(p,vv,m)
                mt.inc(len(r))
                accum(q,c,r)
            for mm,c in es:
                r=transpose(p,u,mm)
                mt.inc(len(r))
                accum(q,c,r)
        return q

    def read(aux,ev,u,m):
        q={}
        mt.inc(len(ev))
        for j,c in ev.items():
            t=aux(j,u,m)
            mt.inc(len(t))
            accum(q,c,t)
        return q

    # Start strictly past the saved last pivot and take fresh coefficient
    # blocks first. A round of spaced literal sites avoids a deep zero scan.
    last=saved['coefficient_contraction_rows'][-1]['coordinate']
    last=(tuple(last[0]),last[1],tuple(last[2]))
    blocks={}
    passed=False
    for k,u,m,r,ev in J.rows(con,9,2):
        if not passed:
            passed=(k,u,m)==last
            continue
        blocks.setdefault(k,[]).append((k,u,m,ev))
    assert passed and len(blocks)>1
    same=blocks.pop(last[0],[])
    ordered=sorted(blocks,key=lambda k:(len(blocks[k][0][3]),list(blocks).index(k)))
    queue=[]
    visited=set()
    for frac in (0,2,3,1,4):
        for k in ordered:
            g=blocks[k]
            i=(len(g)-1)*frac//4
            token=(k,i)
            if token not in visited:
                visited.add(token)
                queue.append(g[i])
    for k in ordered:
        queue.extend(x for i,x in enumerate(blocks[k]) if (k,i) not in visited)
    queue.extend(same)
    assert len(queue)==len({(k,u,m) for k,u,m,ev in queue})
    mt.part='structural_candidate_order'
    mt.stage='candidate order after saved pivot'
    mt.inc(len(queue))
    doc['candidate_preflight']=dict(last_saved_pivot=last,fresh_coefficient_blocks=len(ordered),
        later_sites=len(queue),last_block_tail_sites=len(same),
        normalized_partial_dimension=20,no_sites_at_or_before_last_pivot=True)
    checkpoint()
    e=M.Echelon()
    pivots=[]
    for i,(k,u,m,ev) in enumerate(queue):
        mt.part='projected_twenty_coordinate_scan'
        mt.stage=('projected contraction candidate',i,k,u,m)
        doc['inflight_candidate']=[i,k,u,m]
        q=read(sample,ev,u,m)
        doc['last_completed_candidate']=[i,k,u,m]
        if e.insert(q,len(pivots)) is None:
            mt.part='new_pivot_literal_transpose'
            mt.stage=('full transpose of candidate gain',i,k,u,m)
            dual=read(transpose,ev,u,m)
            z={}
            for site,c in dual.items():
                members=index.get(site,())
                mt.inc(len(members))
                for j,x in members:
                    put(z,j,c*x)
            verify={}
            for j,x in z.items():
                mt.inc(len(polars[j]))
                for jj,y in polars[j]:
                    put(verify,jj,x*y)
            assert verify==q
            pivots.append(dict(coordinate=(k,u,m),cursor=i,fixed_bank_row=M.packed(z),
                               on_partial_kernel=M.packed(q),literal_leaf_dual=mpack(dual)))
            doc['new_contraction_rows']=pivots
            doc['coefficient_contraction_rows']=saved['coefficient_contraction_rows']+pivots
            doc['coefficient_contraction_rank']=18+len(pivots)
            checkpoint()
            if len(pivots)==3:
                break
        elif (i+1)%32==0:
            checkpoint()
    if len(pivots)!=3:
        raise S.Bound(('later literal contraction schedule exhausted',len(queue),len(pivots)))
    z=[{int(j):F(x) for j,x in q['on_partial_kernel']} for q in pivots]
    k0,Q=cl.exact_kernel(dict(enumerate(z)),20)
    assert k0==3 and len(Q)==17
    Nk=[[sum(x*y[j] for x,y in zip(v,partial) if x and y[j]) for j in range(113)] for v in Q]
    stack=[{int(j):F(x) for j,x in q['fixed_bank_row']}
           for q in saved['root_pivot_rows']+doc['coefficient_contraction_rows']]
    assert len(stack)==96
    r,red=cl.exact_kernel(dict(enumerate(stack)),113)
    assert r==96 and len(red)==17
    assert all(not sum(x[j]*a for j,a in q.items()) for x in Nk for q in stack)
    db=M.Echelon()
    assert all(db.insert({j:v for j,v in enumerate(x) if v},i) is None for i,x in enumerate(Nk))
    doc['final_coordinate_kernel']=[[str(x) for x in row] for row in Nk]
    doc['twenty_coordinate_kernel']=[[str(x) for x in row] for row in Q]
    doc['stacked_exact_rank']=96
    return Nk


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    tick=monotonic()
    saved=E.hash_check('p05_full32_cartan_cumulative_85_117_n9r2-20261204.json',CAPSTOP)
    pc=E.hash_check('p05_full32_cartan_cumulative_85_117_n9r2_partial_coordinates-20261204.json',PART)
    carry=E.hash_check('p05_full32_cartan_cumulative_85_117_constant-20261204.json',Y.CARRY)
    base=E.hash_check('p05_full32_cartan_85_joint_constant_r0-20261204.json',H.BASE)
    old=E.hash_check('p05_full32_cartan_85_joint_constant_r1-20261204.json',base['original_receipt'])
    prev=E.hash_check('p05_full32_cartan_85_joint_constant_r2_from_fixed_bank-20261204.json',old['original_receipt'])
    rr=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',prev['original_receipt'])
    neg=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',rr['original_receipt'])
    r4=E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',neg['original_receipt'])
    assert saved['carry_receipt']==Y.CARRY and saved['rows']==carry['rows'] and len(carry['rows'])==30
    assert pc['capped_receipt']==CAPSTOP and pc['fixed_width']==113 and pc['partial_nullity']==20
    assert pc['contraction_rank']==18 and pc['root_rank']==75
    assert pc['exact_fixed_bank_receipt']==saved['fixed_stabilizer_bank']['sha256']
    part=[list(map(F,v)) for v in pc['coordinate_vectors']]
    comp=carry['linear_comparison']
    assert comp['rank']==comp['augmented_rank']==29 and len(comp['homogeneous_kernel_sparse'])==96
    ids=list(map(tuple,carry['column_ids']))
    ix={k:i for i,k in enumerate(ids)}
    assert len(ids)==len(ix)==NC and ids[-2:]==[('pole',0),('pole',1)]
    labels9=[k for k in ids if k[:2]==(9,2)]
    plans=[(int(i),row) for i,row in carry['priced_sites'].items()
           if row['unresolved_count9_ids']==list(map(list,labels9))]
    plans.sort()
    assert [i for i,_ in plans]==saved['supported_site_order']==list(range(26,37))+[48]
    mt=A.LiveMeter()
    doc={k:saved[k] for k in ('base_receipt','carry_receipt','column_ids','source_basis_checkpoints',
        'fixed_stabilizer_bank','root_pivot_rows','global_root_rank','coefficient_contraction_rank',
        'coefficient_contraction_rows','expected_contraction_rank','supported_site_order')}
    doc.update(schema='p05-cumulative-85-117-9r2-three-pivot-continuation-v1',cap_receipt=CAPSTOP,
        inherited_partial_receipt=PART,rows=carry['rows'].copy(),linear_comparison=comp,
        new_stencils={},stage='read_fixed_bank_and_partial_20',gate_decided=False,preflight={},
        no_fixed_bank_reconstruction=True,no_root_replay=True,no_old_valuation2_stencil_replay=True,
        no_count9r1_build=True,no_negative_or_prefix_replay=True,
        no_constant_site82_or104_restart=True)
    active=None
    def checkpoint():
        doc.update(metered_total=mt.work,cost_by_stage=dict(mt.buckets),
                   elapsed=monotonic()-tick,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        K.commit(a.out,doc)
    checkpoint()
    try:
        meta=saved['fixed_stabilizer_bank']
        raw=(P/meta['file']).read_bytes()
        assert sha256(raw).hexdigest()==meta['sha256']
        fixed=[{(u,tuple(m)):F(x) for (r,u,m),x in row}
               for row in json.loads(gzip.decompress(raw))['columns']]
        assert len(fixed)==113 and all(fixed)
        key=FB.index_bank(fixed,mt)
        doc['stage']='projected_new_contraction_pivots'
        checkpoint()
        Nk=finish(saved,part,key,mt,doc,checkpoint)
        zpath=a.out.with_name(a.out.stem+'-ordered-source-coordinates.json.gz')
        doc['ordered_source_bank']=gzwrite(zpath,dict(count=9,r=2,columns=doc['final_coordinate_kernel'],
                column_ids=labels9,fixed_bank_receipt=meta['sha256'],root_rank=75,contraction_rank=21,
                inherited_partial_receipt=PART))
        doc['stage']='ordered_source_complete_restrict_without_expansion'
        checkpoint()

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
        mat=list(map(unpack,carry['rows']))
        q=X.X.compiler(mt)
        for old_id,item in plans:
            site=item['site']
            assert site==base['rows'][old_id]['target_coordinate']
            n,r,u,m=site
            assert n==5
            mt.stage=('read saved valuation2 stencil',old_id)
            src=item['artifact']
            raw=(P/src['file']).read_bytes()
            assert sha256(raw).hexdigest()==src['sha256']
            src0=json.loads(gzip.decompress(raw))
            assert src0['target']==site
            U2={tuple(k):F(x) for k,x in src0['input_valuation2']}
            F2={(r,u,tuple(w)):F(x) for (r,u,w),x in src0['d0_pullback']}
            assert not any(r==1 for r,u,w in F2)
            mt.part='literal_9r2_row_restrictions'
            n9_fixed=[F(0)]*len(fixed)
            for (r0,u0,m0),x in F2.items():
                if r0!=2:
                    continue
                members=key.get((u0,m0),())
                mt.inc(len(members))
                for j,c in members:
                    n9_fixed[j]+=x*c
            n9=[]
            for row in Nk:
                mt.inc(sum(bool(x) for x in row))
                n9.append(sum(a*v for a,v in zip(row,n9_fixed) if a and v))
            # Only missing valuation-zero and valuation-one stencils are built.
            mt.part='new_valuation01_stencils'
            ma=sum(1<<j for j in m)
            active=dict(site=site,old_id=old_id,valuation2_sha256=src['sha256'],parts={})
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
            mt.part='full_sparse_row_contraction'
            mt.stage=('constant row',old_id,site)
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
        doc['complete_12_site_sweep']=len(doc['rows'])==42
    except (S.Bound,C.Stop) as ex:
        doc['measured_blocker']=list(ex.args)
        if active is not None:
            for v in active['parts'].values():
                v[-1]=mpack(v[-1])
            doc['reusable_partial_stencils']=gzwrite(a.out.with_name(a.out.stem+'-partial.json.gz'),active)
    finally:
        doc['remaining_supported_sites']=doc['supported_site_order'][len(doc['rows'])-30:]
        checkpoint()

if __name__=='__main__':
    main()
