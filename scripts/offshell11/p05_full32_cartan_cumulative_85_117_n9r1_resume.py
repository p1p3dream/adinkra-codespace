#!/usr/bin/env python3
"""Finish one (9,1) contraction pivot, the literal plus bank and site 104."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
import gzip
import json
from pathlib import Path
import resource
from time import monotonic

import p05_full32_cartan_cumulative_85_117_n9r1 as R

T,X,H,K,V,LC,P,E,S,C,W,L,J,M,B,cl,A,FB=R.T,R.X,R.H,R.K,R.V,R.LC,R.P,R.E,R.S,R.C,R.W,R.L,R.J,R.M,R.B,R.cl,R.A,R.FB
put,accum=M.put,M.accum
mpack,gzwrite=R.mpack,R.gzwrite
plus=R.plus
CARRY=R.CARRY
CAPSTOP='744c43aaaa327a1667c49d5757d28d539f64111929162a4434a2774a38d9a232'
PART='834c0e1e7aa843b4d35698f4b8654d885b668bf7b062e8c9385fbc8097ef542a'
NC=125


def finish(saved,partial,index,mt,doc,checkpoint):
    """Evaluate candidates on the actual 20 coordinates; transpose only gains."""
    f=M.Coefficients()
    cw,nodes,orb=W.orbit(f)
    con=W.target_rows(f,cw,orb)[1]
    maps=[cl.pc.transpose([dict(v) for v in g]) for g in W.SP]
    ext=[cl.pc.transpose(g) for g in W.MAP]
    polars=[[(i,row[j]) for i,row in enumerate(partial) if row[j]] for j in range(119)]

    @lru_cache(maxsize=65536)
    def exterior(g,m):
        return tuple(B.exterior(m,ext[g]).items())

    def corner(label,u,m):
        r,w=label
        assert r==1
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
    for k,u,m,r,ev in J.rows(con,9,1):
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
        normalized_partial_dimension=35,no_sites_at_or_before_last_pivot=True)
    checkpoint()
    e=M.Echelon()
    pivots=[]
    for i,(k,u,m,ev) in enumerate(queue):
        mt.part='projected_thirty_five_coordinate_scan'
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
            doc['coefficient_contraction_rank']=5+len(pivots)
            checkpoint()
            if len(pivots)==1:
                break
        elif (i+1)%32==0:
            checkpoint()
    if len(pivots)!=1:
        raise S.Bound(('later literal contraction schedule exhausted',len(queue),len(pivots)))
    z=[{int(j):F(x) for j,x in q['on_partial_kernel']} for q in pivots]
    k0,Q=cl.exact_kernel(dict(enumerate(z)),35)
    assert k0==1 and len(Q)==34
    Nk=[[sum(x*y[j] for x,y in zip(v,partial) if x and y[j]) for j in range(119)] for v in Q]
    stack=[{int(j):F(x) for j,x in q['fixed_bank_row']}
           for q in saved['root_pivot_rows']+doc['coefficient_contraction_rows']]
    assert len(stack)==85
    r,red=cl.exact_kernel(dict(enumerate(stack)),119)
    assert r==85 and len(red)==34
    assert all(not sum(x[j]*a for j,a in q.items()) for x in Nk for q in stack)
    db=M.Echelon()
    assert all(db.insert({j:v for j,v in enumerate(x) if v},i) is None for i,x in enumerate(Nk))
    doc['final_coordinate_kernel']=[[str(x) for x in row] for row in Nk]
    doc['thirty_five_coordinate_kernel']=[[str(x) for x in row] for row in Q]
    doc['stacked_exact_rank']=85
    return Nk


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    tick=monotonic()
    saved=E.hash_check('p05_full32_cartan_cumulative_85_117_n9r2_final-20261204.json',CARRY)
    carry=E.hash_check('p05_full32_cartan_cumulative_85_117_constant-20261204.json',saved['pricing_receipt'])
    base=E.hash_check('p05_full32_cartan_85_joint_constant_r0-20261204.json',H.BASE)
    old=E.hash_check('p05_full32_cartan_85_joint_constant_r1-20261204.json',base['original_receipt'])
    prev=E.hash_check('p05_full32_cartan_85_joint_constant_r2_from_fixed_bank-20261204.json',old['original_receipt'])
    r3=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',prev['original_receipt'])
    neg=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',r3['original_receipt'])
    r4=E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',neg['original_receipt'])
    stop=E.hash_check('p05_full32_cartan_cumulative_85_117_n9r1-20261204.json',CAPSTOP)
    pc=E.hash_check('p05_full32_cartan_cumulative_85_117_n9r1_partial_coordinates-20261204.json',PART)
    assert stop['carry_receipt']==CARRY and pc['capped_receipt']==CAPSTOP
    assert len(saved['rows'])==42 and saved['rows'][:30]==carry['rows'] and stop['rows']==saved['rows']
    assert pc['fixed_width']==119 and pc['root_rank']==79 and pc['contraction_rank']==5
    assert pc['fixed_width']==stop['fixed_width'] and pc['exact_fixed_bank_receipt']==stop['fixed_stabilizer_bank']['sha256']
    part=[list(map(F,v)) for v in pc['coordinate_vectors']]
    assert len(part)==35 and all(len(x)==119 for x in part)
    cmp=saved['linear_comparison']
    ids=list(map(tuple,saved['column_ids']))
    assert len(ids)==len(set(ids))==NC and ids[-2:]==[('pole',0),('pole',1)]
    assert cmp['rank']==cmp['augmented_rank']==41 and len(cmp['homogeneous_kernel_sparse'])==84
    labels9=[k for k in ids if k[0]==9]
    labels91=[k for k in labels9 if k[1]==1]
    labels92=[k for k in labels9 if k[1]==2]
    assert labels91==[(9,1,i) for i in range(17)] and labels92==[(9,2,i) for i in range(17)]
    requested=104
    item=carry['priced_sites'][str(requested)]
    assert item['site']==base['rows'][requested]['target_coordinate'] and item['site'][:2]==[5,0]
    assert set(map(tuple,item['unresolved_count9_ids']))==set(labels9)
    mt=A.LiveMeter()
    active=None
    doc=dict(schema='p05-cumulative-85-117-9r1-resume-self-plus-and-site104-v1',carry_receipt=CARRY,
        cap_receipt=CAPSTOP,inherited_partial_receipt=PART,
        fixed_stabilizer_bank=stop['fixed_stabilizer_bank'],root_pivot_rows=stop['root_pivot_rows'],
        coefficient_contraction_rows=stop['coefficient_contraction_rows'],
        coefficient_contraction_rank=5,no_source_or_root_rebuild=True,
        pricing_receipt=saved['pricing_receipt'],base_receipt=H.BASE,rows=saved['rows'].copy(),
        column_ids=ids,linear_comparison=cmp,source_basis_checkpoints=saved['source_basis_checkpoints'],
        requested_site=[requested,item['site']],n9r2_existing_bank=saved['ordered_source_bank'],
        expected_uncontracted=[62,22,40],expected_contraction_rank=6,
        expected_ordered_plus_columns=17,stage='read_fixed_partial_35',global_root_rank=79,
        gate_decided=False,preflight={},inherited_homogeneous_directions=84,
        no_prefix_or_previous_valuation2_replay=True,no_9r2_rebuild_or_positive_order=True)
    def checkpoint():
        K.commit(a.out,doc | dict(cost_by_stage=dict(mt.buckets),metered_total=mt.work,
                   elapsed=monotonic()-tick,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
    checkpoint()
    try:
        meta=stop['fixed_stabilizer_bank']
        raw=(P/meta['file']).read_bytes()
        assert sha256(raw).hexdigest()==meta['sha256']
        fixed=[{(u,tuple(m)):F(x) for (r,u,m),x in v}
               for v in json.loads(gzip.decompress(raw))['columns']]
        assert len(fixed)==119 and all(fixed)
        index91=FB.index_bank(fixed,mt)
        doc['fixed_width']=119
        doc['target_root_rank']=79
        doc['stage']='one_missing_projected_contraction'
        checkpoint()
        Q=finish(stop,part,index91,mt,doc,checkpoint)
        roots=[{int(j):F(x) for j,x in q['fixed_bank_row']} for q in stop['root_pivot_rows']]
        keys,_=A.chart(3,9,1,mt)
        free=[keys[j] for j in meta['normalized_free_coordinates']]
        assert len(Q)==34
        doc['stage']='literal_plus_involution'
        checkpoint()
        plus91=plus(fixed,free,Q,roots,doc,mt,checkpoint,a.out)
        op=a.out.with_name(a.out.stem+'-plus-coordinates.json.gz')
        doc['ordered_plus_source_bank']=gzwrite(op,dict(count=9,r=1,columns=doc['signed_plus_basis'],
            column_ids=labels91,fixed_bank_receipt=doc['fixed_stabilizer_bank']['sha256'],
            normalization='G(w)',root_rank=len(roots),contraction_rank=6,signed_plus_dimension=17))
        doc['stage']='ordered_plus_complete'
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
                put(R,put_key,c*sg*(-1)**u.bit_count())
            return R

        def physical(U0,U1,U2,f2,reads):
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
            out.update(reads)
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

        def load(meta):
            b=(P/meta['file']).read_bytes()
            assert sha256(b).hexdigest()==meta['sha256']
            return json.loads(gzip.decompress(b))
        rb=load(saved['ordered_source_bank'])
        rf=load(saved['fixed_stabilizer_bank'])
        assert rb['fixed_bank_receipt']==saved['fixed_stabilizer_bank']['sha256']
        assert rb['column_ids']==list(map(list,labels92))
        old_fixed=[{(u,tuple(m)):F(x) for (r,u,m),x in col} for col in rf['columns']]
        ii=FB.index_bank(old_fixed,mt)
        rbasis=[list(map(F,v)) for v in rb['columns']]
        site=item['site']
        n,r,u,m=site
        v2=load(item['artifact'])
        assert v2['target']==site
        U2={tuple(k):F(x) for k,x in v2['input_valuation2']}
        F2={(r,u,tuple(w)):F(x) for (r,u,w),x in v2['d0_pullback']}
        mt.part='site104_ordered_count9_restrictions'
        mt.stage='saved site104 functional on ordered 9r1 plus and 9r2'
        def restrict(di,sz,basis,d0):
            tmp=[F(0)]*sz
            for (r0,u0,m0),x in F2.items():
                if r0!=d0:
                    continue
                entries=di.get((u0,m0),())
                mt.inc(len(entries))
                for j,y in entries:
                    tmp[j]+=x*y
            vals=[]
            for w in basis:
                mt.inc(sum(bool(x) for x in w))
                vals.append(sum(x*y for x,y in zip(w,tmp) if x and y))
            return tmp,vals
        f91,v91=restrict(index91,len(fixed),plus91,1)
        f92,v92=restrict(ii,113,rbasis,2)
        art=a.out.with_name(a.out.stem+'-site104-ordered-reads.json.gz')
        doc['site104_restrictions']=gzwrite(art,dict(target=site,
             valuation2_receipt=item['artifact']['sha256'],ordered_9r1_read=list(map(str,v91)),
             ordered_9r2_read=list(map(str,v92)),fixed91_read=list(map(str,f91)),
             fixed92_read=list(map(str,f92))))
        checkpoint()
        mt.part='new_valuation01_stencils'
        ma=sum(1<<j for j in m)
        active=dict(site=site,old_id=requested,source_valuation2_receipt=item['artifact']['sha256'],parts={})
        def product(om,im):
            out={}
            z=q(n,r,u,ma,om)
            label=f'{om},{im}'
            obj=[mpack(z),0,out]
            active['parts'][label]=obj
            for (rr,uu,mm),c in z.items():
                mt.stage=('site104 inner factor',label,obj[1],rr,uu,mm)
                wr=q(n+2*om,rr,uu,mm,im)
                mt.inc(len(wr))
                accum(out,c,wr)
                obj[1]+=1
            return out
        U0=product(0,0).copy()
        accum(U0,1,product(1,-1))
        accum(U0,1,product(-1,1))
        U1=product(0,1).copy()
        accum(U1,1,product(1,0))
        art=a.out.with_name(a.out.stem+'-site104-valuation01.json.gz')
        doc['site104_stencils']=gzwrite(art,dict(target=site,input_valuation0=mpack(U0),
                              input_valuation1=mpack(U1),valuation2_receipt=item['artifact']['sha256']))
        checkpoint()
        mt.part='literal_site104_physical_contraction'
        mt.stage=('complete site104 row',site)
        reads=dict(zip(labels91,v91))|dict(zip(labels92,v92))
        sq=physical(U0,U1,U2,F2,reads)
        row=[v-32*x for v,x in zip(sq,unpack(base['rows'][requested]))]
        doc['rows'].append(dict(target_coordinate=site,order=0,linear_row_index=requested,
             a85_square=packed(sq),**packed(row),stencil_support=[len(U0),len(U1),len(U2)]))
        mat.append(row)
        comp=K.kernel_ids(mat,ids)
        doc['linear_comparison']=comp
        if comp['rank']<comp['augmented_rank']:
            left={j:{i:v[j] for i,v in enumerate(mat) if v[j]} for j in range(NC)}
            _,ker=cl.exact_kernel(left,len(mat))
            v=next(q for q in ker if sum(c*w[-1] for c,w in zip(q,mat)))
            y=[sum(c*w[j] for c,w in zip(v,mat)) for j in range(NC+1)]
            assert not any(y[:-1]) and y[-1]
            doc.update(gate_decided=True,separator=dict(coefficients=v,target=str(y[-1]),
                                                        all_125_columns_checked=True))
        active=None
        doc['stage']='complete_site104'
        checkpoint()
    except (S.Bound,C.Stop) as ex:
        doc['measured_blocker']=list(ex.args)
        if active is not None:
            for z in active['parts'].values():
                z[-1]=mpack(z[-1])
            doc['reusable_partial_stencils']=gzwrite(a.out.with_name(a.out.stem+'-partial.json.gz'),active)
    finally:
        checkpoint()

if __name__=='__main__':
    main()
