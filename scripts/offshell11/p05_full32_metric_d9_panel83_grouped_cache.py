#!/usr/bin/env python3
"""Inventory bound final-axis candidates, then run a small distinct batch."""
from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import (
    DOC,A,B,N,P,Q,J,B8,WeylFrame,weyl,projection_form,load,Dual,Budget,inputs,
    graph,fold,compress,measure,build_masks,fused,literal_check,ERRORS)
from p05_full32_metric_d9_panel83_weyl_scalar_preflight import FROZEN
from p05_full32_metric_d9_schur_continuation import mix
from p05_full32_metric_b8_two_form_pilot import bivector_weyl

T='symmetric_traceless'
F='two_form'
S='scalar'
R83='f365753bdd06f96ea1ebe5986fbc7fbc094b2c38c2f1d786d3e679fd96d5c0de'
ZERO221=(T,'22100',0,3,'full')
HIST=('genuine_first_disjoint_panel','genuine_second_disjoint_panel','genuine_panel64_carry_blocker',
      'genuine_panel68_joint','genuine_panel72_joint','genuine_panel76_joint','genuine_panel80_joint',
      'materialized_76_carry','genuine_panel80_direct_completion','genuine_panel81_three_rows')


def d9(x,ext='.json'):
    return DOC/f'p05_full32_metric_d9_genuine_{x}-20261203{ext}'


@lru_cache(None)
def sha(p):
    return N.W.digest(p)


def join(raw):
    boards=[]
    def put(k,i,v):
        if v is None or not 42<=i<84:return 0
        q=raw.setdefault(tuple(k),[None]*42)
        a=q[i-42]
        assert a is None or a==v,(k,i,a,v)
        q[i-42]=v
        return int(a is None)
    for n in HIST:
        p=DOC/f'p05_full32_metric_d9_{n}-20261203-ledger.json'
        bound=A.load(p)
        raw_reads=[(k,i,v) for k,vals in bound.get('raw_cache',[]) for i,v in enumerate(vals,42)]
        for group in ('literal_cells','inferred_from_weighted_groups','measured_cells'):
            raw_reads.extend((t['id'],t['row'],t['value']) for t in bound.get(group,[]))
        for group in ('literal_reads','new_prefix_reads'):
            for t in bound.get(group,[]):
                if 'rows' in t:raw_reads.extend((t['id'],i,v) for i,v in zip(t['rows'],t['values'],strict=True))
                elif 'row' in t:raw_reads.append((t['id'],t['row'],t['value']))
        gain=sum(put(k,i,v) for k,i,v in raw_reads)
        boards.append(dict(file=p.name,sha256=sha(p),read_records=len(raw_reads),new_cells=gain))
    p=d9('panel81_radical_shared','-radical.json')
    z=A.load(p)
    for t in z['results']:assert t['natural']==[0]*3
    k=[(z['id'],i,v) for z in z['results'] for i,v in enumerate(z['raw'],42)]
    boards.append(dict(file=p.name,sha256=sha(p),read_records=len(k),new_cells=sum(put(a,i,v) for a,i,v in k)))
    return boards


def proof_inventory():
    """Sealed archives only, including all highest copies even if top-unread."""
    hs={}
    for typ,kind in [(T,'traceless_block'),(T,'traceless_slices'),(T,'traceless_shared'),
                     (F,'two_form_continue'),(F,'two_form_promote'),(F,'two_form_pilot')]:
        p=DOC/f'p05_full32_metric_b8_{kind}-20261203.json'
        q=A.load(p)
        for b in q.get('blocks',[q]):
            h=b['weight'] if 'blocks' in q else b['type']
            ss=b['proof'] if 'proof' in b else b['highest']
            a,c=(ss[k] for k in (('E','R') if typ==T else ('left','right')))
            ids=dict(left=a['output_sha256'],right=c['output_sha256'],left_rank=a['rank'],right_rank=c['rank'],
                     left_minor=a['minor'],right_minor=c['minor'],left_size=a['weight_size'],right_size=c['weight_size'],
                     left_count=a['highest_multiplicity'],right_count=c['highest_multiplicity'])
            if (typ,h) in hs:
                assert all(hs[typ,h][k]==v for k,v in ids.items())
                continue
            ek=a['output_sha256'];rk=c['output_sha256']
            ff=next((x for x in Path('/tmp').glob(f'p05*/{h}/E-highest.out')
                       if sha(x)==ek and x.with_name('R-highest.out').exists()
                       and sha(x.with_name('R-highest.out'))==rk),None)
            hs[typ,h]=dict(**ids,reference=p.name,reference_sha256=sha(p),binding_available=ff is not None)
    p=DOC/'p05_full32_metric_b8_scalar_block-20261203.json'
    for b in Q.DATA['modular_top']['scalar_top_blocks']:
        h=''.join(map(str,b['highest_weight']))
        a,c=(b['stats'][j] for j in ('highest_exterior','highest_polynomial_spectator'))
        def found(i,q):
            name=f'{i}-{h}-highest.out'
            return any(sha(f)==q['output_sha256'] for f in Path('/tmp').glob(f'p05_metric_b8_scalar*20261203/{name}'))
        hs[S,h]=dict(left=a['output_sha256'],right=c['output_sha256'],left_rank=a['rank'],
                     right_rank=c['rank'],left_minor=a['minor'],right_minor=c['minor'],
                     left_size=a['weight_size'],right_size=c['weight_size'],left_count=a['highest_multiplicity'],
                     right_count=c['highest_multiplicity'],reference=p.name,reference_sha256=sha(p),
                     binding_available=found('E',a) and found('R',c))
    return hs


def preparation(pp,w,h):
    z,src=compress(fold(pp,w,0),h,emit=True,nrows=1,work_cap=Q.CAP)
    pk=[(0,w,w,dict(q),dict(e[0]),()) for w,q,e in src]
    return z,pk


def scalar_measure(f,plan,pk,g,lo,rights,ids,pread,a,save,dots):
    c=Budget(pread)
    a.update(mask_progress={},fused_progress={},reads=[])
    try:
        m,cond,proof=build_masks(f,plan,pk,g,c,a['mask_progress'])
        v,n=fused(f,plan,pk,lo,g,m,cond,c,a['fused_progress'])
        a['masks']=proof
        if not v:
            a['values']=[0]*len(ids)
            return
        a['literal_branch']=literal_check(f,plan,pk,lo,g[0],v,n,c)
        assert a['literal_branch']['compared_nonzero']
        dots.write_text(json.dumps([(*k,w) for k,w in sorted(v.items())],separators=(',',':'))+'\n')
        a['literal_dot_table']=sha(dots)
        for u,k in zip(rights,ids,strict=True):
            b,proof=Q.scalar_right(f,plan,u,pk,Q.CAP-c.used)
            c.meter('scalar_right_transitions',proof['moves'])
            norm=0
            for a0,c0 in u.items():
                ps=[f.geo['weyl_spin'][i] for i in a0]
                from math import prod
                t=(*sorted(i for i,d in ps[:3]),ps[-1][0])
                kk,cc=f.F.Rdual(t)
                norm+=c0*prod(d for _,d in ps)*cc*u.get(kk,0)
            assert norm*proof['norm_inverse']%P==1
            c.meter('scalar_dot_terms',len(v))
            a['reads'].append(dict(id=k,value=sum(x*b.get(j,{}).get(p,0) for (j,p),x in v.items())%P,
                                   norm=norm%P,proof=proof))
        a['values']=[q['value'] for q in a['reads']]
    except ERRORS as e:
        a['blocker']=repr(e)
    finally:
        a.update(charged=c.used,meter=c.note())
        save()


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    st=monotonic()
    p=d9('panel83_scalar_preflight_audit')
    assert sha(p)==R83
    z=A.load(FROZEN.with_suffix('.json'))
    ell=np.array(z['functional'],dtype=np.int64)
    led,_,_,W,r,raw,piv,_,K,ctl=load()
    assert not (ell@K%P).any()
    wanted=(r[2]-np.asarray(z['elimination_coefficients'])@r[:2])%P
    assert wanted==34630 and z['old_unit']==62750
    start_raw=sum(v is not None for q in raw.values() for v in q)
    boards=join(raw)
    ids,ip,top,_=N.top_system()
    tops=[ids[i] for i in ip]
    t0={k:top[:,i] for i,k in enumerate(ids)}
    by_top=dict(zip(tops,range(42),strict=True))
    use=tuple(int(j) for j in np.flatnonzero(ell))
    def missing(k,s=use):
        return tuple(j for j in s if raw.get(k,[None]*42)[j] is None)
    def old(k):
        return int(sum(int(ell[i])*v for i,v in enumerate(raw.get(k,[None]*42)) if v is not None)%P)
    control=tuple(ctl['id'])
    assert not missing(control) and old(control)==0
    out=dict(schema='p05-d9-panel83-grouped-cache-v1',parent=R83,prime=P,old_unit=62750,target=int(wanted),
             functional=ell.tolist(),cap=Q.CAP,cache_history=boards,initial_cells=start_raw,
             joined_cells=sum(v is not None for q in raw.values() for v in q),
             same_axis_control=dict(id=control,weighted_value=old(control),physical_replay=False),
             inventory=[],groups=[],overlap_costs=[],executed=[],complete=[],no_source_top_or_42000_replay=True)
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=x.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');tmp.replace(x.out)
    save()
    retired={ZERO221}
    p0=d9('panel80_matched','-ledger.json')
    p1=d9('panel81_three_rows','-ledger.json')
    assert A.load(p1)['retired_56_direct_two_form']
    direct_family={tuple(k) for k in A.load(p0)['archived_ids']}
    assert len(direct_family)==56 and all(k[0]==F and len(k)==4 for k in direct_family)
    retired.update(direct_family)
    out['retired_direct_two_form']=dict(ids=sorted(direct_family),archives=[sha(p0),sha(p1)])
    for q in A.load(d9('panel81_crosses_weyl'))['tensor_columns']:
        assert q['natural']==[0]*3
        retired.add(tuple(q['id']))
    for n in ('panel81_weyl_crosses',):
        q=A.load(d9(n))
        retired.update(map(tuple,q['ids']))
    # Complete cached columns and known quotient zeros need no new reads.
    catalog=proof_inventory()
    word,_=inputs()
    wl=[word[j+42] for j in use]
    rd=Dual(wl,ell[list(use)][None,:],lambda _:None,check_left=False).reader
    f0,*_=rd.high(S,'21111')
    allpk={'active':Q.packets(f0,True,wl),'radical':Q.packets(f0,False,wl),
           'direct':N.E.packets(f0,wl)}
    allpk['full']=allpk['active']+allpk['radical']
    remap={i:j for j,i in enumerate(use)}
    def stream(mode,mis):
        I={remap[j]:i for i,j in enumerate(mis)}
        if mis==use:return allpk[mode]
        return [(I[j],a,b,q,e,t) for j,a,b,q,e,t in allpk[mode] if j in I]
    @lru_cache(None)
    def cost(h,mode,mis):
        z=fold(stream(mode,mis),ell[list(mis)],0)
        return sum(B8.weight_multiplicity(tuple(map(int,h)),w)*(len(q)+len(e)) for _,_,w,q,e,_ in z)
    ranks=defaultdict(list)
    status=defaultdict(int)
    for (typ,h),q in catalog.items():
        for i in range(q['left_count']):
            for j in range(q['right_count']):
                direct=(typ,h,i*q['right_count']+j) if typ==S else (typ,h,i,j)
                for mode in (('active','radical','direct') if typ==S else ('full','direct')):
                    k=direct if mode=='direct' else (typ,h,i,j,mode)
                    m=missing(k)
                    ti=[a for a in np.flatnonzero(t0[k])] if mode=='direct' and k in t0 else []
                    gaps=[(tops[a],[i+42 for i in missing(tops[a])]) for a in ti if missing(tops[a])]
                    if k in piv or k in retired or k in by_top:why='sealed'
                    elif not q['binding_available']:why='unavailable_highest_payload'
                    elif mode=='direct' and k not in t0:why='top_column_not_archived'
                    elif gaps:why='missing_top_subtraction_cells'
                    elif not m:why='cached'
                    else:why='eligible'
                    rawval=old(k)
                    sub=sum(int(t0[k][a])*old(tops[a]) for a in ti)%P
                    row=dict(id=k,type=typ,highest=h,mode=mode,left=i,right=j,
                             missing=[l+42 for l in m],known_raw_contribution=rawval,
                             missing_top_part=gaps,top_subtraction=sub,state=why)
                    if why=='cached':
                        val=(rawval-sub)%P
                        row['corrected']=val
                        assert not val,('cached gain outside sealed candidates',k,val)
                    if why=='eligible':
                        row['cost_proxy']=int(cost(h,mode,m))
                        if row['cost_proxy']:ranks[typ,h,mode,i,m].append(row)
                        else:row['state']='empty_folded_weight_support'
                    status[row['state']]+=1
                    out['inventory'].append(row)
    out['states']=dict(status)
    out['bound_frames']=[dict(type=k[0],highest=k[1],**x) for k,x in sorted(catalog.items())]
    oo=defaultdict(list)
    for (typ,h,mode,i,m),g in ranks.items():
        t=dict(type=typ,highest=h,mode=mode,left=i,missing=[j+42 for j in m],ids=[r['id'] for r in g],
               folded_cost_proxy=g[0]['cost_proxy'])
        out['groups'].append(t)
        oo[typ,h,mode,i].append((m,g))
    for (typ,h,mode,i),g in oo.items():
        if len(g)<2:continue
        u=tuple(sorted(set().union(*(set(t[0]) for t in g))))
        if sum(len(t[0]) for t in g)==len(u):continue
        counts=[int(cost(h,mode,m)) for m,_ in g]
        out['overlap_costs'].append(dict(frame=[typ,h,mode,i],separate_proxy=sum(counts),
              shared_union_single_fold_proxy=int(cost(h,mode,u)),sizes=[len(m) for m,_ in g],union_size=len(u),
              note='union proxy only; distinct masks must not mix cell ownership'))
    c1=A.load(d9('panel81_weyl_crosses'))
    assert c1['exact_inventory']['entry']['right_multiplicity']==2
    # The direct channel uses the homogenous packet map E, not q0h.
    # Projection on the Weyl tensor is the same sealed curvature pairing.
    fW=WeylFrame()
    wd=N.E.packets(fW,wl)
    normids=[('weyl','41000',0,j) for j in range(2)]
    assert all(k not in t0 for k in normids)
    out['weyl_41000_direct']=dict(ids=normids,defined=True,literal_direct_packets=len(wd),
       supported_weighted_packets=sum(B8.weight_multiplicity((4,1,0,0,0),w) for _,_,w,_,_,_ in wd),
       normalized_right_norms=c1['right_norms'],old_top_unit=8949,
       cached_top_vectors=sum(not missing(t) for t in tops),top_pivots_missing=[t for t in tops if missing(t)],
       status='direct top vectors absent; unit top chart would give subtraction after fresh upper reads; excluded from no-top batch')
    save()
    del fW,wd
    def choose(typ,mode):
        gg=[(k,g) for k,g in ranks.items() if k[0]==typ and (mode is None or k[2]==mode)]
        if not gg:return None
        return min(gg,key=lambda a:(a[1][0]['cost_proxy']/len(a[1]),len(a[0][-1]),a[0]))
    plan=[choose(S,'radical'),choose(F,'full'),choose(T,'full')]
    for cell in plan:
        if cell is None:continue
        (typ,h,mode,i,m),rs=cell
        mat=ell[list(m)]
        pp=stream(mode,m)
        ks=[q['id'] for q in rs]
        exe=dict(ids=ks,missing=[j+42 for j in m],controls='archived same-axis zero only',type=typ,mode=mode)
        out['executed'].append(exe)
        save()
        try:
            f,lo,ri,n=rd.high(typ,h)
            exe['normalization']=n
            q0,pk=preparation(pp,mat,tuple(map(int,h)))
            prep=sum(q0['arithmetic_work'])
            pl=Q.FactoredPlan(f,tuple(map(int,h)),{p[2] for p in pk})
            g=graph(pl,pk)
            a0={}
            exe.update(compressed_packets=len(pk),prep=prep,paths=len(g[1]),axis=a0)
            save()
            dots=x.out.with_name(x.out.stem+f'-{typ}-{h}-{i}-{mode}-dots.json')
            rv=[ri[q['right']] for q in rs]
            if typ==S:
                scalar_measure(f,pl,pk,g,lo[i],rv,ks,prep,a0,save,dots)
            else:
                vv=bivector_weyl if typ==F else weyl
                nm=n['copy_normalization']
                if typ==T and mode=='full' and nm:
                    iv=Q.T.inverse(np.asarray(nm['change_matrix'],dtype=np.int64))
                    rv=[mix(ri,iv[q['right']]) for q in rs]
                    norms=[nm['original_highest_copy_gram'][q['right']][q['right']] for q in rs]
                else:
                    norms=[projection_form(f,v,vv(f,v)) for v in rv]
                assert norms==[projection_form(f,v,vv(f,v)) for v in rv] and all(norms)
                exe['native_norms']=norms
                measure(f,pp,mat,tuple(map(int,h)),lo[i],rv,norms,ks,a0,save,dots,
                        prepared=(q0,pk,pl,g),weyl_form=vv)
            values=a0.get('values')
            if values is not None:
                for item,val in zip(rs,values,strict=True):
                    zi=(item['known_raw_contribution']+val-item['top_subtraction'])%P
                    out['complete'].append(dict(id=item['id'],new_part=val,top_subtraction=item['top_subtraction'],
                                                old_contribution=item['known_raw_contribution'],value=zi))
                    if zi:
                        x0=34630*pow(zi,-1,P)%P
                        assert zi*x0%P==34630
                        out['unit84']=dict(id=item['id'],z=zi,det=62750*zi%P,coef=x0)
                        save()
                        return
        except ERRORS as e:
            exe['blocker']=repr(e)
        save()


if __name__=='__main__':
    main()
