#!/usr/bin/env python3
"""Test direct columns outside ker(U) by recovering only their singleton top data."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel80_finish_complement import (
    A,B,N,P,Q,J,AUD,PANEL,CARRY,MATCH,PRE,TARGET,ERRORS,Dual,U,Span,compress,inputs,left_transpose,projection_form)
from p05_full32_metric_d9_panel80_matched import SCREEN

CLOSE='ced830f3098c873600e9e2cf7de3e364f85e194c9abe3ef67c44aa39c9824117'
TF='two_form'
ST='symmetric_traceless'
PRIMARY=[((TF,'31100',0,0),(ST,'31100',0,1),13650),
         ((TF,'31100',0,1),(ST,'31100',0,2),9954)]
SECONDARY=[((TF,'31110',i,j),(ST,'31110',i,j+1),n)
           for i in range(2) for j,n in enumerate((12285,14968))]
CONTROL=(ST,'31100',0,0)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    x=p.parse_args()
    assert not x.out.exists()
    st=monotonic()
    D=Q.DOC
    def doc(s):return D/f'p05_full32_metric_d9_genuine_{s}-20261203.json'
    def lg(f):return f.with_name(f.stem+'-ledger.json')
    close=doc('panel80_finish_complement'); co=doc('panel80_complete_matched')
    m=doc('panel80_matched'); b=doc('panel80_missing_recovery'); sc=doc('panel80_candidate_screen')
    old=lg(doc('panel80_joint'))
    c=doc('final80_direct').with_name(doc('final80_direct').stem+'-carry.json')
    paths=[close,co,m,b,sc,old,c]
    assert tuple(map(N.W.digest,paths))==(CLOSE,PRE,MATCH,AUD,SCREEN,PANEL,CARRY)
    cr,cp,mx,ba,sa,pa,c0=map(A.load,paths)
    assert cr['full_direct_reduction_kills_kernel_at_good_prime'] and cr['full_quadric']['natural']==[0]*4
    assert all(N.W.digest(lg(t))==s['ledger'] for t,s in ((close,cr),(co,cp),(m,mx),(sc,sa)))
    assert N.W.digest(lg(b))==ba['recovery']
    kn,fr,mr,rec,ss=map(A.load,[lg(f) for f in (close,co,m,b,sc)])
    raw={tuple(k):v[:] for k,v in pa['raw_cache']}
    def arr(k):return raw.get(k,[None]*42)
    def put(k,j,v):
        a=raw.setdefault(k,[None]*42)
        if a[j-42] is not None:
            assert a[j-42]==v
        else:a[j-42]=int(v)
    for z in rec['new_kernel_cells']+ss['reads']:put(tuple(z['id']),z['row'],z['value'])
    for j,row in rec['row_results'].items():
        for z in row['top_scalar']:put(tuple(z['id']),int(j),z['raw'])
    original={k:v[:] for k,v in raw.items()}
    ids,ip,C,_=N.top_system()
    ix={k:i for i,k in enumerate(ids)}
    top=[ids[j] for j in ip]
    good=[j for j,t in enumerate(top) if all(v is not None for v in arr(t))]
    bad=[j for j,t in enumerate(top) if j not in good]
    assert len(good)==7 and len(bad)==35
    for k,t,w in PRIMARY+SECONDARY:
        j=ix[k]
        assert [(top[i],int(C[i,j])) for i in bad if C[i,j]]==[(t,w)]
    G=np.array(c0['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    K=np.array(ba['corrected_old_kernel_offblock'],dtype=np.int64)
    L=np.array(ba['old_row_elimination'],dtype=np.int64)
    W=np.column_stack((-L,np.eye(4,dtype=np.int64)))%P
    assert not (W@np.vstack((G,K))%P).any() and J.determinant(G,P)*8949%P==27220
    rho=np.array(ba['natural_rows_80_to_83_residual'],dtype=np.int64)
    zero=next(t for t in ss['attempts'] if tuple(t['id'])==CONTROL)
    assert all(arr(CONTROL)[q] is not None for q in range(42))
    assert not C[:,ix[CONTROL]].any() and zero['natural']==(W@np.array(arr(CONTROL))%P).tolist()==[0]*4
    assert arr(CONTROL)==zero['raw_values']
    words,y=inputs()
    lit=[words[i] for i in range(42,84)]
    rd=Dual(lit,W,lambda _:None,check_left=False).reader
    output=dict(schema='p05-d9-panel80-singleton-top-v1',parent=CLOSE,previous_matched_kernel_closed=True,
                verified_panel=AUD,carry=CARRY,target_sha256=TARGET,chart_sha256=B.CHART,prime=P,
                start=80,stop=84,old_unit=27220,panel_passed_by_unit=False,residual=rho.tolist(),original_top_unit=8949,
                old_kernel_zero=True,known_control=dict(id=CONTROL,natural=zero['natural'],literal_raw_suffix=arr(CONTROL)[38:],
                                                        parent=SCREEN,no_completed_read_replay=True),
                new_top_cells=[],two_form_recoveries=[],frames=[],attempts=[],blockers=[],cap=Q.CAP)
    def save():
        output.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        r=x.out.with_suffix('.tmp')
        r.write_text(json.dumps(output,indent=2,sort_keys=True)+'\n');r.replace(x.out)
    save()

    # The raw direct two-form columns are already determined by exact linear
    # combinations of the saved measured frame factors. Do not re-read them.
    def restore(shape, wanted):
        f,lo,hi,n=rd.high(TF,shape)
        m,n0=len(lo),len(hi)
        spa=Span(m*n0)
        vals={}
        def load(k,v,a):
            aa=np.array(a,dtype=np.int64)
            s=spa.coefficients(v)
            if s is None:
                spa.add(k,v);vals[k]=aa
            else:
                assert np.array_equal(sum((int(t)*vals[k] for k,t in zip(spa.key,s,strict=True) if t),
                                           start=np.zeros(42,dtype=np.int64))%P,aa)
        for r in (mr,fr):
            for j,t in enumerate(r['trials']):
                for l,o in enumerate(t['factors']):
                    if o['highest']!=shape:continue
                    load((r['schema'],j,l),np.outer(o['A'],o['B']).reshape(-1)%P,o['values'])
        fresh=next(a for a in kn['frames'] if a['highest']==shape)
        for j,t in enumerate(fresh['measured']):
            assert t['key'][0]==shape
            i=t['key'][1]
            load((kn['schema'],shape,j),np.outer(np.eye(m,dtype=np.int64)[i],t['key'][2]).reshape(-1)%P,t['values'])
        assert len(spa.key)==m*n0
        for k in wanted:
            lo0,hi0=k[2:]
            e=np.zeros(m*n0,dtype=np.int64); e[lo0*n0+hi0]=1
            d=spa.coefficients(e)
            assert d is not None and np.array_equal(spa.M@d%P,e)
            a=sum((int(t)*vals[k] for k,t in zip(spa.key,d,strict=True) if t),start=np.zeros(42,dtype=np.int64))%P
            cache=original.get(k,[None]*42)
            for j,z in enumerate(a):put(k,j+42,z)
            output['two_form_recoveries'].append(dict(id=k,raw=a.tolist(),
                archived_cells_checked=sum(v is not None for v in cache),matrix_basis=spa.M.tolist(),
                coefficient_basis_keys=spa.key,coefficients=d.tolist(),physical_two_form_reads=0))
        save()

    def measure(weights,targets):
        f,lo,hi,n=rd.high(ST,weights)
        js=sorted({j for k in targets for j in range(42,84) if arr(k)[j-42] is None})
        assert js
        ws=[words[j] for j in js]
        packets=N.E.packets(f,ws)
        assert sum(len(t[3])+len(t[4]) for t in packets)<2_000_000
        H=tuple(map(int,weights))
        z,s=compress(packets,H,emit=True,nrows=len(js),work_cap=Q.CAP)
        prep=sum(z['arithmetic_work'])
        pk=[(0,w,w,dict(q),{},()) for w,q,e in s]
        pl=Q.FactoredPlan(f,H,{r[2] for r in pk})
        norms=n['copy_normalization']['unit_pivots']
        assert [projection_form(f,v,B.S.weyl(f,v)) for v in hi]==norms and all(norms)
        m=dict(highest=weights,targets=targets,requested_rows=js,prep_moves=prep,
                   normalization=n,native_right_norms=norms,packet_sha256=z['compressed_packet_digest'],
                   right=[],left=[])
        output['frames'].append(m);save()
        chunks=defaultdict(list)
        for k in targets:chunks[k[-1]].append(k)
        for j,ks in chunks.items():
            try:
                q,r=B.factored_read_right(f,pl,hi[j],pk,Q.CAP-prep,weyl_form=B.S.weyl)
                assert r['full_highest_norm']==norms[j]
                used=prep+r['moves']
                m['right'].append(dict(copy=j,proof=r,base_moves=used));save()
                for pos,i in enumerate(js):
                    todo=[k for k in ks if arr(k)[i-42] is None]
                    if not todo:continue
                    p0=[(0,w,w,{},dict(e[pos]),()) for w,q0,e in s]
                    d0={t:{l:c for l,c in v.items() if p0[l][4]} for t,v in q.items()}
                    v,h=left_transpose(f,pl,[lo[k[2]] for k in todo],p0,{t:d for t,d in d0.items() if d},Q.CAP-used)
                    assert used+h['moves']<=Q.CAP
                    for k,z0 in zip(todo,v,strict=True):
                        assert arr(k)[i-42] is None and original.get(k,[None]*42)[i-42] is None
                        put(k,i,z0)
                        output['new_top_cells'].append(dict(id=k,row=i,value=z0,charged=used+h['moves']))
                    m['left'].append(dict(right=j,row=i,keys=todo,proof=h,charged=used+h['moves']))
                    save()
            except ERRORS as ex:
                output['blockers'].append(dict(highest=weights,right=j,detail=repr(ex),missing=[
                    (k,i) for k in ks for i in js if arr(k)[i-42] is None]))
                save()

    gain=[]
    def record(entries):
        for k,t,w in entries:
            ms=[(u,j) for u in (k,t) for j in range(42,84) if arr(u)[j-42] is None]
            o=dict(id=k,singleton_top=t,singleton_coefficient=w,missing=ms)
            output['attempts'].append(o)
            if ms:continue
            c=C[:,ix[k]]
            assert [(top[i],int(c[i])) for i in bad if c[i]]==[(t,w)]
            r=np.array(arr(k),dtype=np.int64)
            g0=sum((int(c[i])*np.array(arr(top[i]),dtype=np.int64) for i in good if c[i]),start=np.zeros(42,dtype=np.int64))%P
            t0=(w*np.array(arr(t),dtype=np.int64))%P
            f0=(r-g0-t0)%P
            v=W@f0%P
            assert np.array_equal(v,(f0[38:]-L@f0[:38])%P)
            o.update(raw_projection=(W@r%P).tolist(),
                     available_top_projection=(W@g0%P).tolist(),singleton_projection=(W@t0%P).tolist(),
                     natural=v.tolist(),transformed=(U@v%P).tolist(),corrected=f0.tolist())
            if Q.B.minor(np.column_stack([t[0] for t in gain]+[v]))['rank']>len(gain):
                gain.append((v,f0,k));o['independent_gain']=True
        save()

    for lab,data in (('31100',PRIMARY),('31110',SECONDARY)):
        if lab=='31110' and (gain or output['blockers'] or not all('natural' in a for a in output['attempts'])):break
        try:
            restore(lab,[k for k,t,c in data])
            measure(lab,[t for k,t,c in data])
            record(data)
        except ERRORS as ex:
            output['blockers'].append(dict(highest=lab,stage='frame preflight or saved-factor recovery',detail=repr(ex),
                                          missing=[(t,i) for k,t,c in data for i in range(42,84) if arr(t)[i-42] is None]))
            save();break
    V=np.column_stack([t[0] for t in gain]) if gain else np.zeros((4,0),dtype=np.int64)
    mo=Q.B.minor(V)
    out_of_scope=[k for k,t,n in PRIMARY+SECONDARY if not any(x['id']==k and 'natural' in x for x in output['attempts'])]
    output.update(gain_rank=len(gain),gain_ids=[k for _,_,k in gain],untested_ids=out_of_scope,
                  augmented_rank=Q.B.minor(np.column_stack((V,rho)))['rank'],natural_gain_columns=V.tolist())
    if gain:
        rows=sorted(mo['rows'])
        de=J.determinant(V[np.ix_(rows,mo['cols'])],P)
        assert de
        output['natural_subminor']=dict(rows=[80+i for i in rows],columns=[gain[i][2] for i in mo['cols']],
                                         reduced_det=de,natural_unit=27220*de%P)
    if len(gain)==4:
        M=np.column_stack([np.vstack((G,K))]+[z[1] for z in gain])
        coeff=Q.T.inverse(V)@rho%P
        rhs=np.r_[np.zeros(38,dtype=np.int64),rho]
        e=np.column_stack([z[1] for z in gain])
        delta=np.r_[(-Q.T.inverse(G)@e[:38]@coeff)%P,coeff]
        assert np.array_equal(M@delta%P,rhs)
        keys=list(map(tuple,c0['carried_basis']['kernel_pivots']))+[k for _,_,k in gain]
        tau=lambda k:C[:,ix[k]] if len(k)<5 else np.zeros(42,dtype=np.int64)
        dt=np.array([tau(k) for k in keys],dtype=np.int64).T@delta%P
        pres=np.r_[c0['carried_basis']['kernel_coefficients'],np.zeros(4,dtype=np.int64)]
        x0=np.asarray(c0['carried_basis']['btop'],dtype=np.int64)
        correction=sum((int(v)*np.array(arr(k)[38:]) for k,v in zip(keys,delta,strict=True) if v),start=np.zeros(4,dtype=np.int64))
        correction-=sum((int(v)*np.array(arr(k)[38:]) for k,v in zip(top,dt,strict=True) if v),start=np.zeros(4,dtype=np.int64))
        oldw=np.array([rec['row_results'][str(j)]['old_witness'] for j in range(80,84)])
        assert np.array_equal((oldw+correction)%P,y[80:84])
        unit=output['natural_subminor']['natural_unit']
        assert J.determinant(M,P)*8949%P==unit
        output.update(panel_passed_by_unit=True,combined_unit=unit,all_new_rows_substituted=True,
                      carried_basis=dict(unit=unit,btop=((x0-dt)%P).tolist(),kernel_coefficients=((pres+delta)%P).tolist(),
                           corrected_kernel_square=M.tolist(),kernel_pivots=keys,raw_cache=list(raw.items())))
    save()


if __name__=='__main__':
    main()
