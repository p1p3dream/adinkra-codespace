#!/usr/bin/env python3
"""Finish the fourteen unread modular-kernel directions, with exact factor reuse."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel80_complete_matched import (
    A,B,N,P,Q,J,AUD,PANEL,CARRY,MATCH,TARGET,ERRORS,Dual,U,compress,inputs,projection_form,mix,left_transpose)

PRE='b644deb65598e943aa0c97307528ece4496c3cfa8ac303ff198180efc3d34d9a'
QUAD=('two_form','31100',0,1,'full')


class Span:
    """Selector for exact matrix-factor reuse over the good residue field."""
    def __init__(self,dim):
        self.dim=dim
        self.M=np.zeros((dim,0),dtype=np.int64)
        self.key=[]
        self.I=[]
        self.inv=np.zeros((0,0),dtype=np.int64)

    def coefficients(self,v):
        if not self.key:return None if np.any(v) else []
        w=self.inv@v[self.I]%P
        return w if np.array_equal(self.M@w%P,v) else None

    def add(self,key,v):
        assert v.shape==(self.dim,) and self.coefficients(v) is None
        z=np.column_stack((self.M,v))
        k=Q.B.minor(z)
        assert k['rank']==z.shape[1] and k['determinant']
        self.M=z;self.key.append(key);self.I=k['rows'];self.inv=Q.T.inverse(z[self.I])


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    x=p.parse_args()
    assert not x.out.exists()
    st=monotonic()
    D=Q.DOC
    def doc(s):return D/f'p05_full32_metric_d9_genuine_{s}-20261203.json'
    def lg(f):return f.with_name(f.stem+'-ledger.json')
    c=doc('panel80_complete_matched');a=doc('panel80_matched');b=doc('panel80_missing_recovery')
    pa=lg(doc('panel80_joint'));car=doc('final80_direct').with_name(doc('final80_direct').stem+'-carry.json')
    assert tuple(map(N.W.digest,(c,a,b,pa,car)))==(PRE,MATCH,AUD,PANEL,CARRY)
    ca,aa,ba,old,car0=map(A.load,(c,a,b,pa,car))
    assert (N.W.digest(lg(c)),N.W.digest(lg(a)),N.W.digest(lg(b)))==(ca['ledger'],aa['ledger'],ba['recovery'])
    rr,mm,ro=map(A.load,(lg(c),lg(a),lg(b)))
    assert ca['untouched_coefficient_complement']==14 and ca['eight_sparse_vanish_mod_prime']
    assert rr['completed_new_trials']==4 and all(z['projected_natural']==[0]*4 for z in rr['trials'])
    keys=list(map(tuple,mm['archived_ids']))
    iy={k:i for i,k in enumerate(keys)}
    ids,ip,TT,_=N.top_system()
    ix={k:i for i,k in enumerate(ids)}
    tops=[ids[i] for i in ip]
    good=[tops.index(tuple(k)) for k in mm['available_top_ids']]
    bad=[tops.index(tuple(k)) for k in mm['missing_top_ids']]
    coeff=TT[:,[ix[k] for k in keys]]
    U0=coeff[bad]
    assert U0.tolist()==mm['unread_top_matrix'] and Q.B.minor(U0)['rank']==33
    def dense(terms):
        v=np.zeros(len(keys),dtype=np.int64)
        for k,c in terms:v[iy[tuple(k)]]=c
        return v
    B23=np.column_stack([dense(q['terms']) for q in mm['all_sparse_circuits']+rr['sparsified_complement']])
    mi=Q.B.minor(B23)
    assert mi==ca['completion_minor'] and mi['rank']==23 and mi['determinant']==48381 and not (U0@B23%P).any()
    assert all(z['coefficient_column']==B23[:,j+8].tolist() for j,z in enumerate(rr['sparsified_complement']))
    raw={tuple(k):v[:] for k,v in old['raw_cache']}
    for x0 in ro['new_kernel_cells']:
        raw.setdefault(tuple(x0['id']),[None]*42)[x0['row']-42]=x0['value']
    for j,b0 in ro['row_results'].items():
        for x0 in b0['top_scalar']:
            k=tuple(x0['id']);i=int(j)-42
            assert raw[k][i] is None
            raw[k][i]=x0['raw']
    assert all(all(v is not None for v in raw[tops[j]]) for j in good)
    G=np.array(car0['carried_basis']['corrected_kernel_square'],dtype=np.int64)
    K=np.array(ba['corrected_old_kernel_offblock'],dtype=np.int64)
    L=np.array(ba['old_row_elimination'],dtype=np.int64)
    W=np.column_stack((-L,np.eye(4,dtype=np.int64)))%P
    assert not (W@np.vstack((G,K))%P).any() and J.determinant(G,P)*8949%P==27220
    rho=np.array(ba['natural_rows_80_to_83_residual'],dtype=np.int64)
    words,y=inputs()
    wl=[words[i] for i in range(42,84)]
    rd=Dual(wl,W,lambda _:None,check_left=False).reader
    f,*_=rd.high('two_form','31100')
    pp0=N.E.packets(f,wl)
    output=dict(schema='p05-d9-panel80-finish-complement-v1',previous=PRE,previous_ledger=ca['ledger'],parent=AUD,
        carry=CARRY,target_sha256=TARGET,chart_sha256=B.CHART,prime=P,old_unit=27220,start=80,stop=84,
        original_top_unit=8949,completion_unit=48381,unavailable_top_rank=33,coefficient_kernel_dim=23,
        residual=rho.tolist(),prior_nine_not_replayed=True,prior_zero_controls=9,cap=Q.CAP,
        candidates=[],frames=[],failed_groups=[],panel_passed_by_unit=False)
    def save():
        output.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=x.out.with_suffix('.tmp');tmp.write_text(json.dumps(output,sort_keys=True,indent=2)+'\n')
        tmp.replace(x.out)
    save()
    # Reuse every saved weighted factor on the original literal chart.
    known_by=defaultdict(list)
    for led in (mm,rr):
        for j,tr in enumerate(led['trials']):
            for m,g in enumerate(tr['factors']):
                known_by[g['highest']].append((('archived',led['schema'],j,m),g))
    desired=defaultdict(dict)
    for j,u in enumerate(rr['sparsified_complement'][1:],1):
        flat0=B23[:,8+j]
        bv=coeff@flat0%P
        assert not bv[bad].any()
        z=dict(index=j,terms=u['terms'],top=[(tops[i],int(bv[i])) for i in good if bv[i]],
               proxy=u['cost'][0],parts={})
        output['candidates'].append(z)
        for (_,h,l,r),c0 in u['terms']:
            desired[h].setdefault(j,[]).append((l,r,c0))
    preflight={p['highest']:p for p in mm['frame_preflights']+rr['frame_preflights']}
    expansions={}
    vals={}
    gain=[]
    tested=set()
    def commit_ready():
        for z in output['candidates']:
            j=z['index']
            if j in tested:continue
            if not all((h,j) in expansions for h in {k[1] for k,v in z['terms']}):continue
            used=[(h,e,c) for (h,i),d in expansions.items() if i==j for e,c in d if c]
            if not all(e in vals for _,e,c in used):continue
            f0=np.zeros(42,dtype=np.int64)
            for h,e,c in used:f0=(f0+int(c)*vals[e])%P
            f1=f0.copy()
            for k,c in z['top']:f1=(f1-c*np.array(raw[k],dtype=np.int64))%P
            u=W@f1%P
            z.update(raw=f0.tolist(),corrected=f1.tolist(),natural=u.tolist(),transformed=(U@u%P).tolist())
            tested.add(j)
            if Q.B.minor(np.column_stack([g[0] for g in gain]+[u]))['rank']>len(gain):
                gain.append((u,f1,j))
                z['independent_gain']=True
            if len(gain)==4:
                save()
                break
        save()
    # Factor only the actual requested coefficient matrices, extending their
    # span by exact rank-one matrices after importing prior measured factors.
    def build(h):
        f,lo,hi,n=rd.high('two_form',h)
        m=len(lo);n0=len(hi)
        norms=n['copy_normalization']['unit_norms']
        assert [projection_form(f,v,B.S.weyl(f,v)) for v in hi]==norms and all(norms)
        s=Span(m*n0)
        for k,a in known_by[h]:
            v=np.outer(a['A'],a['B']).reshape(-1)%P
            y=np.array(a['values'],dtype=np.int64)
            c=s.coefficients(v)
            if c is None:
                s.add(k,v);vals[k]=y
            else:
                assert np.array_equal(sum((int(x)*vals[k] for k,x in zip(s.key,c,strict=True) if x),
                                           start=np.zeros(42,dtype=np.int64))%P,y)
        todo=defaultdict(list)
        for j,t in sorted(desired[h].items()):
            S0=np.zeros((m,n0),dtype=np.int64)
            for l,r,c in t:S0[l,r]=c
            v=S0.reshape(-1)
            c=s.coefficients(v)
            if c is None:
                # Canonical shared lefts: actual unit basis vectors, not an
                # assumption based on the equality of highest-weight labels.
                for i,b in enumerate(S0):
                    if not b.any():continue
                    e=np.eye(m,dtype=np.int64)[i]
                    u=np.outer(e,b).reshape(-1)
                    if s.coefficients(u) is not None:continue
                    k=(h,i,tuple(map(int,b)))
                    s.add(k,u);todo[i].append(k)
                    c=s.coefficients(v)
                    if c is not None:break
                assert c is not None
            assert np.array_equal(s.M@np.asarray(c,dtype=np.int64)%P,v)
            expansions[h,j]=[(k,int(a)) for k,a in zip(s.key,c,strict=True) if a]
            output['candidates'][j-1]['parts'][h]=expansions[h,j]
        # Save the actual matrix basis proof and provenance before any reads.
        fb=dict(highest=h,normalization=n,native_units=norms,used_archived_factor_count=sum(k[0]=='archived' for k in s.key),
                matrix_basis_keys=s.key,matrix_basis=s.M.tolist(),requested_indices=sorted(desired[h]),
                shared_left_groups={str(l):len(seq) for l,seq in todo.items()},measured=[],right_metadata=[])
        output['frames'].append(fb);save()
        if not todo:
            commit_ready();return
        z,src=compress(pp0,tuple(map(int,h)),emit=True,nrows=42,work_cap=Q.CAP)
        prep=sum(z['arithmetic_work'])
        if h in preflight:
            assert z['compressed_packet_digest']==preflight[h]['packet_sha256']
        pk=[(0,w,w,dict(q),{},()) for w,q,_ in src]
        plan=Q.FactoredPlan(f,tuple(map(int,h)),{x[2] for x in pk})
        # Scatter polynomial basis packets into the actual literal row slots;
        # a shared forward step then visits each left descendant once.
        spl=[];positions=[]
        for w,q,es in src:
            pos=[]
            for i,e in enumerate(es):
                if e:
                    pos.append(len(spl));spl.append((i,w,w,{},dict(e),()))
            positions.append(pos)
        assert sum(len(z[4]) for z in spl)<2_000_000
        dot_bound=sum(len(e)*len(plan.nodes.get(w,())) for row,_,w,_,e,_ in spl)
        fb.update(compression_sha256=z['compressed_packet_digest'],prep=prep,abstract_dot_work_bound=dot_bound)
        for i,seq in todo.items():
            h0=lo[i]
            rights=[]
            for k in seq:
                h1=mix(hi,[v*pow(d,-1,P)%P for v,d in zip(k[2],norms,strict=True)])
                try:
                    R,proof=B.factored_read_right(f,plan,h1,pk,Q.CAP-prep,normalization=1,weyl_form=B.S.weyl)
                    assert proof['full_highest_norm']==1
                    rights.append((k,R,proof))
                    fb['right_metadata'].append(dict(key=k,proof=proof))
                except ERRORS as ex:
                    output['failed_groups'].append(dict(highest=h,left=i,factors=[k],detail=repr(ex),stage='right'))
                    save()
            chunk=[]
            paid=prep
            def actual(rs,price):
                if not rs:return
                def lift(R):
                    return {j:{i:c for p,c in a.items() for i in positions[p]} for j,a in R.items()}
                if price+dot_bound>=Q.CAP:
                    output['failed_groups'].append(dict(highest=h,left=i,factors=[k for k,_,_ in rs],
                        stage='shared exterior preflight',detail=['known right plus conservative dot bound',price,dot_bound,Q.CAP]))
                    save();return
                try:
                    yy,pr=B.C.compact_columns(f,plan,h0,spl,[lift(r) for _,r,_ in rs],42,Q.CAP-price-dot_bound)
                    charged=price+pr['moves']+pr['dot_terms']
                    assert charged<=Q.CAP and pr['dot_terms']<=dot_bound
                    for (k,_,r),v in zip(rs,yy,strict=True):
                        assert k not in vals
                        vals[k]=np.array(v,dtype=np.int64);fb['measured'].append(dict(key=k,values=v))
                    fb.setdefault('left_transactions',[]).append(dict(left=i,keys=[k for k,_,_ in rs],
                                                proof=pr,charged=charged,shared=len(rs)))
                    commit_ready()
                except ERRORS as e:
                    output['failed_groups'].append(dict(highest=h,left=i,factors=[k for k,_,_ in rs],
                        stage='shared left',detail=repr(e)))
                    save()
            # Group identical lefts, but split a right bank if its already
            # counted work plus dot bound would exceed one transaction.
            for k,R,pf in rights:
                if chunk and paid+pf['moves']+dot_bound>=Q.CAP:
                    actual(chunk,paid)
                    if len(gain)==4:return
                    chunk=[];paid=prep
                chunk.append((k,R,pf)); paid+=pf['moves']
            actual(chunk,paid)
            if len(gain)==4:return
        save()

    # Finish lower-cost frames first and preserve any complete early gains.
    ordered=sorted(desired,key=lambda h:(mm['weight_profiles'][h][0],h))
    for h in ordered:
        try:build(h)
        except ERRORS as ex:
            output['failed_groups'].append(dict(highest=h,stage='frame preparation',detail=repr(ex)))
            save()
        if len(gain)==4:break

    # If all 23 coefficient directions were evaluated and were zero, the
    # direct two-form reduction kills this modular kernel, not the full source.
    if len(tested)==14 and not gain:
        output['full_coefficient_kernel_vanishes_mod_prime']=True
        q=dict(id=QUAD,method='shared normalized right and disjoint literal left')
        output['full_quadric'] = q
        save()
        try:
            f,lo,hi,n=rd.high(*QUAD[:2])
            pp=Q.packets(f,True,wl)+Q.packets(f,False,wl)
            z,src=compress(pp,(3,1,1,0,0),emit=True,nrows=42,work_cap=Q.CAP)
            prep=sum(z['arithmetic_work'])
            pk=[(0,w,w,dict(p),{},()) for w,p,e in src]
            plan=Q.FactoredPlan(f,(3,1,1,0,0),{a[2] for a in pk})
            right,pr=B.S.full_right(f,plan,hi[1],pk,Q.CAP-prep)
            assert pow(2658,-1,P)==pr['norm_inverse'] and projection_form(f,hi[1],B.S.weyl(f,hi[1]))==2658
            cost=prep+pr['moves']
            q.update(prep=prep,normalization=n,proof=pr,reads=[],base_moves=cost)
            save()
            vs=[]
            cache=raw.get(QUAD,[None]*42)
            for pos in range(42):
                if cache[pos] is None:
                    packets=[(0,w,w,{},dict(e[pos]),()) for w,p,e in src]
                    rhs={j:{t:v for t,v in u.items() if packets[t][4]} for j,u in right.items()}
                    za,lm=left_transpose(f,plan,[lo[0]],packets,{j:v for j,v in rhs.items() if v},Q.CAP-cost)
                    assert cost+lm['moves']<=Q.CAP
                    val=za[0]
                    q['reads'].append(dict(row=42+pos,value=val,left=lm,charged=cost+lm['moves']))
                    save()
                else:val=cache[pos]
                vs.append(val)
            vv=np.array(vs,dtype=np.int64)
            u=W@vv%P
            q.update(raw=vv.tolist(),natural=u.tolist(),transformed=(U@u%P).tolist())
            if u.any():gain.append((u,vv,'full_quadric'))
        except ERRORS as e:
            q['blocker']=repr(e)
        save()
    Wg=np.column_stack([g[0] for g in gain]) if gain else np.zeros((4,0),dtype=np.int64)
    info=Q.B.minor(Wg)
    if gain:
        rows=sorted(info['rows'])
        de=J.determinant(Wg[np.ix_(rows,info['cols'])],P)
        assert de
        output['verified_natural_subminor']=dict(rows=[80+i for i in rows],det=de,unit=27220*de%P,
                                                gain_ids=[gain[i][2] for i in info['cols']])
    output.update(finished_indices=sorted(tested),unfinished_indices=sorted(set(range(1,15))-tested),
                   gain_ids=[i for _,_,i in gain],natural_gain_matrix=Wg.tolist(),
                   gain_rank=len(gain),augmented_rank=Q.B.minor(np.column_stack((Wg,rho)))['rank'])
    if len(gain)==4:
        M84=np.column_stack([np.vstack((G,K))]+[g[1] for g in gain])
        co=Q.T.inverse(Wg)@rho%P
        d=J.determinant(Wg,P)
        u=27220*d%P
        assert J.determinant(M84,P)*8949%P==u and np.array_equal(Wg@co%P,rho)
        output.update(panel_passed_by_unit=True,natural_bottom_square=M84.tolist(),
                      panel_unit=d,unit84=u,panel_coefficients=co.tolist(),natural_rows=list(range(84)))
    save()


if __name__=='__main__':
    main()
