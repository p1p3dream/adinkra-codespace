#!/usr/bin/env python3
"""Materialize the natural 84-row minor without replaying sealed folds."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import (
    DOC,A,B,N,P,Q,J,Dual,WeylFrame,weyl,restore,H,fold,compress,inputs,load,ERRORS,projection_form,measure)
from p05_full32_metric_d9_panel83_grouped_cache import d9,sha,join
from p05_full32_metric_b8_traceless_weyl import LiteralWeyl
from p05_full32_metric_d9_momentum_transpose_d2 import left_transpose
from p05_full32_metric_d9_panel83_weyl_direct_tail import D1,OLD

from p05_full32_metric_d9_weyl_compact_tail import compact_tail_right

TAIL='3c445b9ab9c27c2bbb7919f560253cc9ecece070bd6495a73a5686b7bc792dc7'
FULL=[('weyl','41000',0,j,'full') for j in range(2)]


def read_literals(f,h,e,rs,norms,pp,rows,proof,save,*,direct=True):
    """One sparse right contraction per native copy; shared compression."""
    z,src=compress(pp,h,emit=True,nrows=len(rows),work_cap=Q.CAP)
    t=[(0,w,w,dict(q),{},()) for w,q,ee in src]
    plan=Q.FactoredPlan(f,h,{q[2] for q in t})
    prep=sum(z['arithmetic_work'])
    proof.update(packet_sha256=z['compressed_packet_digest'],preparation=prep,rows=rows,
                 basis_count=len(rs),plan_nodes=len(plan.path),copies=[])
    save()
    V=[]
    B.S.weyl=weyl
    for j,(u,norm) in enumerate(zip(rs,norms,strict=True)):
        assert projection_form(f,u,weyl(f,u))==norm
        a=dict(native_norm=norm,cells=[])
        proof['copies'].append(a)
        save()
        if direct:
            r0,p0=B.factored_read_right(f,plan,u,t,Q.CAP-prep,weyl_form=weyl)
            assert p0['full_highest_norm']==norm
        else:
            r0,p0=compact_tail_right(f,plan,u,t,Q.CAP-prep)
            assert p0['norm_inverse']*norm%P==1
        base=prep+p0['moves']
        assert base<=Q.CAP
        a.update(right=p0,base_charge=base)
        save()
        # Charge a single shared exterior walk, not a new right descent
        # per row. Literal row labels all lie in the same frozen packet map.
        if a['base_charge']<Q.CAP:
            # A packet can have a different covector for every row.  Keep
            # the right coefficient once logically and lift each occurrence.
            mp=[]
            es=[]
            for k,(w,q,ee) in enumerate(src):
                loc=[]
                for i,d in enumerate(ee):
                    if d:
                        loc.append(len(es))
                        es.append((i,w,w,{},dict(d),()))
                mp.append(loc)
            rb={n:{i:v for k,v in r.items() for i in mp[k]} for n,r in r0.items()}
            rb={n:r for n,r in rb.items() if r}
            t0,p1=B.C.compact_columns(f,plan,e,es,[rb],len(rows),Q.CAP-base)
            assert base+p1['moves']+p1['dot_terms']<=Q.CAP
            V.append(t0[0])
            a.update(left=p1,charged=base+p1['moves']+p1['dot_terms'])
            a['cells']=[[int(k),int(v)] for k,v in zip(rows,V[-1],strict=True)]
            save()
    assert len(V)==len(rs)
    return V


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--resume-from',type=Path)
    p.add_argument('--literal-prefix',action='store_true',help='new disjoint literal rows; no forward cap replay')
    x=p.parse_args()
    assert not x.out.exists()
    st=monotonic()
    u=d9('panel83_weyl_direct_tail')
    assert sha(u)==TAIL
    tail=A.load(u)
    assert (tail['copy1']['s1'],tail['m'],tail['z'],tail['unit84']['value'],tail['unit84']['coefficient'])==(24245,45837,40911,52470,7187)
    w=d9('panel81_weyl_crosses')
    old=A.load(w)
    M=np.array([old['axes']['81']['values'],old['archived_82'],old['axes']['83']['values']],dtype=np.int64)
    _,_,carry,W,rho,raw,piv,G,K,_=load()
    join(raw)
    words,y=inputs()
    ell=np.array(A.load(d9('panel83_weyl41000_direct'))['lower_weights'],dtype=np.int64)
    assert ell[-1]==1
    out=dict(schema='p05-d9-weyl-direct-literal-carry84-v1',prime=P,tail=TAIL,old_carry=old['carry'],
        archived_crosses=sha(w),expected_unit84=52470,accepted_z83=40911,
        full_native_carry_materialized=False,reads={},no_old_top_or_source_replay=True)
    resume=x.resume_from
    if resume:
        saved=A.load(resume)
        assert saved['tail']==TAIL and saved['blocker']['stage']=='new literal prefix of the two full-quadric columns'
        out['resumed_from']=sha(resume)
        out['retired_unpruned_right']=saved['blocker']
        assert not x.literal_prefix or saved['blocker']['detail'].find('compact-tail forward cap')>=0
        out['reads']=saved['reads']
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=x.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n');tmp.replace(x.out)
    save()
    stage='bind native basis'
    try:
        f=WeylFrame()
        right,nu,r=restore(f)
        rd=Dual([words[83]],ell[[-1]][None,:],lambda _:None,check_left=False).reader
        tf,e,_,norm=rd.high('symmetric_traceless','41000')
        assert tf.F.up==f.F.up and norm['E']==r['reused_left_highest']
        l=e[0]
        stage='missing raw literal directions for both direct lowers'
        span=list(range(42,83))
        pl=N.E.packets(f,[words[i] for i in span])
        fo,eo,ro,meta=rd.high(*OLD[:2])
        assert fo.F.up==f.F.up
        unc=[j for j in span if raw[OLD][j-42] is None]
        ix={j:i for i,j in enumerate(unc)}
        pp=[(ix[span[i]],a,b,q,e,c) for i,a,b,q,e,c in pl if span[i] in ix]
        def archived_or_read(name,f,h,e,rr,nn,pack,rows):
            if resume and name in out['reads']:
                [a]=out['reads'][name]['copies']
                assert [i for i,_ in a['cells']]==rows
                return [v for _,v in a['cells']]
            q=out['reads'][name]={}
            val,=read_literals(f,h,e,rr,nn,pack,rows,q,save)
            return val
        val=archived_or_read('40000_direct_lower',fo,(4,0,0,0,0),eo[0],ro,[4125],pp,unc)
        a=raw[OLD][:]
        for i,v in zip(unc,val,strict=True):a[i-42]=v
        assert all(x is not None for x in a[:-1]) and a[-1] is None
        a[-1]=int((tail['m']-ell[:-1]@a[:-1])%P)
        raw[OLD]=a
        out['reconstructed_40000_row83']=a[-1]
        val=archived_or_read('41000_direct_lower',f,H,l,[right[1]],[nu[1]],pl,span)
        d=np.array([*val, (tail['copy1']['s1']-ell[:-1]@val)%P],dtype=np.int64)
        raw[D1]=d.tolist()
        assert ell@d%P==tail['copy1']['s1']
        out['reconstructed_direct_41000_row83']=int(d[-1])
        stage='new direct upper complement of the two measured weights'
        parent=A.load(d9('panel83_weyl41000_direct'))
        V=np.array(parent['top_weights'],dtype=np.int64)
        ii=sorted(Q.B.minor(V)['cols'])
        assert len(ii)==2
        rc=[j for j in range(42) if j not in ii]
        chart=A.load(DOC/'p05_full32_metric_top_chart-20261203.json')['chart_rows']
        pk,_=LiteralWeyl(f).packets(chart,rc)
        rp={i:j for j,i in enumerate(rc)}
        pk=[(rp[i],*t) for i,*t in pk]
        val=archived_or_read('41000_direct_upper',f,H,l,[right[1]],[nu[1]],pk,rc)
        tx=np.zeros(42,dtype=np.int64)
        tx[rc]=val
        tx[ii]=Q.T.inverse(V[:,ii])@(np.array([28085,7797])-V@tx)%P
        assert (V@tx%P).tolist()==[28085,7797]
        out['reconstructed_upper_cells']=[[k,int(tx[k])] for k in ii]
        stage='new literal prefix of the two full-quadric columns'
        rc=list(range(42,81))
        cc=[words[i] for i in rc]
        pp=Q.packets(f,True,cc)+Q.packets(f,False,cc)
        q={}
        out['reads']['41000_both_full_lower']=q
        if x.literal_prefix:
            # Two right copies, one masked left/right transpose per actual
            # fresh literal row. Old W81/W82/W83 folds are not reread.
            from collections import defaultdict
            by=defaultdict(list)
            for j,*r0 in pp:by[j].append((0,*r0))
            q.update(method='disjoint fresh literal rows with both rights sharing a transpose',
                     rows=rc,completed=[],per_transaction_cap=Q.CAP,failed_full_prefix_not_replayed=True)
            U0=[[],[]]
            for j,row in enumerate(rc):
                ans={}
                q['completed'].append(dict(row=row,axis=ans))
                measure(f,by[j],[1],H,l,right,nu,FULL,ans,save,
                        x.out.with_name(x.out.stem+f'-row{row}-dots.json'))
                if 'values' not in ans:
                    raise RuntimeError(('disjoint literal row',row,ans.get('blocker')))
                for k,v in enumerate(ans['values']):U0[k].append(v)
        else:
            U0=read_literals(f,H,l,right,nu,pp,rc,q,save,direct=False)
        assert np.array_equal(W[:,39:],np.eye(3,dtype=np.int64))
        mat=np.array(U0,dtype=np.int64).T
        whole=np.vstack((mat,(M-W[:,:39]@mat)%P))
        assert np.array_equal(W@whole%P,M)
        for j,k in enumerate(FULL):raw[k]=whole[:,j].tolist()
        out['reconstructed_both_full_rows81_83']=whole[-3:].tolist()
        stage='materialize natural determinant and substitute whole 84-vector'
        ids,it,TC,_=N.top_system()
        topo=[ids[i] for i in it]
        U=np.array(A.load(DOC/'p05_full32_metric_b8_curvature_pilot-20261203.json')[
                                 'genuine_chart_square_in_natural_row_order'],dtype=np.int64)
        assert all(None not in raw[k] for k in topo)
        R=np.array([raw[k] for k in topo],dtype=np.int64).T
        Uinv=Q.T.inverse(U)
        tau=Uinv@tx%P
        assert int(tau[topo.index(OLD)])==28085
        q=d-R@tau
        assert ell@q%P==40911
        KK=np.column_stack((K,whole,q%P))
        assert J.determinant(KK,P)*8949%P==52470
        oldT=np.array([TC[:,ids.index(k)] if len(k)<5 else np.zeros(42,dtype=np.int64)
                       for k in piv],dtype=np.int64).T
        newT=np.column_stack((oldT,np.zeros((42,2),dtype=np.int64),tau))
        target=y[:84]
        t0=Uinv@target[:42]%P
        k0=Q.T.inverse(KK)@(target[42:]-R@t0)%P
        t1=(t0-newT@k0)%P
        assert int(k0[-1])==7187
        rawK=np.column_stack([raw[k] for k in piv+FULL+[D1]])%P
        assert np.array_equal((rawK-R@newT)%P,KK)
        X=np.block([[U,U@newT%P],[R,rawK]])
        c0=np.r_[t1,k0]
        assert J.determinant(X,P)==52470 and np.array_equal(X@c0%P,target)
        out.update(full_native_carry_materialized=True,wave_substitution_exact_mod_prime=True,
                   top_unit=8949,natural_unit84=52470,pinned_rows=list(range(84)),
                   all_target_values=target.tolist(),verified_product=(X@c0%P).tolist(),
                   selected_ids=topo+piv+FULL+[D1],top_tau_new_direct=tau.tolist(),top_matrix=U.tolist(),
                   top_ids=topo,kernel_ids=piv+FULL+[D1],btop=t1.tolist(),kernel_coefficients=k0.tolist(),
                   tau=newT.tolist(),corrected_kernel=KK.tolist(),raw_cache=list(raw.items()))
    except ERRORS as e:
        out['blocker']=dict(stage=stage,detail=repr(e))
    save()


if __name__=='__main__':
    main()
