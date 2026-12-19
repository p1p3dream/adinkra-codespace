#!/usr/bin/env python3
"""Price two fresh genuine families, then reduce the cheaper family against H."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
import gzip
import json
import resource
import subprocess
import numpy as np

from p05_full32_metric_d9_constraint_dual import (
    A,DOC,P,Q,J,N,L,context,verify_paired_literal,fold,compress,graph,measure,
    ew,ROOTS,push,H,RAW101,LiteralWeyl,bivector_weyl,ERRORS,sha,multadd,read_highs,
    B,Budget,build_masks,fused,literal_check,make_seeds,right_reverse,TwoFrame,highest_rows,
)
from p05_full32_metric_d9_panel92_95_weyl_roster import WeylFrame,INVENTORY,weyl

PRIOR='5a320644f372cb5a288c3e756cf427dcac58b5280197a9caf8a56248968cc30c'
TWO='b9e17955f5692fd68c5818ae7f712ae9efa8fdb29143a2781d104d6c47450562'


def right_rows(frame):
    ks=frame.basis(ew(tuple(2*x for x in H)))
    assert 1<=len(ks)<=13000
    table=defaultdict(dict)
    for j,k in enumerate(ks):
        for i,t in enumerate(ROOTS):
            for b,v in frame.act(k,t).items():table[i,b][j]=v
        for b,v in frame.trace(k):push(table[b],j,v)
    return ks,[r for r in table.values() if r]


def packets_for(b,wl,chart):
    f,mode=b
    if mode=='full':
        lower=Q.packets(f,True,wl)+Q.packets(f,False,wl)
        return lower,None
    upper,_=LiteralWeyl(f).packets(A.load(chart)['chart_rows'],range(42))
    return N.E.packets(f,wl),upper


def readrow(line):
    q,*v=map(int,line.split())
    assert len(v)==2*q
    return dict(zip(v[::2],v[1::2],strict=True))


def solver(exe,keys,hr,expect,queries):
    def line(z):
        return str(len(z))+' '+' '.join(f'{k} {v}' for k,v in sorted(z.items()))+'\n'
    text=f'{len(keys)} {len(hr)} {expect} {len(queries)}\n'
    text+=''.join(line(z) for z in hr)+''.join(line(z) for z in queries)
    out=subprocess.run([str(exe)],input=text,text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    if out.returncode:
        raise RuntimeError(out.stderr.strip())
    head, piv, *rows=out.stdout.splitlines()
    n,m,rk,minor,moves,live,entries,q=map(int,head.split())
    assert n==len(keys) and m==len(hr) and n-rk==expect and q==len(queries) and minor
    pivots=sorted(readrow(piv).items())
    red=[]
    for j,z in enumerate(queries):
        rem,lm,v=map(readrow,rows[3*j:3*j+3])
        t=rem.copy()
        for a,c in lm.items():multadd(t,hr[a],c)
        assert t==z
        val=0
        if v:
            assert rem and all(not sum(c*v.get(j,0) for j,c in r.items())%P for r in hr)
            val=sum(c*v.get(i,0) for i,c in z.items())%P
            assert val
        else:assert not rem
        red.append(dict(raw_covector=sorted(z.items()),remainder=sorted(rem.items()),
                        row_span_multipliers=sorted(lm.items()),witness_coefficients=sorted(v.items()),
                        witness_read=val))
    return red,dict(shape=[m,n],rank=rk,unit_minor=minor,raw_pivot_map=pivots,work=moves,
                    live=live,input_entries=entries,kernel_dimension=expect)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('prior',type=Path)
    p.add_argument('out',type=Path)
    x=p.parse_args()
    assert not x.out.exists() and sha(x.prior)==PRIOR
    now=monotonic()
    prior=A.load(x.prior)
    assert prior['unread']['all_six_unread_rights_annihilated'] and prior['all_selected_crosses_untouched']==400
    p101=DOC/'p05_full32_metric_d9_literal_101_substitution-20261204.json'
    assert sha(p101)==RAW101 and A.load(p101)['determinant_101']==4160
    carry=DOC/'p05_full32_metric_d9_materialized_100_weyl_roster-20261203.json'
    words,_,rows,wr,top,piv,raw,R,_,U,_,_,W,C,r=context(carry,100)
    lw=L@W%P;lc=L@C%P
    assert (L@r%P).tolist()==[51509,25820] and np.array_equal(C@U%P,W@R%P)
    wl=[words[j] for j in wr]
    chart=DOC/'p05_full32_metric_top_chart-20261203.json'
    out=dict(schema='p05-d9-constraint-family-actual-price-v1',prior=PRIOR,retained101=RAW101,
             cap=Q.CAP,prime=P,rows=rows,unchanged_selected_crosses=400,target=[51509,25820],
             prices=[],unselected_blocks_not_asserted_zero=True)
    def save():
        out.update(seconds=monotonic()-now,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        fi=x.out.with_suffix('.tmp')
        fi.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
        fi.replace(x.out)
    save()
    stage='archive left kernel'
    try:
        ref=DOC/'p05_full32_metric_b8_two_form_promote-20261203.json'
        assert sha(ref)==TWO
        d=next(v for v in A.load(ref)['blocks'] if v['weight']=='32111')
        proof={j:d['highest'][k] for j,k in [('E','left'),('R','right')]}
        assert prior['constraint_system']['left_highest_unit']==proof['E']['minor']
        src=next(s.parent for s in Path('/tmp').glob('p05*/32111/R-highest.in')
                 if sha(s)==proof['R']['input_sha256'] and sha(s.with_suffix('.out'))==proof['R']['output_sha256'])
        ft=TwoFrame(); fw=WeylFrame()
        le,_=read_highs(src,H,ft,proof)
        assert len(le)==2 and fw.F.up==ft.F.up and fw.F.down==ft.F.down
        for a in le:
            for g in ft.F.up:
                z={}
                for k,c in a.items():
                    for j,d0 in Q.B.B.ext_act(k,g).items():push(z,j,c*d0)
                assert not z
        char=next(z for z in A.load(INVENTORY)['inventory'] if tuple(z['highest_weight'])==H)
        assert char['right_multiplicity']==24 and char['left_multiplicity']==2
        out['left_binding']=dict(reference=TWO,left=proof['E'],weyl_same_literal_exterior_action=True)
        opts=[('two_form_full',ft,'full',bivector_weyl,6),('weyl_direct',fw,'direct',weyl,24)]
        viable=[]
        def prepare(f,mode):
            pp,up=packets_for((f,mode),wl,chart)
            folded=[]
            for i in range(2):
                folded+=fold(pp,lw[i],i)
                if up is not None:folded+=fold(up,-lc[i]%P,i)
            z,src=compress(folded,H,emit=True,nrows=2,work_cap=Q.CAP)
            pkt=[];ax=[]
            for w,y,e in src:
                for i,r0 in enumerate(e):
                    if r0:
                        pkt.append((0,w,w,dict(y),dict(r0),()))
                        ax.append(i)
            del folded,src
            return z,pkt,ax
        def seeds_for(f,mode,form,plan,pkt,ax,gr,data,mask,cc,lr,details):
            old=cc.used
            progress={}
            v,nd=fused(f,plan,pkt,le[lr],gr,data,mask,cc,progress)
            details.update(left_moves=cc.used-old,nonzero_dots=len(v))
            if v:
                details['signed_control']=literal_check(f,plan,pkt,le[lr],gr[0],v,nd,cc)
                assert details['signed_control']['compared_nonzero']
            before=plan.work
            seed=[]
            B.S.weyl=form
            for i in range(2):
                rows=[j for j,a in enumerate(ax) if a==i]
                ix={j:k for k,j in enumerate(rows)}
                pp=[pkt[j] for j in rows]
                vr={(j,ix[k]):c for (j,k),c in v.items() if k in ix}
                g=graph(plan,pp)
                u,rr=make_seeds(f,plan,g[0],vr,pp,Q.CAP-cc.used)
                cc.meter('seed_assembly',rr['moves'])
                seed.append(u)
            details.update(selected_gram_rhs_work=plan.work-before,charged_through_seeds=cc.used)
            return seed
        for label,f,mode,form,n in opts:
            p0=dict(family=label,mode=mode,right_slice=len(f.basis(ew(tuple(2*t for t in H)))),
                    left_copies=2,right_character_dimension=n)
            out['prices'].append(p0)
            save()
            substage='combined literal packets'
            plan=None
            cc=None
            try:
                z,pkt,ax=prepare(f,mode)
                target={r[2] for r in pkt}
                substage='selected Gram'
                p0.update(packets=[ax.count(0),ax.count(1)],compressed_packet_sha256=z['compressed_packet_digest'])
                plan=Q.FactoredPlan(f,H,target)
                p0.update(selected_gram_plan_moves=plan.work,selected_gram_phases=dict(plan.by_phase))
                substage='actual left-0 masked descent and RHS price'
                gr=graph(plan,pkt)
                cc=Budget(sum(z['arithmetic_work']))
                data,mask,pf=build_masks(f,plan,pkt,gr,cc,{})
                zz=dict(left_copy=0,after_masks=cc.used,mask=pf)
                p0['left_price']=zz
                seed=seeds_for(f,mode,form,plan,pkt,ax,gr,data,mask,cc,0,zz)
                price=cc.used+plan.work
                p0.update(feasible_price=price,used_only_left_copy=0)
                viable.append((price,label,f,mode,form,n,plan,pkt,ax,gr,cc,data,mask,seed,zz))
            except ERRORS as e:
                p0['blocker']=dict(stage=substage,detail=repr(e))
                if plan:p0['abstract_moves_at_stop']=plan.work
                if cc:p0['physical_moves_at_stop']=cc.used
            save()
        if not viable:
            out['blocker']='Neither actual left/Gram price completed under the existing caps.'
            save()
            return
        price,label,f,mode,form,n,plan,pkt,ax,gr,cc,data,mask,seed,zz=min(viable,key=lambda z:z[0])
        got=dict(family=label,mode=mode,actual_cost_choice=price,axes=[],left_results=[],complete=False)
        out['selected']=got
        save()
        stage='selected genuine raw highest and trace equations'
        keys,hr=right_rows(f)
        if mode=='full':
            k0,r0=highest_rows(src/'R-highest.in',ft,proof['R'])
            assert keys==k0 and hr==r0
        ki={k:i for i,k in enumerate(keys)}
        fi=x.out.with_name(x.out.stem+'-H.json.gz')
        fi.write_bytes(gzip.compress((json.dumps(dict(keys=keys,H=[sorted(z.items()) for z in hr]),
                        separators=(',',':'))+'\n').encode(),mtime=0))
        got.update(exact_H_archive=sha(fi),constraint_shape=[len(hr),len(keys)],
                   constraint_nnz=sum(map(len,hr)))
        save()
        stage='selected right adjoint'
        if len(viable)>1:
            del viable
        cov=[]
        for lr in range(2):
            left=dict(left_copy=lr)
            got['left_results'].append(left)
            save()
            try:
                if lr:
                    seed=seeds_for(f,mode,form,plan,pkt,ax,gr,data,mask,cc,lr,left)
                else:
                    left.update(reused_priced_left_descent=True,price=zz)
                for i in range(2):
                    h,stats=right_reverse(f,plan,seed[i],cc)
                    assert set(h)<=set(ki)
                    cov.append((lr,i,{ki[k]:v for k,v in h.items()}))
                    left.setdefault('axes',[]).append(dict(axis=i+1,right=stats,physical_charge=cc.used,
                                                            raw_covector=sorted(cov[-1][2].items())))
                    save()
            except ERRORS as e:
                left['blocker']=repr(e)
                break
        if not cov:
            out['blocker']='Selected family produced no complete raw adjoint.'
            save()
            return
        stage='sparse row-space certificate'
        with TemporaryDirectory(prefix='p05-constraint-family-') as tmp:
            exe=Path(tmp)/'reduce'
            cpp=Path(__file__).with_name('p05_full32_metric_d9_constraint_rows.cpp')
            subprocess.run(['clang++','-O3','-std=c++17',str(cpp),'-o',str(exe)],check=True)
            red,rs=solver(exe,keys,hr,n,[z for _,_,z in cov])
            got.update(sparse_solver=sha(cpp),constraint_rank=rs,right_character_dimension=n)
            if mode=='direct':
                got['lorentz_character_binding']=dict(inventory=sha(INVENTORY),entry=char,
                    gamma_trace_bianchi_and_weyl_trace=True)
        for a,(lr,i,z) in zip(red,cov,strict=True):
            a.update(left_copy=lr,functional=i+1)
            got['axes'].append(a)
        got.update(root_plan_and_rhs_moves=plan.work,physical_charge=cc.used,complete=len(red)==4)
        got['zero_left_copies']=[i for i in (0,1) if len([a for a in red if a['left_copy']==i and not a['remainder']])==2]
        save()
        if any(z['remainder'] for z in red):
            stage='genuine literal witness verification'
            zz=next(z for z in red if z['remainder'])
            lr=zz['left_copy']
            assert len([t for t in red if t['left_copy']==lr])==2
            a=dict(zz['witness_coefficients'])
            v={keys[k]:z for k,z in a.items()}
            expected=np.array([sum(a.get(k,0)*b for k,b in t['raw_covector'])%P for t in red if t['left_copy']==lr])
            # The right vector is an actual highest kernel vector. The map is
            # linear without a Gram rescaling, so norm=1 means raw evaluation.
            assert expected.any()
            g=dict(left=lr,free_slot_support=sorted(a.items()),paired=expected.tolist(),new_literal_cells=[])
            got['witness']=g
            save()
            pp,pu=packets_for((f,mode),wl,chart)
            bank=defaultdict(list)
            for i,*z in pp:bank[i+42].append((0,*z))
            if pu is not None:
                for i,*z in pu:bank[i].append((0,*z))
            V=[]
            for i in range(104):
                pk0=bank[i]
                z,src0=compress(fold(pk0,[1],0),H,emit=True,nrows=1,work_cap=Q.CAP)
                d0=dict(row=i)
                if not src0:
                    d0['values']=[0]
                else:
                    kk=[(0,w,w,dict(q),dict(e[0]),()) for w,q,e in src0]
                    pl=Q.FactoredPlan(f,H,{k[2] for k in kk})
                    gh=graph(pl,kk)
                    measure(f,pk0,[1],H,le[lr],[v],[1],[(label,lr)],d0,save,
                            x.out.with_name(x.out.stem+f'-witness-row{i}-dots.json'),
                            prepared=(z,kk,pl,gh),weyl_form=form)
                    if 'values' not in d0:raise RuntimeError((i,d0.get('blocker')))
                V.append(d0['values'][0])
                g['new_literal_cells'].append(d0)
            full=verify_paired_literal(L,W,C,np.array(V[42:]),np.array(V[:42]),expected)
            g['verified_full_Schur']=full.tolist()
            save()
    except (*ERRORS,subprocess.CalledProcessError) as e:
        out['blocker']=dict(stage=stage,detail=repr(e))
        save()


if __name__=='__main__':
    main()
