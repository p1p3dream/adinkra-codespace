#!/usr/bin/env python3
"""One final-chart band after pricing the actual normalized dual restriction."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel100_103_two_functionals import (
    A,DOC,P,Q,N,L,Dual,ERRORS,context,top_projection,verify_paired_literal,fold,compress,
    graph,measure,projection_form,weyl,bivector_weyl,mix,sha,
)
from p05_full32_metric_d9_panel81_weyl_crosses import (
    B,Budget,build_masks,fused,literal_check,make_seeds,right_reverse,
)

TAIL='e992b33dc48f2a68340d9728ecb165cbeda7833a1a291b0ab259088c44f53e67'
SEALED_DUAL='c38e4bfc322a0950469fc748b95bf20b1262d0e92c3110196baa03b07d60d5ae'
CARRY101='4d610c5bb9fd689ed560f8563ae74942b4db17cdfff826deed57d9200c58a90b'
CHOICES=(
    ('symmetric_traceless','41111','direct',0),
    ('two_form','32111','direct',0),
    ('symmetric_traceless','21111','full',0),
)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('prior',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('--previous',type=Path,help='Read only the two other previously priced frames.')
    x=ap.parse_args()
    assert not x.out.exists() and sha(x.prior)==TAIL
    st=monotonic()
    b=A.load(x.prior)
    prior_costs=None
    if x.previous:
        assert sha(x.previous)==SEALED_DUAL
        q=A.load(x.previous)
        assert q['parent']==TAIL and q['projected_rank']==2 and q['augmented_rank']==3
        assert q['selected_highest']=='32111'
        prior_costs={(v['type'],v['highest'],v['mode']):v for v in q['preflights']}
        c101=DOC/'p05_full32_metric_d9_literal_101_substitution-20261204.json'
        c101_data=A.load(c101)
        assert sha(c101)==CARRY101 and c101_data['determinant_101']==4160
        assert c101_data['residual_0_103'][:101]==[0]*101 and c101_data['residual_0_103'][101:]==[16604,14284,25820]
    assert b['projected_rank']==2 and b['augmented_rank']==3
    carry=DOC/'p05_full32_metric_d9_materialized_100_weyl_roster-20261203.json'
    words,_,rows,wr,tops,piv,raw,R,E,U,T,_,W,C,r=context(carry,100)
    assert (L@r%P).tolist()==b['target']==[51509,25820]
    rw=L@W%P
    rd=Dual([words[j] for j in wr],rw,lambda _:None,check_left=False).reader
    ti,_,tt,_=N.top_system()
    denied={tuple(z['id']) for z in b['tested']}|set(tops+piv)
    choices=(CHOICES[0],CHOICES[2]) if x.previous else CHOICES
    candidates=[z for z in b['preflight'] if tuple(z[k] for k in ('type','highest','mode','left')) in choices]
    assert len(candidates)==len(choices) and all(not denied&set(map(tuple,z['ids'])) for z in candidates)
    var=dict(schema='p05-d9-restricted-normalized-dual-v1',parent=TAIL,carry=sha(carry),prime=P,
             cap=Q.CAP,rows=rows,lower_functionals=rw.tolist(),top_functionals=(-L@C%P).tolist(),
             target=b['target'],untouched_selected_cells=400,preflights=[],read_axes=[])
    if x.previous:
        var.update(previous_dual=SEALED_DUAL,retained_raw_101=CARRY101,retained_unit_101=4160,bands=[])
    def save():
        var.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        t=x.out.with_suffix('.tmp')
        t.write_text(json.dumps(var,sort_keys=True,indent=2)+'\n')
        t.replace(x.out)
    save()
    prepared=[]
    for p in candidates:
        typ,lab,mode,i=[p[k] for k in ('type','highest','mode','left')]
        h=tuple(map(int,lab))
        rec=dict(type=typ,highest=lab,mode=mode,ids=p['ids'],axes=[])
        var['preflights'].append(rec)
        save()
        try:
            f,le,rr,n=rd.high(typ,lab)
            form=bivector_weyl if typ=='two_form' else weyl
            if typ=='symmetric_traceless' and mode=='full':
                a=n['copy_normalization']
                back=Q.T.inverse(np.asarray(a['change_matrix'],dtype=np.int64))
                vv=[mix(rr,back[j]) for j in p['rights']]
            else:
                vv=[rr[j] for j in p['rights']]
            nu=[projection_form(f,v,form(f,v)) for v in vv]
            assert all(nu)
            if typ=='symmetric_traceless' and mode=='full':
                assert nu==[a['original_highest_copy_gram'][j][j] for j in p['rights']]
            rec.update(normalization=n,native_norms=nu,right_sizes=[len(v) for v in vv],
                       left_size=len(le[i]))
            wl=[words[j] for j in wr]
            pk0=N.E.packets(f,wl) if mode=='direct' else Q.packets(f,True,wl)+Q.packets(f,False,wl)
            pack_axes=[]
            for j in range(2):
                m=p['missing'][j]
                weights=np.zeros(len(wr),dtype=np.int64)
                weights[m]=rw[j,m]
                pp=fold(pk0,weights,0)
                cp,src=compress(pp,h,emit=True,nrows=1,work_cap=Q.CAP)
                pkt=[(0,w,w,dict(q),dict(e[0]),()) for w,q,e in src]
                pl=Q.FactoredPlan(f,h,{t[2] for t in pkt})
                gr=graph(pl,pkt)
                cc=Budget(sum(cp['arithmetic_work']))
                data,mask,proof=build_masks(f,pl,pkt,gr,cc,{})
                sizes=[len(le[i].keys()&data[mask[k]]) for k in gr[2][-1]]
                rr0=sum(len(v) for v in vv)
                # Price already-feasible exact transposes: pay the measured
                # mask construction, plus the genuine native pairing loop.
                # Left live intersections keep a zero root out of this quote.
                cost=cc.used+(rr0 if any(sizes) else 0)
                rec['axes'].append(dict(functional=j+1,measured_to_masks=cc.used,
                           signed_highest_root_intersections=sizes,native_pairing_terms=rr0,
                           charged_price_before_descents=cost,compressed_packet_sha256=cp['compressed_packet_digest'],
                           bound_mask_proof=proof))
                pack_axes.append((pl,pkt,gr,cc,data,mask))
                save()
            norm_cost=sum(a['charged_price_before_descents'] for a in rec['axes'])/len(vv)
            rec['actual_prefix_cost_per_normalized_copy']=norm_cost
            if prior_costs:
                prior=prior_costs[typ,lab,mode]
                assert prior['normalization']==rec['normalization'] and prior['native_norms']==nu
                assert prior['axes']==rec['axes'] and prior['actual_prefix_cost_per_normalized_copy']==norm_cost
                rec['matches_priced_normalized_masks']=True
            prepared.append((norm_cost,p,rec,f,le[i],vv,nu,form,pack_axes,pk0))
        except ERRORS as e:
            rec['preflight_blocker']=repr(e)
        save()
    if not prepared:
        var['blocker']='No shortlisted frame reached both native-mask pivots.'
        save()
        return
    def execute(pack,u,suffix):
        _,p,o,f,seed,rights,norms,form,axes,pk0=pack
        u.setdefault('read_axes',[])
        u['selected_ids']=p['ids']
        u['selected_type']=p['type']; u['selected_highest']=p['highest']; u['selected_mode']=p['mode']
        u['selected_norms']=norms
        h=tuple(map(int,p['highest']))
        try:
            for j,(pl,pkt,gr,cc,data,mask) in enumerate(axes):
                e0=dict(functional=j+1,fused_progress={})
                u['read_axes'].append(e0)
                dots,nodes=fused(f,pl,pkt,seed,gr,data,mask,cc,e0['fused_progress'])
                if dots:
                    e0['literal_signed_branch']=literal_check(f,pl,pkt,seed,gr[0],dots,nodes,cc)
                    assert e0['literal_signed_branch']['compared_nonzero']
                    fp=x.out.with_name(x.out.stem+suffix+f'-L{j+1}-dots.json')
                    fp.write_text(json.dumps([(*k,v) for k,v in sorted(dots.items())],separators=(',',':'))+'\n')
                    e0['dot_table']=sha(fp)
                    B.S.weyl=form
                    seeds0,info=make_seeds(f,pl,gr[0],dots,pkt,Q.CAP-cc.used)
                    cc.meter('right_seed_assembly',info['moves'])
                    cov,s=right_reverse(f,pl,seeds0,cc)
                    e0.update(right_seed=info,right_transpose=s)
                else:
                    cov={}
                contracted=[]
                for v,d in zip(rights,norms,strict=True):
                    cc.meter('native_pairing',len(v))
                    contracted.append(sum(c*cov.get(z,0) for z,c in v.items())*pow(d,-1,P)%P)
                e0.update(pairing_raw=contracted,matched_native_norms=norms,
                          charged=cc.used,meter=cc.note())
                save()
            K=list(map(tuple,p['ids']))
            vv=[]
            upp=[]
            for k in K:
                a=(raw.get(k,[])+[None]*len(wr))[:len(wr)]
                vv.append(a)
                co=tt[:,ti.index(k)] if p['mode']=='direct' else np.zeros(42,dtype=np.int64)
                hi=U@co%P
                assert np.array_equal(C@hi%P,top_projection(C,U,W@R%P,co))
                upp.append(hi)
            Z=np.array([a['pairing_raw'] for a in u['read_axes']],dtype=np.int64).T
            offsets=np.array([(rw@np.array([z or 0 for z in a])-L@(C@hi%P))%P for a,hi in zip(vv,upp,strict=True)])
            assert offsets.tolist()==p['cached_part']
            value=(Z+offsets)%P
            u['screened_pairs']=[dict(id=k,value=v.tolist()) for k,v in zip(K,value,strict=True)]
            # A nonzero may count only after independent full literal agreement.
            wanted=[j for j,v in enumerate(value) if v.any()]
            # One full-row control even if the paired screen has no gain.
            if not wanted:wanted=[0]
            rr0=defaultdict(list)
            for row,*q in pk0:rr0[row].append((0,*q))
            material=[]
            u['literal_materialization']=material
            for j,w in enumerate(wr):
                take=[k for k in wanted if vv[k][j] is None]
                if not take:continue
                a=dict(row=w,ids=[K[k] for k in take])
                material.append(a)
                pp=rr0[j]
                cp,src=compress(fold(pp,[1],0),h,emit=True,nrows=1,work_cap=Q.CAP)
                if not src:
                    a['values']=[0]*len(take)
                else:
                    pkt=[(0,z,z,dict(q),dict(e[0]),()) for z,q,e in src]
                    pl=Q.FactoredPlan(f,h,{z[2] for z in pkt})
                    rg=graph(pl,pkt)
                    measure(f,pp,[1],h,seed,[rights[k] for k in take],[norms[k] for k in take],a['ids'],
                            a,save,x.out.with_name(x.out.stem+suffix+f'-control-row{w}-dots.json'),
                            prepared=(cp,pkt,pl,rg),weyl_form=form)
                    if 'values' not in a:raise RuntimeError((w,a.get('blocker')))
                for k,val in zip(take,a['values'],strict=True):vv[k][j]=val
            checked=[dict(id=K[j],quotient=value[j].tolist(),
                          four_vector=verify_paired_literal(L,W,C,np.array(vv[j],dtype=np.int64),upp[j],value[j]).tolist())
                     for j in wanted]
            u['literal_checked']=checked
            M=np.array([a['quotient'] for a in checked],dtype=np.int64).T
            u['projected_rank']=Q.B.minor(M)['rank']+2
            u['augmented_rank']=Q.B.minor(np.column_stack((M,var['target'])))['rank']+2
        except ERRORS as e:
            u['blocker']=repr(e)
        save()

    if not x.previous:
        execute(min(prepared,key=lambda v:v[0]),var,'')
    else:
        # Execute the new distinct frames in fixed order, not the old winner.
        for typ,lab,mode,left in choices:
            u={}
            var['bands'].append(u)
            match=[v for v in prepared if tuple(v[1][k] for k in ('type','highest','mode','left'))==(typ,lab,mode,left)]
            if not match:
                u.update(selected_highest=lab,selected_mode=mode,blocker='native preflight unavailable')
                save()
                continue
            execute(match[0],u,'-'+lab+'-'+mode)
        completed=[z for u in var['bands'] for z in u.get('literal_checked',[])]
        G=np.array([z['quotient'] for z in completed],dtype=np.int64).reshape(-1,2).T
        var['projected_rank']=Q.B.minor(G)['rank']+2
        var['augmented_rank']=Q.B.minor(np.column_stack((G,var['target'])))['rank']+2
        screened=[z for u in var['bands'] for z in u.get('screened_pairs',[])]
        var['all_pairs_zero']=len(screened)==sum(len(v['ids']) for v in candidates) and not any(any(z['value']) for z in screened)
        var['genuine_new_columns']=len(screened)
        save()



if __name__=='__main__':
    main()
