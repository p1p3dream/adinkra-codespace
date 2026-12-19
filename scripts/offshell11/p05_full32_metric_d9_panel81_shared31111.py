#!/usr/bin/env python3
"""Compare the two genuinely unread 31111 banks on one natural quotient axis."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_radical import A,B,N,P,Q,J,PRE,CAR81,ERRORS,Dual,compress,inputs,load,left_transpose
from p05_full32_metric_d9_final80_full31100 import (
    Budget,graph,build_masks,fused,literal_check,make_seeds,right_reverse,fold,projection_form)
from p05_full32_metric_d9_schur_continuation import mix
from p05_full32_metric_b8_traceless_block import weight_multiplicity,ew

H=(3,1,1,1,0)
BANKS=['two_form','symmetric_traceless']


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('radical',type=Path)
    ap.add_argument('out',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    start=monotonic()
    prev,old,ca,W,rho,raw,piv,G,K,ctl=load()
    rad=A.load(x.radical)
    assert rad['parent']==PRE and rad['carry']==CAR81 and rad['both_new_radical_zero']
    assert len(rad['results'])==2
    assert all(r['natural']==(W@np.array(r['raw'],dtype=np.int64)%P).tolist()==[0]*3 for r in rad['results'])
    w,_=inputs()
    wl=[w[i] for i in range(42,84)]
    rd=Dual(wl,W,lambda _:None,check_left=False).reader
    data={t:rd.high(t,'31111') for t in BANKS}
    f,e,u,n=data[BANKS[0]]
    f1,e1,u1,n1=data[BANKS[1]]
    assert e==e1 and len(e)==1 and f.F.down==f1.F.down
    assert n['E']==n1['E'] and len(u)==5 and len(u1)==7
    allids={t:[(t,'31111',0,j,'full') for j in range(len(data[t][2]))] for t in BANKS}
    fresh={t:[k for k in allids[t] if k not in piv and k not in raw] for t in BANKS}
    assert all(len(z)==5 for z in fresh.values())
    assert all(k in piv and not (W@np.array(raw[k])%P).any() for k in allids[BANKS[1]][:2])
    assert all(k not in piv for k in allids[BANKS[0]])
    out=dict(schema='p05-d9-panel81-shared31111-v1',parent=PRE,carry=CAR81,radical=N.W.digest(x.radical),
             prime=P,old_unit=16507,residual=rho.tolist(),cap=Q.CAP,unread=fresh,axis_preflights=[],
             literal_left_seed_equal=True,literal_lowering_equal=True,left_seed_sha256=n['E'],
             old_pivot_zero_control=True,right_results=[],no_historical_completed_read_replay=True)
    c=None
    def save():
        out.update(seconds=monotonic()-start,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        if c is not None:out.update(charged=c.used,meter=c.note())
        tmp=x.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n');tmp.replace(x.out)
    save()

    def fallback(w):
        from p05_full32_metric_b8_curvature_pilot import WeylFrame,inventory
        ff=WeylFrame()
        pp=fold(Q.packets(ff,True,wl)+Q.packets(ff,False,wl),w,0)
        planned=[]
        # Favor the narrow high-weight Weyl slices where the actual
        # highest-equation input fits the existing slice cap.
        for t in inventory():
            h=tuple(t['highest_weight'])
            if h[0]!=4 or h==(4,0,0,0,0):continue
            w0=ew(tuple(2*x for x in h))
            inds=sum(len(ff.poly.get(w0-v,())) for v in ff.geo['vweights'])
            uv=sum(weight_multiplicity(h,p[2])*(len(p[3])+len(p[4])) for p in pp)
            if not uv:continue
            planned.append(dict(highest=''.join(map(str,h)),literal_right_slice=inds,left_copies=t['left_multiplicity'],
                       right_copies=t['right_multiplicity'],packet_proxy=uv,
                       feasible_input_slice=inds<=13000))
        good=[d for d in planned if d['feasible_input_slice']]
        if good:
            v=min(good,key=lambda a:(a['packet_proxy'],a['literal_right_slice'],a['highest']))
            h=tuple(map(int,v['highest']))
            z=compress(pp,h,nrows=1,work_cap=Q.CAP)
            v=dict(v,compression_moves=sum(z['arithmetic_work']),weighted_exterior=z['multiplicity_weighted_entries_after'][0])
            out['costed_unbound_weyl']=dict(selected=v,options=planned,no_contraction=True,
                next_binding='reuse literal Weyl polarization; solve both sparse highest constraints with archived multiplicities and unit minor under existing caps')
        else:
            out['costed_unbound_weyl']=dict(options=planned,no_contraction=True,blocker='no supported high Weyl slice within the existing input cap')
        save()

    stage='common packet binding'
    k=None
    try:
        p0=Q.packets(f,True,wl)+Q.packets(f,False,wl)
        p1=Q.packets(f1,True,wl)+Q.packets(f1,False,wl)
        assert p0==p1
        del p1
        out['both_literal_packet_streams_equal']=True
        choices=[]
        for i,w0 in enumerate(W):
            stage=('cost natural quotient axis',81+i)
            pp=fold(p0,w0,0)
            q,r=compress(pp,H,emit=True,nrows=1,work_cap=Q.CAP)
            pk=[(0,w,w,dict(v),dict(e[0]),()) for w,v,e in r]
            plan=Q.FactoredPlan(f,H,{t[2] for t in pk})
            pl1=Q.FactoredPlan(f1,H,{t[2] for t in pk})
            x0=graph(plan,pk);x1=graph(pl1,pk)
            assert plan.path==pl1.path and x0==x1 and plan.G.keys()==pl1.G.keys()
            assert all(np.array_equal(m,pl1.G[w]) for w,m in plan.G.items())
            prep=sum(q['arithmetic_work'])
            z=dict(row=81+i,preparation=prep,weighted_exterior=q['multiplicity_weighted_entries_after'][0],
                   graph_nodes=len(x0[1]),compressed_packet_sha256=q['compressed_packet_digest'])
            out['axis_preflights'].append(z)
            cost=z['weighted_exterior']+prep
            choices.append((cost,i,plan,pl1,pk,x0,z))
            save()
        _,k,pl0,pl1,pk,gr,cfg=min(choices,key=lambda t:t[:2])
        out.update(selected_axis=81+k,axis_selection='minimum compression plus weighted exterior proxy',
                   same_descendant_plan=True,same_abstract_grams=True,mask_progress={},fused_progress={})
        c=Budget(cfg['preparation'])
        stage='shared actual masks'
        save()
        d,m,st=build_masks(f,pl0,pk,gr,c,out['mask_progress'])
        out.update(shared_masks=st,moves_after_masks=c.used)
        save()
        stage='shared actual left descendants'
        vals,nodes=fused(f,pl0,pk,e[0],gr,d,m,c,out['fused_progress'])
        roots=gr[2][-1]
        out['literal_root_intersection_counts']=[len(e[0].keys()&d[m[j]]) for j in roots]
        del d,m
        out['moves_after_left']=c.used
        ds=x.out.with_name(x.out.stem+'-dots.json')
        ds.write_text(json.dumps([(*k,v) for k,v in sorted(vals.items())],separators=(',',':'))+'\n')
        out['literal_dot_table']=N.W.digest(ds)
        save()
        if not vals and not any(out['literal_root_intersection_counts']):
            assert out['fused_progress']['completed'] and not out['fused_progress']['peak']
            out.update(common_left_reused=True,zero_root_intersection=True,
                       all_ten_fresh_slots_zero_on_selected_axis=True)
            save()
            return
        ctl=literal_check(f,pl0,pk,e[0],gr[0],vals,[j for j in nodes if pl0.path[j][1]>=0],c)
        assert ctl['compared_nonzero'] and ctl['root_path']
        out['literal_branch']=ctl
        out['common_left_reused']=True
        # Complete both cheap right transposes if affordable. They use the
        # same actual left table but different right polarizations and norms.
        for t,pl in zip(BANKS,(pl0,pl1),strict=True):
            stage=('right Gram transpose',t)
            f0,_,hi,n0=rd.high(t,'31111')
            before=c.used
            v0,z0=make_seeds(f0,pl,gr[0],vals,pk,Q.CAP-c.used)
            c.meter('right_seed_assembly',z0['moves'])
            dual,q0=right_reverse(f0,pl,v0,c)
            prop=n0['copy_normalization']
            if t==BANKS[0]:
                norms=prop['unit_norms']
                vec=hi
            else:
                rd0=Q.T.inverse(np.array(prop['change_matrix'],dtype=np.int64))
                norms=np.diag(np.array(prop['original_highest_copy_gram'],dtype=np.int64)).tolist()
                vec=[mix(hi,r) for r in rd0]
            r=[]
            for j,(h,norm) in enumerate(zip(vec,norms,strict=True)):
                ww=B.S.weyl(f0,h)
                c.meter('unit_norm_terms',len(ww))
                assert projection_form(f0,h,ww)==norm and norm
                c.meter('highest_terms',len(h))
                a=sum(z*dual.get(k,0) for k,z in h.items())%P
                v=a*pow(norm,-1,P)%P
                key=allids[t][j]
                if key in piv:assert v==int(W[k]@np.array(raw[key])%P)==0
                r.append(dict(id=key,value=v,native_norm=norm,fresh=key in fresh[t]))
            out['right_results'].append(dict(type=t,normalization=n0,metered_right=c.used-before,
                                            right_seeds=z0,right_transpose=q0,slots=r))
            save()
        gain=[z for y in out['right_results'] for z in y['slots'] if z['fresh'] and z['value']]
        if gain:
            z=gain[0]
            out['singleton_gain']=dict(id=z['id'],row=81+k,value=z['value'],unit=16507*z['value']%P,
                     coefficient=int(rho[k])*pow(z['value'],-1,P)%P)
            save()
            # One selected column only: materialize its missing crosses and
            # literal prefix using a normalized shared right calculation.
            stage=('materialize selected singleton',z['id'])
            t,lab,i,j,mode=z['id'];f0,lo,ri,nn=rd.high(t,lab)
            she=nn['copy_normalization']
            v=ri[j] if t==BANKS[0] else mix(ri,Q.T.inverse(np.array(she['change_matrix'],dtype=np.int64))[j])
            z0,src=compress(p0,H,emit=True,nrows=42,work_cap=Q.CAP)
            prep=sum(z0['arithmetic_work'])
            base=[(0,w,w,dict(q),{},()) for w,q,e in src]
            plan=Q.FactoredPlan(f0,H,{t[2] for t in base})
            d0,proof=B.S.full_right(f0,plan,v,base,Q.CAP-prep)
            assert proof['norm_inverse']*z['native_norm']%P==1
            charge=prep+proof['moves']
            m=dict(id=z['id'],right=proof,preparation=prep,reads=[])
            out['materialized_singleton']=m;save()
            values=[]
            for i,(row) in enumerate(range(42,84)):
                q=[(0,w,w,{},dict(e[i]),()) for w,p,e in src]
                r={k:{p:v for p,v in d.items() if q[p][4]} for k,d in d0.items()}
                yy,ex=left_transpose(f0,plan,lo,q,{k:d for k,d in r.items() if d},Q.CAP-charge)
                assert charge+ex['moves']<=Q.CAP
                m['reads'].append(dict(row=row,value=yy[0],charged=charge+ex['moves']))
                values.append(yy[0]);save()
            v=W@np.array(values,dtype=np.int64)%P
            assert v[k]==z['value']
            m.update(raw=values,natural=v.tolist())
        else:
            out['all_ten_fresh_slots_zero_on_selected_axis']=True
    except ERRORS as ex:
        out['blocker']=dict(stage=stage,detail=repr(ex))
        save()
        if not out.get('right_results') and k is not None:
            try:fallback(W[k])
            except ERRORS as e0:out['fallback_preflight_blocker']=repr(e0)
    save()


if __name__=='__main__':
    main()
