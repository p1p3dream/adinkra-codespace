#!/usr/bin/env python3
"""Complete only the two remaining natural axes of the shared 31111 banks."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_shared31111 import (
    A,B,N,P,Q,J,CAR81,ERRORS,Dual,compress,inputs,load,Budget,graph,build_masks,fused,literal_check,
    make_seeds,right_reverse,fold,projection_form,mix,H,BANKS)

PRE='95417fbfd629d7ee6068c10d72727cf263d2a09f63d02cd3702d1855310e7dc1'


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    start=monotonic()
    d=Q.DOC/'p05_full32_metric_d9_genuine_panel81_radical_shared-20261203'
    a=d.with_suffix('.json')
    assert N.W.digest(a)==PRE
    q=A.load(a)
    s=d.with_name(d.name+'-shared.json')
    assert N.W.digest(s)==q['shared']
    old=A.load(s)
    assert q['selected_axis']==82 and q['all_ten_fresh_slots_zero_on_selected_axis']
    _,_,_,W,rho,raw,piv,G,K,ctl=load()
    words,_=inputs()
    wl=[words[j] for j in range(42,84)]
    rd=Dual(wl,W,lambda _:None,check_left=False).reader
    data={typ:rd.high(typ,'31111') for typ in BANKS}
    f,e,_,n=data[BANKS[0]]
    f1,e1,_,n1=data[BANKS[1]]
    assert e==e1 and f.F.down==f1.F.down and n['E']==n1['E']==old['left_seed_sha256']
    allids={t:[(t,'31111',0,j,'full') for j in range(len(data[t][2]))] for t in BANKS}
    fresh={t:[k for k in allids[t] if k not in piv] for t in BANKS}
    assert json.loads(json.dumps(fresh))==old['unread']
    keys=fresh[BANKS[0]]+fresh[BANKS[1]]
    assert len(keys)==10
    out=dict(schema='p05-d9-panel81-31111-crosses-v1',parent=PRE,carry=CAR81,prime=P,old_unit=16507,
             residual=rho.tolist(),old_row82_preserved_without_replay=True,current_axes=[81,83],
             ids=keys,axis_results={},axis_preflights=[],cap=Q.CAP,left_seed_sha256=n['E'])
    def save():
        out.update(seconds=monotonic()-start,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=x.out.with_suffix('.tmp');tmp.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n');tmp.replace(x.out)
    save()
    p0=Q.packets(f,True,wl)+Q.packets(f,False,wl)
    p1=Q.packets(f1,True,wl)+Q.packets(f1,False,wl)
    # Compare each requested weighted stream, not the already measured row 82.
    bank=[]
    for i in (0,2):
        q0=fold(p0,W[i],0)
        assert q0==fold(p1,W[i],0)
        z,s=compress(q0,H,emit=True,nrows=1,work_cap=Q.CAP)
        pk=[(0,w,w,dict(q),dict(e[0]),()) for w,q,e in s]
        pls=[Q.FactoredPlan(data[t][0],H,{q[2] for q in pk}) for t in BANKS]
        p,p1n=pls
        gr=graph(p,pk)
        assert p.path==p1n.path and gr==graph(p1n,pk)
        assert p.G.keys()==p1n.G.keys() and all(np.array_equal(v,p1n.G[k]) for k,v in p.G.items())
        # Memoized masks depend on the sets of exterior keys, not on the
        # scalar coefficients or the right polynomial factors.
        mask0={}
        for _,_,w,_,E in [(r[0],r[1],r[2],r[3],r[4]) for r in pk]:
            mask0.setdefault(w,set()).update(E)
        fp=sha256(json.dumps(sorted((w,sorted(s)) for w,s in mask0.items()),separators=(',',':')).encode()).hexdigest()
        prep=sum(z['arithmetic_work'])
        out['axis_preflights'].append(dict(row=81+i,preparation=prep,outgoing_mask_id=fp,
              weights=len(mask0),packet_sha256=z['compressed_packet_digest'],graph_nodes=len(gr[1])))
        bank.append((i,prep,pk,pls,gr,fp))
        save()
    del p0,p1
    out.update(outgoing_masks_equal=bank[0][-1]==bank[1][-1],
              common_each_axis=dict(literal_highest=True,literal_lowering=True,transported_packets=True,abstract_grams=True))
    mask_cache={}
    for i,prep,pk,pls,gr,fp in bank:
        a={'mask_progress':{},'fused_progress':{},'new_columns':[]}
        out['axis_results'][str(81+i)]=a
        c=Budget(prep)
        stage='actual masks'
        try:
            # Same masks are reusable only if the actual descendant path
            # graph is identical as well.
            path_id=tuple(pls[0].path)
            h=(fp,path_id)
            if h in mask_cache:
                d,m,st=mask_cache[h]
                a['reused_literal_masks']=True
            else:
                d,m,st=build_masks(f,pls[0],pk,gr,c,a['mask_progress'])
                if bank[0][-1]==bank[1][-1]:mask_cache[h]=(d,m,st)
                a['reused_literal_masks']=False
            a.update(mask=st,moves_after_masks=c.used)
            root=gr[2][-1]
            a['root_intersections']=[len(e[0].keys()&d[m[j]]) for j in root]
            assert root
            if not any(a['root_intersections']):
                a.update(empty_root_intersection=True,skipped_right=True,
                         new_columns=[dict(id=k,value=0,structural=True) for k in keys])
                continue
            stage='one common left descent'
            vs,nodes=fused(f,pls[0],pk,e[0],gr,d,m,c,a['fused_progress'])
            if not vs:
                a.update(empty_dot_table=True,skipped_right=True,
                         new_columns=[dict(id=k,value=0,structural=True) for k in keys])
                continue
            ds=x.out.with_name(x.out.stem+f'-row{81+i}-dots.json')
            ds.write_text(json.dumps([(*k,v) for k,v in sorted(vs.items())],separators=(',',':'))+'\n')
            z=literal_check(f,pls[0],pk,e[0],gr[0],vs,nodes,c)
            assert z['compared_nonzero']
            a.update(literal_dot_table=N.W.digest(ds),literal_branch=z,right=[])
            save()
            for typ,pl in zip(BANKS,pls,strict=True):
                stage=('native right transpose',typ)
                F,_,v,n0=rd.high(typ,'31111')
                cost=c.used
                r,q=make_seeds(F,pl,gr[0],vs,pk,Q.CAP-c.used)
                c.meter('right_seed_assembly',q['moves'])
                b,r0=right_reverse(F,pl,r,c)
                p0=n0['copy_normalization']
                if typ==BANKS[0]:
                    nu=p0['unit_norms']
                else:
                    nu=np.diag(np.array(p0['original_highest_copy_gram'],dtype=np.int64)).tolist()
                    v=[mix(v,j) for j in Q.T.inverse(np.array(p0['change_matrix'],dtype=np.int64))]
                for j,(u,norm) in enumerate(zip(v,nu,strict=True)):
                    f0=B.S.weyl(F,u)
                    c.meter('native_norm',len(f0))
                    assert projection_form(F,u,f0)==norm and norm
                    c.meter('highest_pairing',len(u))
                    k=allids[typ][j]
                    q0=sum(v*b.get(k,0) for k,v in u.items())*pow(norm,-1,P)%P
                    if k in piv:
                        assert q0==W[i]@np.array(raw[k])%P==0
                    else:a['new_columns'].append(dict(id=k,value=q0,native_norm=norm))
                a['right'].append(dict(type=typ,normalization=n0,moves=c.used-cost,proof=r0))
                save()
        except ERRORS as e0:
            a['blocker']=dict(stage=stage,detail=repr(e0))
        finally:
            a.update(charged=c.used,meter=c.note())
            save()
    y0={k:{82:0} for k in keys}
    for j,a in out['axis_results'].items():
        for z in a['new_columns']:y0[z['id']][int(j)]=z['value']
    got=[k for k,v in y0.items() if len(v)==3]
    H0=np.array([[y0[k][j] for k in got] for j in (81,82,83)],dtype=np.int64)
    x0=Q.B.minor(H0)
    out.update(complete_ids=got,natural_columns=H0.tolist(),rank=x0['rank'],
               augmented_rank=Q.B.minor(np.column_stack((H0,rho)))['rank'],
               any_tensor_gain=any(v for z in y0.values() for v in z.values()))
    if x0['rank']:
        I=sorted(x0['rows']);d=J.determinant(H0[np.ix_(I,x0['cols'])],P)
        assert d
        out['natural_subminor']=dict(rows=[81+i for i in I],ids=[got[j] for j in x0['cols']],det=d,unit=16507*d%P)
    save()


if __name__=='__main__':
    main()
