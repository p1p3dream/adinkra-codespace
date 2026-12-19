#!/usr/bin/env python3
"""Read the two outstanding natural axes with the archived Weyl 41000 basis."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from tarfile import open as taropen
from time import monotonic
import inspect
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_weyl41000 import (
    A,B,N,P,Q,J,CAR81,ERRORS,Dual,compress,inputs,load,Budget,graph,build_masks,
    fused,literal_check,make_seeds,right_reverse,fold,projection_form,WeylFrame,
    inventory,B8,weyl,H,IDS,OLD)

DOC=Q.DOC
BASE=DOC/'p05_full32_metric_d9_genuine_panel81_crosses_weyl-20261203'
INVENTORY=DOC/'p05_full32_metric_b8_curvature_pilot-20261203.json'


def file(s):
    return BASE.with_name(BASE.name+s)


def restore(ff):
    ledger=file('-weyl.json')
    bound=file('-binding.tgz')
    assert N.W.digest(ledger)=='183f60e175a51f61469ec99abad5e528c34ce99a118c89bcc24dec657d4c314a'
    assert N.W.digest(bound)=='9952c58f3c5148ae5463d9e2a43bc3b0fd9ad56640f7f6a9de5c97c5ed255e89'
    q=A.load(ledger)
    with taropen(bound) as tar:
        src,dst=(tar.extractfile(f'41000/R-highest.{s}').read() for s in ('in','out'))
    r=q['right_highest']
    assert sha256(src).hexdigest()=='64be33f3230ab12ba1a9332a405324c59d05dbab51c5d39a0fa34ba80837a56a'
    assert sha256(dst).hexdigest()=='d2b7ba5b399af9540b44b67a5aa7470c8e82a68c7b9f129d9c14b309834b3bbc'
    hd,_,*rr=dst.splitlines()
    assert tuple(map(int,hd.split()))[:3]==(3912,9164,3910)
    assert int(hd.split()[-1])==r['minor']==31367
    hc=B8.ew(tuple(2*a for a in H))
    keys=ff.basis(hc)
    high=[]
    for row in rr:
        first,*values=map(int,row.split())
        assert len(values)==len(keys) and values[first]==1
        high.append({k:v for k,v in zip(keys,values,strict=True) if v})
    assert len(high)==2
    normed,nm=B8.orthogonal_highs(ff,high)
    assert nm==q['normalization']
    nu=[projection_form(ff,v,weyl(ff,v)) for v in normed]
    assert nu==q['native_right_norms']==[39441,43241]
    for v in normed:
        assert all(sum(Q.WW[i] for i in t[:4])+ff.geo['vweights'][t[4]]==hc for t in v)
        z={}
        for k,c in v.items():
            for l,b in ff.trace(k):Q.B.push(z,l,c*b)
        assert not z
        for g in B8.ROOTS:
            z={}
            for k,c in v.items():
                for l,b in ff.act(k,g).items():Q.B.push(z,l,c*b)
            assert not z
    return normed,nu,q


def measure(ff,p0,w,h,seed,basis,nu,ids,a,save,dots,*,prepared=None,weyl_form=weyl):
    stage='preparation'
    c=None
    try:
        if prepared is None:
            z,src=compress(fold(p0,w,0),h,emit=True,nrows=1,work_cap=Q.CAP)
            pk=[(0,w,w,dict(q),dict(e[0]),()) for w,q,e in src]
            plan=Q.FactoredPlan(ff,h,{r[2] for r in pk})
            gr=graph(plan,pk)
        else:
            z,pk,plan,gr=prepared
        prep=sum(z['arithmetic_work'])
        c=Budget(prep)
        a.update(preparation=prep,packet_sha256=z['compressed_packet_digest'],
                 weighted_exterior=z['multiplicity_weighted_entries_after'][0],
                 graph_nodes=len(gr[1]),mask_progress={},fused_progress={})
        stage='actual masks'
        save()
        d,m,st=build_masks(ff,plan,pk,gr,c,a['mask_progress'])
        root=gr[2][-1]
        assert root
        a.update(masks=st,moves_after_masks=c.used,
                 root_intersections=[len(seed.keys()&d[m[j]]) for j in root])
        if any(a['root_intersections']):
            stage='shared left'
            save()
            vs,nodes=fused(ff,plan,pk,seed,gr,d,m,c,a['fused_progress'])
        else:
            vs={}
        vals=[0]*len(ids)
        if vs:
            stage='literal branch'
            a['literal_branch']=literal_check(ff,plan,pk,seed,gr[0],vs,nodes,c)
            assert a['literal_branch']['compared_nonzero']
            dots.write_text(json.dumps([(*k,v) for k,v in sorted(vs.items())],separators=(',',':'))+'\n')
            a['literal_dot_table']=N.W.digest(dots)
            stage='shared right transpose'
            save()
            B.S.weyl=weyl_form
            u,st=make_seeds(ff,plan,gr[0],vs,pk,Q.CAP-c.used)
            c.meter('right_seed_assembly',st['moves'])
            q,st1=right_reverse(ff,plan,u,c)
            a.update(right_seeds=st,right_transpose=st1)
            for j,(v,n) in enumerate(zip(basis,nu,strict=True)):
                c.meter('right_native_pairing',len(v))
                vals[j]=sum(x*q.get(k,0) for k,x in v.items())*pow(n,-1,P)%P
        a['values']=vals
    except ERRORS as e:
        a['blocker']=dict(stage=stage,detail=repr(e))
    finally:
        if c:
            a.update(charged=c.used,meter=c.note())
            assert c.used==a['preparation']+sum(c.note().values())
        save()


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    start=monotonic()
    _,_,_,W,rho,raw,piv,_,_,_=load()
    old=file('.json')
    assert N.W.digest(old)=='2209398e142d81d8fa320946f02ac9341f8193e5168f4449ab937ac389c9b341'
    assert OLD in piv and not (W@np.array(raw[OLD])%P).any()
    assert all(k not in raw and k not in piv for k in IDS)
    words,_=inputs()
    wl=[words[i] for i in range(42,84)]
    ff=WeylFrame()
    inv=next(d for d in A.load(INVENTORY)['inventory'] if tuple(d['highest_weight'])==H)
    assert inv==json.loads(json.dumps(next(d for d in inventory() if tuple(d['highest_weight'])==H)))
    assert inv['left_multiplicity']==1 and inv['right_multiplicity']==2
    basis,nu,q=restore(ff)
    tf,lo,_,n=Dual(wl,W,lambda _:None,check_left=False).reader.high('symmetric_traceless','41000')
    assert n['E']==q['reused_left_highest'] and tf.F.up==ff.F.up and tf.F.down==ff.F.down
    assert len(lo)==1
    vals=[x['value'] for x in q['new_slots']]
    assert vals==[22165,9501] and 20143*vals[0]%P==vals[1] and 56874*vals[0]%P==rho[1]
    out=dict(schema='p05-d9-panel81-weyl-crosses-v1',carry=CAR81,prior=N.W.digest(old),prime=P,
             cap=Q.CAP,ids=IDS,old_unit=16507,pre_weyl_target=rho.tolist(),archived_82=vals,
             archived_basis=N.W.digest(file('-binding.tgz')),highest_minor=31367,highest_pivot_rank=3910,
             highest_weight_size=3912,right_norms=nu,left_highest=n['E'],
             exact_inventory=dict(reference=INVENTORY.name,sha256=N.W.digest(INVENTORY),entry=inv,
                                  implementation=sha256(inspect.getsource(inventory).encode()).hexdigest()),
             existing_zero_pivot=OLD,axes={},no_highest_or_row82_replay=True)
    def save():
        out.update(seconds=monotonic()-start,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=x.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
        tmp.replace(x.out)
    save()
    p0=Q.packets(ff,True,wl)+Q.packets(ff,False,wl)
    for i in (0,2):
        row=81+i
        a={}
        out['axes'][str(row)]=a
        measure(ff,p0,W[i],H,lo[0],basis,nu,IDS,a,save,
                x.out.with_name(x.out.stem+f'-row{row}-dots.json'))
        if 'values' in a:
            a0,a1=a['values']
            a['second_after_first']=(a1-20143*a0)%P
            a['target_after_first']=(int(rho[i])-56874*a0)%P
            save()
    d={j:x['second_after_first'] for j,x in out['axes'].items() if 'values' in x}
    out['all_natural_subminors']={}
    for j,v in d.items():
        if not v:continue
        i=int(j)
        rows=sorted((i,82))
        m=np.array([vals if r==82 else out['axes'][str(r)]['values'] for r in rows],dtype=np.int64)
        det=J.determinant(m,P)
        assert det==(1 if i>82 else -1)*22165*v%P
        u=out['axes'][j]['target_after_first']*pow(v,-1,P)%P
        c=[(56874-20143*u)%P,u]
        assert (m@c%P).tolist()==[int(rho[r-81]) for r in rows]
        out['all_natural_subminors'][j]=dict(added_rows=rows,unit=16507*det%P,coefficients=c,
                                           remaining_row=164-i,
                                           remaining_residue=(out['axes'][str(164-i)]['target_after_first']
                                           - u*d[str(164-i)])%P if str(164-i) in d else None)
    if len(d)==2:
        mat=np.array([out['axes']['81']['values'],vals,out['axes']['83']['values']],dtype=np.int64)
        out.update(two_copy_rank=Q.B.minor(mat)['rank'],
                   augmented_rank=Q.B.minor(np.column_stack((mat,rho)))['rank'])
    save()


if __name__=='__main__':
    main()
