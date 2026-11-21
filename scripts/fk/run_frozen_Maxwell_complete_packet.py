#!/usr/bin/env python3
"""Complete the finite literal Maxwell matter packet at the pinned null pair."""
import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
from fractions import Fraction

import numpy as np

from stage_frozen_Maxwell_B5_frame import sha
from seal_frozen_Maxwell_B5_frame import dump, fp, pivot, read_jsonl

P=257


def J(p):
    return json.loads(p.read_text())


def layout(weights,prior,bottom,out):
    from stage_frozen_Maxwell_weighted_packet import arrow_buckets,buckets,rectang,stage_tail
    W=np.load(weights)
    S=np.load(prior/'stage.npz')
    B=S['B']
    assert not B[:,:,0].any()
    B=B[:,:,1]
    a=np.concatenate([W[f'A{k}'] for k in range(32,8,-2)])
    m=buckets(a)
    tags=('D29','E29')
    d,r=W['D29'],W['Rarita_E29']
    dd,rr=buckets(d),buckets(r)
    joint=sorted(set(dd)|set(rr))
    L,Lv=rectang(arrow_buckets(a,joint,B),3)
    D,Dv=rectang([dd[w] for w in joint],2)
    R,Rv=rectang([rr[w] for w in joint],2)
    A,U=rectang(list(m.values()),2)
    vals=stage_tail(W,a,B,prior)
    for name in vals['tail_Maxwell_tags']:
        assert not int(vals[name+'_row_count']) and len(vals[name+'_edges'])==0
    s=J(bottom)
    b=np.flatnonzero((a[:,0]==int(s['bottom_PBW_word_mask']))&(a[:,1]==int(s['A3_Cartan_form_row'])))
    assert len(b)==1
    assert len(W['A32'])==1 and int(a[0,0])==(1<<32)-1
    c=tuple(map(str,vals['tail_D_tags']))+tuple(map(str,vals['tail_E_tags']))
    out.mkdir(parents=True,exist_ok=True)
    f=out/'full-layout.npz'
    np.savez_compressed(f,A3_rows=a,A3_by_word=A,A3_by_word_valid=U,A3_words=np.array(list(m),dtype=np.uint32),
           bracket=B,DA_inputs=L,DA_inputs_valid=Lv,D29_by_word=D,D29_by_word_valid=Dv,
           E29_by_word=R,E29_by_word_valid=Rv,D29_row_count=len(d),E29_row_count=len(r),**vals)
    sizes={t:int(vals[t+'_row_count']) for t in c}
    sizes.update(D29=len(d),E29=len(r))
    sizes.update({f'Metric{k}':len(W[f'Metric{k}']) for k in range(26,10,-2)})
    dump(out/'layout.json',dict(schema='11d-frozen-Maxwell-all-bands-layout-v1',
         weights_sha256=sha(weights),bottom_endpoint_sha256=sha(bottom),operand_sha256=sha(f),
         top_index=0,bottom_index=int(b[0]),A3_total_rows=len(a),sizes=sizes,
         Maxwell_E_zero_by_weight=True,zero_Maxwell_rows=list(map(str,vals['tail_Maxwell_tags']))))
    print(sizes,'A3 rows',len(a),'bottom index',int(b[0]),flush=True)


def frame_keys(fixture,grade,power=None):
    from solve_frozen_physical_anchor_scale import slots
    from stage_frozen_Maxwell_weighted_rows import halves,minus
    from stage_frozen_Maxwell_top_intertwiners import action_basis
    sw,_,hw,*_=action_basis(J(fixture))
    T=halves(sw,min(grade,32-grade))
    power=(31-grade)//2 if power is None else power
    target=(2,2,2,2-2*power,0)
    index=defaultdict(list)
    for j,u in enumerate(hw):index[u].append(j)
    out=[]
    for w,k in index.items():
        A=np.asarray(slots(T,grade,minus(target,w)),dtype=np.uint64)
        out.append((A[:,None]<<9)|np.array(k,dtype=np.uint64))
    z=np.sort(np.concatenate([x.flatten() for x in out]))
    assert np.all(z[1:]>z[:-1])
    coords=np.zeros((len(z),3),dtype='<u4')
    coords[:,0]=z>>9; coords[:,1]=z&511
    return coords


def packed_source(path):
    A=np.load(path)
    return (A['coordinates'],A['signed_limbs'] if 'signed_limbs' in A else A['values'])


def stage(results,fixture,weights,old_stage,old_kernel,prior,layout_dir,source,scales,out,degree,mode):
    from frozen_Maxwell_signed_limbs import reduce_signed
    from stage_frozen_Maxwell_weighted_packet import metric_bank
    L=J(layout_dir/'layout.json'); f=layout_dir/'full-layout.npz'
    assert L['weights_sha256']==sha(weights) and L['operand_sha256']==sha(f)
    A=np.load(f); W=np.load(weights)
    out.mkdir(parents=True,exist_ok=True)
    hgrade=31-2*degree; sgrade=hgrade+1
    v=None; frame_width=0; frame_rows=0
    pset={}
    if mode=='prefix':
        assert degree==3
        T=J(source/'packet.json')
        assert sha(source/'source-keys.u32')==T['hashes']['source-keys.u32']
        keys=np.fromfile(source/'source-keys.u32',dtype='<u4').reshape(-1,3)
        frame_width=T['input_count']; assert frame_width==176
        frame_rows=len(keys)
        pset=dict(prefix_values_sha256=T['hashes']['weighted-packet.npz'])
    elif mode=='transport':
        b=J(source/'frame-plan.json')
        assert hgrade==b['grade']
        frame_width=b['full_frame_dimension']
        keys=frame_keys(fixture,hgrade); frame_rows=len(keys)
        assert frame_rows==b['blocks'][0]['ambient']
        pset=dict(projector_manifest_sha256=sha(source/'frame-plan.json'))
    elif mode=='direct':
        assert degree in (8,9)
        if degree==8:
            h=source/'H15-frame.json'
            a=source/'H15-exact-frame.npz'
            assert sha(a)==J(h)['complete_frame_sha256']
            z=np.load(a);keys=z['coordinates'];v=reduce_signed(z,P)
        else:
            e=source/'H13-exact-frame.json'; t=J(e)
            a,b=t['frame_coordinate_range']
            h=source/'H13-anchor-source-keys.u32'
            assert sha(h)==t['frame_coordinate_sha256']
            keys=np.fromfile(h,dtype='<u4').reshape(-1,3)[a:b]
            v=np.array(t['complete_anchor_basis'],dtype=np.int64).T%P
        ck=frame_keys(fixture,hgrade)
        assert np.array_equal(ck,keys)
        frame_rows,frame_width=v.shape
        pset=dict(direct_frame_sha256=sha(a) if degree==8 else sha(e))
    else:
        assert mode=='scalar' and degree==4
        keys=np.zeros((0,3),dtype='<u4')
    scale_values=np.zeros((0,0),dtype=np.uint16)
    if mode!='prefix' and degree<9:
        k=scales/'literal-scale.json'
        T=J(k)
        assert T['fixture_sha256']==sha(fixture)
        d=next(z for z in T['cases'] if z['momentum_degree']==degree)
        m=scales/d['operand']
        assert sha(m)==d['sha256'] and d['exterior_degree']==sgrade
        G=np.load(m); w=G['masks']
        scal=np.zeros((len(w),3),dtype='<u4')
        scal[:,0]=w;scal[:,2]=1
        keys=np.concatenate((keys,scal))
        scale_values=(G['values']%P).astype(np.uint16)
        pset['literal_scalar_sha256']=sha(m)
    assert len(keys)==frame_rows+len(scale_values)
    coords=out/'source-keys.u32'
    keys.astype('<u4').tofile(coords)
    B=A['bracket']; B.astype('<i4').tofile(out/'B-imag.i32')
    fs=set(map(int,np.bitwise_count(keys[keys[:,2]==0,0])))
    ss=set(map(int,np.bitwise_count(keys[keys[:,2]==1,0])))
    deg_A={x+n-2*k for g,n0 in ((fs,(1,3)),(ss,(0,2))) for x in g for n in n0 for k in range(n+1)}
    dg={int(t[1:]) for t,l in L['sizes'].items() if t.startswith('D') and l}
    tags=[s+str(n) for n in sorted(dg,reverse=True) if n-1 in deg_A or n+1 in deg_A
          for s in ('D','E') if L['sizes'][s+str(n)]]
    metric=[f'Metric{k}' for k in range(26,10,-2) if L['sizes'][f'Metric{k}'] and
            (k in ss or k-1 in fs or k+1 in fs)]
    b=A['A3_words']
    keep=np.isin(np.bitwise_count(b),list(deg_A))
    # A route compiler input must have at least one word. Each listed
    # lowest packet does hit A16; a missing word would violate the fixture.
    assert keep.any()
    b[keep].astype('<u4').tofile(out/'A3-words.u32')
    arrays={k:A[k] for k in A.files if k not in ('A3_words','bracket','A3_by_word','A3_by_word_valid')}
    arrays.update({k:A[k][keep] for k in ('A3_by_word','A3_by_word_valid')})
    X=dict(scale_values=scale_values)
    if v is not None:X['direct_values']=v.astype(np.uint16)
    f=out/'band-input.npz'; np.savez_compressed(f,**arrays,**X)
    if metric: metric_bank(results,old_stage,old_kernel,keys,W,out,labels=metric)
    paths=('source-keys.u32','B-imag.i32','A3-words.u32','band-input.npz')+(('metric-gauge.npz',) if metric else ())
    dump(out/'band-stage.json',dict(schema='11d-frozen-Maxwell-complete-bands-operand-v1',
         mode=mode,momentum_degree=degree,frame_exterior_degree=hgrade,frame_width=frame_width,
         scale_width=scale_values.shape[1],frame_rows=frame_rows,source_coordinates=len(keys),
         A3_words=int(keep.sum()),A3_degrees=sorted(deg_A),tags=tags,metric=metric,
         top_index=L['top_index'],bottom_index=L['bottom_index'],weights_sha256=sha(weights),
         layout_sha256=sha(layout_dir/'layout.json'),input_sources=pset,
         files={k:sha(out/k) for k in paths}))
    print(mode,degree,'columns',frame_width+scale_values.shape[1],'source coordinates',len(keys),
          'tags',tags,metric,flush=True)


def modular_source(root,stage,source,operands):
    from frozen_Maxwell_signed_limbs import reduce_signed
    mode=stage['mode']
    fr=stage['frame_rows']; w=stage['frame_width']; c=stage['scale_width']
    result=np.zeros((stage['source_coordinates'],w+c),dtype=np.uint16)
    provenance=[]
    if mode=='prefix':
        a=source/'weighted-packet.npz'
        assert sha(a)==stage['input_sources']['prefix_values_sha256']
        seed=reduce_signed(np.load(a),P)
        assert seed.shape==(fr,w)
        result[:fr,:w]=seed
    elif mode=='direct':
        result[:fr,:w]=operands['direct_values']
    elif mode=='transport':
        plan=source/'frame-plan.json'
        assert sha(plan)==stage['input_sources']['projector_manifest_sha256']
        blocks=J(plan)['blocks']
        assert sum(x['expected'] for x in blocks)==w
        K=np.fromfile(root/'source-keys.u32',dtype='<u4').reshape(-1,3)[:fr]
        F=(K[:,0].astype(np.uint64)<<9)|K[:,1]
        assert not K[:,2].any() and np.all(F[1:]>F[:-1])
        b=pivot
        rows={}; at=0
        for block in blocks:
            k=source/block['block']
            j=int(block['block'][1:])
            S=J(k/'device-selection.json')
            assert S['rank']==block['expected'] and S['weight']==block['weight']
            q=read_jsonl(k/'transfer.jsonl')
            assert len(q)==len(S['selected'])==S['rank']
            for d,v in zip(q,S['selected'],strict=True):
                assert d['linear_fingerprint']==v['device']['linear_fingerprint']
                g=k/'anchor'/(Path(v['modular']).stem+'.anchor.bin')
                R=np.fromfile(g,dtype=[('key','<u8'),('value','<u4')])
                a=R['key']; x=R['value'].astype(np.int64)
                assert len(a)==d['transported_support'] and np.all(a[1:]>a[:-1]) and np.all((0<x)&(x<P))
                ix=np.searchsorted(F,a)
                assert np.all(ix<len(F)) and np.array_equal(F[ix],a)
                z=b(rows,fp(a,x)); assert z is not None
                result[ix,at]=x
                provenance.append(dict(block=j,trial=v['trial'],support=len(a),pivot=z,anchor_sha256=sha(g)))
                at+=1
        assert at==len(rows)==w
    else:
        assert mode=='scalar' and w==fr==0
    result[fr:,w:]=operands['scale_values']
    return result,provenance


def gpu(prior,bank,root,weights,source,i=16):
    import torch
    from run_frozen_Maxwell_degree31_gpu import Device
    from run_frozen_Maxwell_weighted_gpu import all_arrays, cartan_operator,gpu_a,gpu_d,gpu_metric
    S=J(root/'band-stage.json')
    assert S['weights_sha256']==sha(weights)
    for k,h in S['files'].items():assert sha(root/k)==h
    U=all_arrays(root/'band-input.npz')
    X,prov=modular_source(root,S,source,U)
    D=Device(P,i);D.mark('initial')
    X=D.scalar(D.center(D.data(X.astype(np.int32))))
    G=all_arrays(weights); s=all_arrays(prior/'stage.npz')
    op,_=D.matrix(prior,s,bank)
    V=D.g(G['V3I'],int(G['V3I_div']))
    for j in range(0,op.shape[1],8192):
        Y=op[:,j:j+8192].contiguous()
        op[:,j:j+8192]=D.center(D.dot(V,Y,165*D.m**2))
    A=gpu_a(D,op,X,U,root)
    del op
    Z={'top':A[S['top_index']:S['top_index']+1],'bottom':A[S['bottom_index']:S['bottom_index']+1]}
    if any(t.startswith('D') for t in S['tags']):
        Q=all_arrays(prior/'raw-DA3-primitive-curl.npz')
        src=np.repeat(np.arange(5280),np.diff(Q['offsets'].astype(np.int64)))
        R=np.zeros((10560,5280),dtype=np.int16)
        R[Q['rows'],src]=((Q['real']+i*Q['imag']+D.m)%P-D.m).astype(np.int16)
        Xd=cartan_operator(D,D.data(R),4,G)
    if any(t.startswith('E') for t in S['tags']):
        E=np.load(prior/'Euler-banks.npz')['Rarita']
        Ed=cartan_operator(D,D.g(E),1,G)
    for k in S['tags']:
        Z[k]=gpu_d(D,Xd if k[0]=='D' else Ed,A,U,k,'DA_inputs' if k.endswith('29') else 'DA'+k[1:]+'_inputs')
    if S['metric']: Z.update(zip(S['metric'],gpu_metric(D,X,root,all_sectors=True),strict=True))
    f=root/f'band-rows-i{i}.npz'
    np.savez_compressed(f,**{k:v.cpu().numpy().astype(np.int16) for k,v in Z.items()})
    dump(root/f'band-device-i{i}.json',dict(schema='11d-frozen-Maxwell-full-bands-device-v1',
         prime=P,imag=i,operand_sha256=sha(root/'band-stage.json'),residue_sha256=sha(f),
         columns=X.shape[1],transport_proofs=prov,rows={k:len(v) for k,v in Z.items()},
         all_upper_and_lower_bands_selected_by_grade=True,
         max_exact_dot_bound=D.max_dot_bound,
         timing={k:t-D.events['initial'] for k,t in D.events.items()}))
    print('computed all allowed bands',S['mode'],S['momentum_degree'],X.shape[1],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    q=p.add_subparsers(dest='action',required=True)
    a=q.add_parser('layout')
    for k in ('weights','prior','bottom','out'):a.add_argument(k,type=Path)
    a=q.add_parser('stage')
    for k in ('results','fixture','weights','old_stage','old_kernel','prior','layout_dir','source','scales','out'):
        a.add_argument(k,type=Path)
    a.add_argument('degree',type=int)
    a.add_argument('mode',choices=('prefix','transport','direct','scalar'))
    a=q.add_parser('gpu')
    for k in ('prior','bank','root','weights','source'):a.add_argument(k,type=Path)
    a.add_argument('--i',type=int,choices=(16,241),default=16)
    a=vars(p.parse_args())
    globals()[a.pop('action')](**a)
