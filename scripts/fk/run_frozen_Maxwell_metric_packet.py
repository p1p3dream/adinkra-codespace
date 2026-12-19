#!/usr/bin/env python3
"""Completely stage and test the 423-source Maxwell metric packet modulo 257."""
import argparse
from pathlib import Path
import numpy as np

from run_frozen_Maxwell_complete_packet import J,sha,frame_keys,modular_source,P
from seal_frozen_Maxwell_B5_frame import dump,read_jsonl
from seal_frozen_Maxwell_complete_packet_mod257 import solve


def stage(results,fixture,weights,old_stage,old_kernel,layout,frames,scales,out,degree):
    from frozen_Maxwell_signed_limbs import reduce_signed
    from stage_frozen_Maxwell_weighted_packet import metric_bank
    C=J(layout/'metric-packet-layout.json')
    f=layout/'metric-packet-layout.npz'
    assert C['artifact_sha256']==sha(f)
    F=np.load(f); W=np.load(weights)
    out.mkdir(parents=True,exist_ok=True)
    r=33-2*degree
    base=frames/f'H{r}'
    keys=frame_keys(fixture,r,degree)
    fr=len(keys)
    got={}
    if degree==9:
        f=base/'H15-exact-frame.npz';z=np.load(f)
        o=J(base/'H15-frame.json')
        assert o['packet']=='metric' and o['complete_frame_sha256']==sha(f)
        assert np.array_equal(keys,z['coordinates'])
        H=reduce_signed(z,P)
        w=H.shape[1]
        got['direct_values']=H.astype(np.uint16)
        mode='direct'
        cert=dict(direct_frame_sha256=sha(f))
    else:
        g=base/'frame-plan.json';M=J(g)
        assert M['packet']=='metric' and M['grade']==r and M['blocks'][0]['ambient']==fr
        mode='transport';w=M['full_frame_dimension']
        cert=dict(projector_manifest_sha256=sha(g))
    l=scales/'literal-scale.json'
    L=J(l);assert L['packet']=='metric' and L['fixture_sha256']==sha(fixture)
    z=next((a for a in L['cases'] if a['momentum_degree']==degree),None)
    S=np.zeros((0,0),dtype=np.uint16)
    if z:
        q=scales/z['operand']; assert z['sha256']==sha(q) and z['exterior_degree']==r+1
        d=np.load(q);v=d['masks']
        t=np.zeros((len(v),3),dtype='<u4');t[:,0]=v;t[:,2]=1
        keys=np.concatenate((keys,t))
        S=(d['values']%P).astype(np.uint16)
        cert['literal_scalar_sha256']=sha(q)
    got['scale_values']=S
    keys.astype('<u4').tofile(out/'source-keys.u32')
    F['bracket'].astype('<i4').tofile(out/'B-imag.i32')
    deg={r-3,r-1,r+1,r+3}
    if z:deg.update((r-1,r+1,r+3))
    a=F['A3_words'];keep=np.isin(np.bitwise_count(a),list(deg))
    # A high-degree source may have no A3 coordinate in this weight.
    # Retain the layout input but omit the route compiler in that case.
    a[keep].astype('<u4').tofile(out/'A3-words.u32')
    Q={k:F[k] for k in F.files if k not in ('A3_by_word','A3_by_word_valid','A3_words','bracket','psi540')}
    Q.update({k:F[k][keep] for k in ('A3_by_word','A3_by_word_valid')})
    f=out/'band-input.npz';np.savez_compressed(f,**got,**Q)
    chart={k:W[k] for k in ('VI','VI_div','metric_chart_fields')}
    chart['MetricTarget']=F['metric_coords']
    record=metric_bank(results,old_stage,old_kernel,keys,chart,out,labels=('MetricTarget',))
    names=('band-input.npz','source-keys.u32','A3-words.u32','B-imag.i32','metric-gauge.npz')
    dump(out/'band-stage.json',dict(schema='11d-frozen-Maxwell-metric-packet-band-v1',
         momentum_degree=degree,frame_exterior_degree=r,mode=mode,frame_width=w,frame_rows=fr,
         scale_width=S.shape[1],source_coordinates=len(keys),A3_words=int(keep.sum()),
         metric=record,layout_sha256=sha(layout/'metric-packet-layout.json'),input_sources=cert,
         weights_sha256=sha(weights),files={k:sha(out/k) for k in names}))
    print('metric band',degree,'source columns',w+S.shape[1],'A3 words',int(keep.sum()),flush=True)


def gpu(prior,weights,layout,src,out):
    import torch
    from run_frozen_Maxwell_degree31_gpu import Device
    from run_frozen_Maxwell_weighted_gpu import all_arrays,gpu_a,gpu_d,gpu_metric,cartan_operator
    stage=J(out/'band-stage.json')
    assert stage['layout_sha256']==sha(layout/'metric-packet-layout.json') and stage['weights_sha256']==sha(weights)
    for f,h in stage['files'].items():assert sha(out/f)==h
    L=np.load(layout/'metric-packet-layout.npz')
    D=Device(P,16)
    Z=all_arrays(out/'band-input.npz')
    X,prov=modular_source(out,stage,src,Z)
    D.mark('initial')
    X=D.scalar(D.center(D.data(X.astype(np.int32))))
    need_matter=bool(len(Z['A3_quotient_rows']) or int(Z['psi_row_count']))
    if stage['A3_words'] and need_matter:
        W=all_arrays(weights)
        S=all_arrays(prior/'stage.npz')
        C,_=D.matrix(prior,S,prior)
        T=D.g(W['V3I'],int(W['V3I_div']))
        for q in range(0,C.shape[1],8192):
            a=C[:,q:q+8192].contiguous()
            C[:,q:q+8192]=D.center(D.dot(T,a,165*D.m**2))
        A=gpu_a(D,C,X,Z,out)
        del C
        Q=(L['psi540'].astype(np.int64)*pow(540,-1,P))%P
        op=cartan_operator(D,D.center(D.data(Q)),1,W)
        psi=gpu_d(D,op,A,Z,'psi')
        A=A[D.data(Z['A3_quotient_rows'].astype(np.int64))]
    else:
        A=torch.zeros((len(Z['A3_quotient_rows']),X.shape[1]),dtype=torch.int32,device='cuda')
        psi=torch.zeros((int(Z['psi_row_count']),X.shape[1]),dtype=torch.int32,device='cuda')
    F=all_arrays(out/'metric-gauge.npz')
    h,=gpu_metric(D,X,out,F,all_sectors=True)
    h=D.center(h.int()*pow(int(F['denominator']),-1,P))
    f=out/'residuals.npz'
    np.savez_compressed(f,A3=A.cpu().numpy().astype(np.int16),psi=psi.cpu().numpy().astype(np.int16),metric=h.cpu().numpy().astype(np.int16))
    dump(out/'residuals.json',dict(schema='11d-frozen-Maxwell-second-packet-mod257-band-v1',
         operand_sha256=sha(out/'band-stage.json'),field_output_sha256=sha(f),prime=P,imag=16,
         columns=int(X.shape[1]),transport_proofs=prov,unscaled_metric_in_literal_chart=True,
         shape=[len(A),len(psi),len(h)],dot_bound=D.max_dot_bound,
         matter_quotients_empty_by_weight=not need_matter))
    print('metric packet band literal rows',stage['momentum_degree'],len(A),len(psi),len(h),flush=True)


def join(operands,target,out):
    T=J(target/'metric-target.mod257.json')
    f=target/'metric-target.mod257.npz'
    assert T['output_sha256']==sha(f) and (T['prime'],T['imag'])==(P,16)
    X=np.load(f)
    G=[]
    r=[]
    for d in range(1,10):
        q=operands/f'p{d}'
        j=J(q/'residuals.json')
        assert j['operand_sha256']==sha(q/'band-stage.json') and (j['prime'],j['imag'])==(P,16)
        f=q/'residuals.npz';assert j['field_output_sha256']==sha(f)
        r.append(j['columns']);G.append(np.load(f))
    assert sum(r)==423
    M=np.concatenate([np.concatenate([v[k] for v in G],axis=1) for k in ('A3','psi','metric')],axis=0).astype(np.int64)%P
    h=X['residues'];N=np.r_[np.zeros(len(M)-len(h),dtype=np.int64),h.astype(np.int64)%P]
    assert N.any()
    hit=np.any(M,axis=1)|(N!=0)
    A=M[hit];B=N[hit];rows=np.flatnonzero(hit)
    out.mkdir(parents=True,exist_ok=True)
    p=out/'operator.u16c';q=out/'with-target.u16c'
    A.astype('<u2').tofile(p);np.c_[A,B].astype('<u2').tofile(q)
    dump(out/'matrix.json',dict(schema='11d-frozen-Maxwell-second-packet-finite-field-system-v1',prime=P,imag=16,
         columns=423,source_widths=r,row_labels=rows.tolist(),literal_rows=len(M),nonzero_rows=len(A),
         operator_sha256=sha(p),with_target_sha256=sha(q),
         target_sha256=T['output_sha256'],target_nonzero=int(np.count_nonzero(N))))
    print('second packet system',len(A),423,'target nonzero',np.count_nonzero(N),flush=True)


def seal(out):
    S=J(out/'matrix.json');m=S['nonzero_rows'];n=S['columns'];assert n==423
    Z=[]
    for j,k in enumerate(('operator','with-target')):
        f=out/(k+'.u16c');assert sha(f)==S[k.replace('-','_')+'_sha256']
        u,p=read_jsonl(out/(k+'.log'))
        assert (u['rows'],u['columns'],u['prime'])==(n+j,m,P) and len(p)==u['rank']
        Z.append((u['rank'],p))
    (r,_),(t,p)=Z; assert t in (r,r+1)
    ws={}
    if r==t:
        M=np.memmap(out/'with-target.u16c',mode='r',dtype='<u2',shape=(m,n+1))
        v,sel=solve(M[p,:-1].astype(np.int64),M[p,-1].astype(np.int64))
        assert np.array_equal((M[:,:-1]@v)%P,M[:,-1])
        ws=dict(witness=[[int(k),int(v[k])] for k in np.flatnonzero(v)],
                selected_columns=sel,independent_rows=[S['row_labels'][j] for j in p])
    dump(out/'metric-packet-verdict.json',dict(schema='11d-frozen-Maxwell-second-packet-mod257-verdict-v1',
          rank=r,augmented_rank=t,solvable_mod257=t==r,total_columns=n,
          scoped_to_literal_metric_target_and_F257=True,matrix_sha256=sha(out/'matrix.json'),**ws))
    print('metric packet rank',r,t,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    q=p.add_subparsers(dest='act',required=True)
    for action,fields in (
        ('stage',('results','fixture','weights','old_stage','old_kernel','layout','frames','scales','out')),
        ('gpu',('prior','weights','layout','src','out')),
        ('join',('operands','target','out')),('seal',('out',))):
        a=q.add_parser(action)
        for k in fields:a.add_argument(k,type=Path)
        if action=='stage':a.add_argument('degree',type=int)
    a=vars(p.parse_args());globals()[a.pop('act')](**a)
