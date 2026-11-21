#!/usr/bin/env python3
"""Contract the complete quartic Maxwell input packet through D23 modulo 257."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
import subprocess

import numpy as np

from stage_frozen_Maxwell_B5_frame import sha
from seal_frozen_Maxwell_B5_frame import dump


P=257
TAGS=('D27','E27','D25','E25','D23','E23')


def J(p):
    return json.loads(p.read_text())


def stage(results,fixture,prior,weights,old_stage,old_kernel,frame,scales,out):
    from solve_frozen_physical_anchor_scale import slots
    from stage_frozen_Maxwell_weighted_packet import metric_bank
    from stage_frozen_Maxwell_weighted_rows import halves, minus, stage_coords, sumw
    from stage_frozen_Maxwell_top_intertwiners import action_basis
    S=J(frame/'donor-short'/'donor-transfer.json')
    w=tuple(S['anchor_weight']);assert S['momentum_polynomial_degree']==4
    W=np.load(weights); U=np.load(prior/'weighted-packet.npz')
    sw,vw,hw,*_=action_basis(J(fixture))
    H=halves(sw,10)
    labels=defaultdict(list)
    for j,v in enumerate(hw):
        labels[v].append(j)
    boxes=[(slots(H,23,minus(w,v)),ll) for v,ll in labels.items()]
    coords=np.empty((sum(len(a)*len(b) for a,b in boxes),3),dtype='<u4')
    cols=len(coords)
    assert cols==881954
    j=0
    for a,b in boxes:
        k=j+len(a)*len(b)
        coords[j:k,0]=np.repeat(np.array(a,dtype=np.uint32),len(b))
        coords[j:k,1]=np.tile(np.asarray(b,dtype=np.uint32),len(a))
        coords[j:k,2]=0
        j=k
    codes=(coords[:,0].astype(np.uint64)<<9)|coords[:,1]
    i=np.argsort(codes)
    coords=coords[i]; codes=codes[i]
    assert np.all(codes[1:]>codes[:-1])
    scale_seal=scales/'literal-scale.json'
    if not scale_seal.exists():
        from transport_frozen_Maxwell_scale_anchor import transport
        literal=out/'literal-scale'
        transport(fixture,scales,literal)
        scales=literal
        scale_seal=scales/'literal-scale.json'
    B=J(scale_seal)
    assert B['fixture_sha256']==sha(fixture)
    ref=next(x for x in B['cases'] if x['slot']=='Maxwell-matter-scale24-p4')
    f=scales/ref['operand']
    assert sha(f)==ref['sha256'] and ref['columns']==3 and tuple(ref['literal_weight'])==w
    G=np.load(f)
    assert G['values'].shape==(842,3)
    assert all(int(m).bit_count()==24 for m in G['masks'])
    added=np.zeros((len(G['masks']),3),dtype='<u4'); added[:,0]=G['masks'];added[:,2]=1
    coords=np.concatenate((coords,added))
    out.mkdir(parents=True,exist_ok=True)
    coords.tofile(out/'source-keys.u32')
    codes.astype('<u8').tofile(out/'frame-key.u64')
    words=np.fromfile(prior/'A3-words.u32',dtype='<u4')
    keep=np.isin(np.bitwise_count(words),[22,24,26])
    words[keep].tofile(out/'A3-words.u32')
    (out/'B-imag.i32').write_bytes((prior/'B-imag.i32').read_bytes())
    A={k:U[k] for k in ['A3_rows',*(f'{t}{x}' for t in TAGS
         for x in ('_by_word','_by_word_valid','_row_count')),
         *(f'DA{k}_inputs{x}' for k in (27,25,23) for x in ('','_valid'))]}
    for k in ('A3_by_word','A3_by_word_valid'):
        A[k]=U[k][keep]
    p=out/'quartic-operands.npz'
    np.savez_compressed(p,scale_values=(G['values']%P).astype(np.uint16),**A)
    order=[u for u in combinations_with_replacement(range(11),2) if 8 not in u]
    assert np.array_equal(np.array(order),W['metric_chart_fields'])
    where={k:W[k] for k in ('VI','VI_div','metric_chart_fields','Metric24')}
    where['Metric22']=stage_coords(H,[sumw(vw,u) for u in order],22,5)
    M=metric_bank(results,old_stage,old_kernel,coords,where,out,labels=('Metric24','Metric22'))
    info=dict(schema='11d-frozen-Maxwell-quartic-D23-operands-v1',prime=P,
              frame_coords=cols,frame_columns=172,scale_columns=3,full_A3_words=int(keep.sum()),
              metric=M,zero_by_grade=['top','upper','D29','E29','Metric26'],
              seal_hashes={'exact_literal_scale':sha(scale_seal),'exact_donor':sha(frame/'donor-short'/'donor-transfer.json')},
              file_hashes={x:sha(out/x) for x in ('source-keys.u32','frame-key.u64','A3-words.u32',
                 'B-imag.i32','quartic-operands.npz','metric-gauge.npz')},
              weighted_sha256=sha(weights))
    dump(out/'quartic-stage.json',info)
    print(info,flush=True)


def gpu(prior,bank,root,weights,frame,i=16):
    import torch
    from run_frozen_Maxwell_degree31_gpu import Device
    from run_frozen_Maxwell_weighted_gpu import all_arrays,cartan_operator,gpu_a,gpu_d,gpu_metric
    from seal_frozen_Maxwell_B5_frame import fp,pivot,read_jsonl
    M=J(root/'quartic-stage.json')
    assert M['weighted_sha256']==sha(weights)
    for k,v in M['file_hashes'].items():
        assert sha(root/k)==v
    F=np.fromfile(root/'frame-key.u64',dtype='<u8')
    assert len(F)==M['frame_coords']
    U=all_arrays(root/'quartic-operands.npz')
    n,n1=len(F),len(U['scale_values'])
    X=np.zeros((n+n1,175),dtype=np.uint16)
    cols=[]; p={}; col=0
    for k in range(4):
        w=frame/f'H{k}'
        h=J(w/'device-selection.json')
        logs=read_jsonl(w/'transfer.jsonl')
        assert len(logs)==h['rank']==len(h['selected'])
        for u,s in zip(logs,h['selected'],strict=True):
            assert u['linear_fingerprint']==s['device']['linear_fingerprint']
            f=w/'anchor'/(Path(s['modular']).stem+'.anchor.bin')
            a=np.fromfile(f,dtype=[('key','<u8'),('value','<u4')])
            assert len(a)==u['transported_support']
            keys=a['key'];val=a['value'].astype(np.int64)
            assert np.all(keys[1:]>keys[:-1]) and np.all((0<val)&(val<P))
            where=np.searchsorted(F,keys)
            assert np.all(where<len(F)) and np.array_equal(F[where],keys)
            row=pivot(p,fp(keys,val))
            assert row is not None
            X[where,col]=val.astype(np.uint16)
            cols.append(dict(block=k,trial=s['trial'],anchor_support=len(a),sha256=sha(f),pivot=row))
            col+=1
    assert col==len(p)==172
    X[n:,col:]=U['scale_values']
    d=Device(P,i); d.mark('initial')
    S=all_arrays(prior/'stage.npz'); W=all_arrays(weights)
    Q=all_arrays(prior/'raw-DA3-primitive-curl.npz')
    ids=np.repeat(np.arange(5280),np.diff(Q['offsets'].astype(np.int64)))
    E=np.load(prior/'Euler-banks.npz')['Rarita']
    X=d.scalar(d.center(d.data(X.astype(np.int32))))
    C,_=d.matrix(prior,S,bank)
    V=d.g(W['V3I'],int(W['V3I_div']))
    for j in range(0,C.shape[1],8192):
        w=C[:,j:j+8192].contiguous()
        C[:,j:j+8192]=d.center(d.dot(V,w,165*d.m**2))
    A=gpu_a(d,C,X,U,root)
    del C
    R=np.zeros((10560,5280),dtype=np.int16)
    R[Q['rows'],ids]=((Q['real']+i*Q['imag']+d.m)%P-d.m).astype(np.int16)
    D=cartan_operator(d,d.data(R),4,W)
    J0=cartan_operator(d,d.g(E),1,W)
    Z={k:gpu_d(d,D if k[0]=='D' else J0,A,U,k,'DA'+k[1:]+'_inputs') for k in TAGS}
    Z['Metric24'],Z['Metric22']=gpu_metric(d,X,root)
    f=root/f'quartic-rows-i{i}.npz'
    np.savez_compressed(f,**{k:v.cpu().numpy().astype(np.int16) for k,v in Z.items()})
    dump(root/f'quartic-device-i{i}.json',dict(
        schema='11d-frozen-Maxwell-175-quartic-literal-rows-v1',prime=P,imag=i,column_receipts=cols,
        stage_sha256=sha(root/'quartic-stage.json'),output_sha256=sha(f),rows={k:len(v) for k,v in Z.items()},
        nonzero_by_column={k:torch.count_nonzero(v,dim=0).tolist() for k,v in Z.items()},
        timing={k:t-d.events['initial'] for k,t in d.events.items()}))
    print('verified anchor rank',len(p),'and full quartic residual rows',flush=True)


def join(rank25,old,new,root):
    d=J(rank25/'rank-plan.json'); q=J(root/'quartic-device-i16.json')
    F=root/'quartic-rows-i16.npz'; assert q['output_sha256']==sha(F)
    a=J(old/'device.json'); b=J(new/'new-columns-device.json')
    x=old/'rows.npz'; y=new/'new-columns257.npz'
    assert a['residue_sha256']==sha(x) and b['residue_sha256']==sha(y)
    assert (a['prime'],a['i_residue'])==(b['prime'],b['imag'])==(q['prime'],q['imag'])==(P,16)
    X=np.load(x); Y=np.load(y); Z=np.load(F)
    top=np.asarray(d['top_normalization_row'],dtype=np.uint16)
    assert np.array_equal(X['A3'][0].astype(np.int64)%P,top)
    p=rank25/'constraint.u16c'
    assert sha(p)==d['constraint_sha256']
    oldupper=np.memmap(p,dtype='<u2',mode='r',shape=(len(d['labels']),176))[:13]
    labels=[['upper',j] for j in range(13)]
    assert d['labels'][:13]==labels
    extra=177
    h,v=root/'constraint353.u16c',root/'with-top353.u16c'
    with h.open('wb') as f, v.open('wb') as g:
        norm=np.pad(top,(0,extra)).astype('<u2'); norm.tofile(g)
        upper=np.pad(oldupper,((0,0),(0,extra))).astype('<u2')
        upper.tofile(f);upper.tofile(g)
        for k in ('D29','E29','Metric26','Metric24',*TAGS[:2],*TAGS[2:],'Metric22'):
            length=next(len(O[k]) for O in (X,Y,Z) if k in O)
            M=np.concatenate([O[k] if k in O else np.zeros((length,n),dtype=np.int16)
                              for O,n in ((X,176),(Y,2),(Z,175))],axis=1).astype(np.int32)%P
            ix=np.flatnonzero(np.any(M,axis=1))
            labels.extend([k,int(j)] for j in ix)
            m=M[ix].astype('<u2'); m.tofile(f); m.tofile(g)
    assert h.stat().st_size==2*353*len(labels) and v.stat().st_size==h.stat().st_size+706
    dump(root/'rank353-plan.json',dict(schema='11d-frozen-Maxwell-D23-353-rank-input-v1',prime=P,
          columns=353,labels=labels,rows_hashes={f.name:sha(f) for f in (h,v)},
          inputs={name:sha(f) for name,f in [('cubic',x),('previous_two',y),('quartic',F),('upper',p)]}))
    print('actual nonzero literal rows',len(labels),'columns',353,flush=True)


def seal(root):
    plan=root/'rank353-plan.json'
    R=J(plan)
    for k,v in R['rows_hashes'].items():
        assert sha(root/k)==v
    n=len(R['labels'])
    controls=[]
    for name,cols in (('constraint353',n),('with-top353',n+1)):
        f=root/(name+'.log')
        j,p=map(json.loads,f.read_text().splitlines())
        assert (j['rows'],j['columns'],j['prime'])==(353,cols,P)
        assert len(p)==j['rank'] and p==sorted(set(p)) and max(p)<cols
        controls.append((j,p,sha(f)))
    (A,_,_),(B,bp,_)=controls
    assert B['rank']==A['rank']+1 and bp[0]==0
    arr=np.memmap(root/'with-top353.u16c',dtype='<u2',mode='r',shape=(n+1,353))
    rows=arr[bp].astype(np.int64)
    Y=np.c_[rows,np.array([1]+[0]*(len(rows)-1),dtype=np.int64)]
    basis=[]
    for k in range(353):
        m=len(basis)
        if m==len(rows):break
        available=np.flatnonzero(Y[m:,k])
        if not len(available):continue
        j=m+int(available[0])
        Y[[m,j]]=Y[[j,m]]
        Y[m]*=pow(int(Y[m,k]),-1,P);Y[m]%=P
        y=Y[:,k].copy(); y[m]=0
        Y=(Y-y[:,None]*Y[m])%P
        basis.append(k)
    assert len(basis)==len(rows)
    x=np.zeros(353,dtype=np.int64)
    x[basis]=Y[:,-1]
    assert int(arr[0]@x)%P==1
    for k in range(1,n+1,8192):
        assert not np.any(arr[k:min(k+8192,n+1)]@x%P)
    component_blocks={'cubic':range(176),'older_two':range(176,178),
                      'quartic_frame':range(178,350),'quartic_scale':range(350,353)}
    counts={k:int(np.count_nonzero(x[list(i)])) for k,i in component_blocks.items()}
    dump(root/'quartic-normalized-mod257.json',dict(
        schema='11d-frozen-Maxwell-D23-quartic-normalized-modular-witness-v1',
        prime=P,imag=16,raw_columns=353,rank=A['rank'],rank_with_top=B['rank'],
        normalized_solvable=True,normalization_residue=1,nonzero_constraint_rows_verified=n,
        normalized_column_count=int(np.count_nonzero(x)),support_by_block=counts,
        normalized_combination=[[int(k),int(x[k])] for k in np.flatnonzero(x)],
        selected_columns=basis,
        independent_rows=[['top',0] if k==0 else R['labels'][k-1] for k in bp],
        rank_plan_sha256=sha(plan),rank_logs_sha256=[c[2] for c in controls],
        scope='Characteristic 257 at i=16 only. This witness does not establish a rational lift, full descent, or off-shell F/K.'))
    print('verified normalized residue through D23 and M22',counts,flush=True)


def exact_source(frame,root,solver):
    """Lift only the quartic columns in the nonsingular pivot subsystem."""
    from frozen_Maxwell_signed_limbs import encode_signed,write_signed_block
    z=J(root/'quartic-normalized-mod257.json')
    d=J(root/'quartic-device-i16.json')
    W=set(j-178 for j in z['selected_columns'] if 178<=j<350)
    q=J(root/'quartic-stage.json')
    F=np.fromfile(root/'frame-key.u64',dtype='<u8')
    assert len(F)==q['frame_coords']
    out=root/'exact-anchor'
    out.mkdir(exist_ok=True)
    def item(i):
        a=d['column_receipts'][i]
        k,j=a['block'],a['trial']
        s=frame/f'H{k}'
        tag=f'{j:03d}.rational'
        s0=s/(tag+'.tsv')
        f=out/f'col{i+178:03d}.tsv'
        p=out/f'col{i+178:03d}.json'
        r=s/'short.exact-transport.plan'
        rplan=s/(tag+'.plan')
        assert J(s/(tag+'.json'))['simple_raises_exact_zero']==5
        t=J(s/'transfer-plan.json')
        assert sha(r)==t['exact_short_sha256']
        assert sha(rplan)==next(x['rational_sha256'] for x in J(s/'device-selection.json')['selected'] if x['trial']==j)
        if not p.exists():
            g=f.with_suffix('.partial')
            proc=subprocess.run([str(solver),'--transport',str(rplan),str(s0),str(r),str(g)],
                                check=True,capture_output=True,text=True)
            g.replace(f)
            dump(p,json.loads(proc.stdout))
        info=J(p)
        with f.open() as u:
            n=int(u.readline())
            ks=np.empty(info['final_support'],dtype=np.uint64)
            vs=[]
            for row,line in enumerate(u):
                k0,c=map(int,line.split())
                ks[row]=k0
                vs.append(c)
        assert n==int(info['shared_denominator']) and len(vs)==len(ks) and np.all(ks[1:]>ks[:-1])
        where=np.searchsorted(F,ks)
        assert np.all(where<len(F)) and np.array_equal(F[where],ks)
        field=np.fromiter((u%P for u in vs),dtype=np.int64,count=len(vs))*pow(n,-1,P)%P
        good=field!=0
        proof=np.empty(int(good.sum()),dtype=[('key','<u8'),('value','<u4')])
        proof['key']=ks[good];proof['value']=field[good]
        assert len(proof)==a['anchor_support'] and sha256(proof.tobytes()).hexdigest()==a['sha256']
        cap=max(map(abs,vs))
        print('exact transported column',i+178,'verified GPU parity',len(proof),'numerator bits',cap.bit_length(),flush=True)
        return dict(column=i+178,source=vhash(s0),plan=sha(r),denominator=str(n),bound=str(cap),
                    exact_anchor_sha256=sha(f),gpu_full_mod257_sha256=a['sha256'],**info),where,encode_signed(vs)
    with ThreadPoolExecutor(max_workers=4) as ex:
        ans=list(ex.map(item,sorted(W)))
    width=max((a['signed_limbs'].shape[-1] for _,_,a in ans if 'signed_limbs' in a),default=0)
    shape=(len(F)+842,len(ans))
    X=np.zeros(shape+(max(2,width),),dtype=np.uint32) if width else np.zeros(shape,dtype=np.int64)
    for j,(_,rows,u) in enumerate(ans):
        if width:
            buf=np.zeros((len(rows),max(2,width)),dtype=np.uint32)
            write_signed_block(buf,u);X[rows,j]=buf
        else:
            X[rows,j]=u['values']
    f=root/'quartic-exact-anchors.npz'
    np.savez_compressed(f,**({'signed_limbs':X} if width else {'values':X}))
    dump(root/'quartic-exact-anchors.json',dict(
        schema='11d-frozen-Maxwell-quartic-exact-pivot-anchors-v1',columns=[j[0] for j in ans],
        raw_shape=list(shape),output_sha256=sha(f),frame_keys_sha256=sha(root/'frame-key.u64'),
        modular_witness_sha256=sha(root/'quartic-normalized-mod257.json'),
        input_device_sha256=sha(root/'quartic-device-i16.json')))


def vhash(f):
    return sha(f)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    q=p.add_subparsers(dest='act',required=True)
    for name,items in (
        ('stage',('results','fixture','prior','weights','old_stage','old_kernel','frame','scales','out')),
        ('gpu',('prior','bank','root','weights','frame')),
        ('join',('rank25','old','new','root')),
        ('seal',('root',)),
        ('exact_source',('frame','root','solver'))):
        a=q.add_parser(name)
        for k in items:a.add_argument(k,type=Path)
        if name=='gpu':a.add_argument('--i',type=int,choices=(16,241),default=16)
    a=vars(p.parse_args())
    globals()[a.pop('act')](**a)
