#!/usr/bin/env python3
"""Reconstruct the selected exact Maxwell source columns and their pivot system."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
from subprocess import run

import numpy as np

from frozen_Maxwell_signed_limbs import encode_signed,write_signed_block
from run_frozen_Maxwell_complete_packet import J,sha,P
from seal_frozen_Maxwell_B5_frame import dump
from seal_frozen_Maxwell_complete_packet_mod257 import COUNTS,GROUPS
from stage_frozen_Maxwell_D23_exact_pivots import cbound


def exact_vector(q,capfile,short,solver,output,replay):
    """Return complete coefficients with denominator independently bound to device bytes."""
    plan=q['rational_plan']; bp=q['rational_plan_sha256']
    assert sha(plan)==bp and sha(short)==capfile['exact_short_sha256']
    output.mkdir(parents=True,exist_ok=True)
    raw=output/'projected.tsv'; meta=output/'projected.json'
    if q.get('existing_projection') is not None:
        raw,meta=q['existing_projection']
    if not meta.exists():
        f=output/'projected.partial'
        a=run([str(solver),str(plan),str(f)],check=True,capture_output=True,text=True)
        f.replace(raw);dump(meta,json.loads(a.stdout))
    m=J(meta)
    assert m['simple_raises_exact_zero']==5 and raw.is_file()
    z=output/'anchor.tsv'; w=output/'anchor.json'
    if not w.exists():
        f=output/'anchor.partial'
        a=run([str(solver),'--transport',str(plan),str(raw),str(short),str(f)],
              check=True,capture_output=True,text=True)
        f.replace(z);dump(w,json.loads(a.stdout))
    info=J(w)
    ids=np.empty(info['final_support'],dtype=np.uint64)
    v=[]
    with z.open() as f:
        den=int(f.readline())
        for j,l in enumerate(f):
            i,x=map(int,l.split());ids[j]=i;v.append(x)
    assert len(v)==len(ids) and den==int(info['shared_denominator']) and np.all(ids[1:]>ids[:-1])
    a=(np.fromiter((x%P for x in v),dtype=np.int64,count=len(v))*pow(den,-1,P))%P
    keep=a!=0
    data=np.empty(int(keep.sum()),dtype=[('key','<u8'),('value','<u4')])
    data['key']=ids[keep];data['value']=a[keep]
    assert len(data)==replay['support'] and sha256(data.tobytes()).hexdigest()==replay['anchor_sha256']
    ctx=dict(exact_anchor_sha256=sha(z),exact_plan_sha256=bp,modular_full_anchor_sha256=replay['anchor_sha256'],
             exact_denominator=str(den),numerator_bound=str(max(map(abs,v))),final_support=len(ids))
    print(output.name,'exact source verified',len(ids),ctx['numerator_bound'],flush=True)
    return ids,encode_signed(v),ctx


def build(packet,modular,weights,old_stage,old_kernel,cubic,frame_root,scales,direct_H15,direct_H13,
          results,out,solver):
    from stage_frozen_Maxwell_weighted_packet import metric_bank
    R=J(modular/'sealed-873-mod257.json')
    assert R['cutoffs']['17']['normalized_solvable_mod257'] and R['bottom_nonzero']
    plan=J(modular/'full-rank-plan.json')
    assert R['rank_inputs_sha256']==sha(modular/'full-rank-plan.json')
    selected=R['selected_columns']; rows=R['independent_rows']; n=len(selected)
    assert n==R['rank'] and n==len(rows) and rows[0]==['top',0]
    root=out/'exact-vectors';root.mkdir(parents=True,exist_ok=True)
    V=J(scales/'literal-scale.json')
    pieces=[]; details={}; c0=0
    rescale=np.ones(n,dtype=object)
    W=np.load(weights)
    for d,n0 in zip(range(3,10),COUNTS,strict=True):
        b=packet/f'p{d}'; a=J(b/'band-stage.json'); c1=c0+n0
        chosen=[j-c0 for j in selected if c0<=j<c1]
        if not chosen:
            c0=c1;continue
        file=b/'source-keys.u32'
        assert sha(file)==a['files'][file.name]
        coords=np.fromfile(file,dtype='<u4').reshape(-1,3)
        assert len(coords)==a['source_coordinates']
        w=a['frame_width']; fr=a['frame_rows']
        if d==3:
            f=cubic/'weighted-packet.npz'
            assert sha(f)==a['input_sources']['prefix_values_sha256']
            F=np.load(f); k='signed_limbs' if 'signed_limbs' in F else 'values'
            pieces.append((coords,{k:F[k][:,chosen]},d))
            c0=c1;continue
        columns=[]
        device=b/'band-device-i16.json'
        assert J(device)['residue_sha256']==plan['block_inputs'][d-3]['residue']
        proofs=J(device)['transport_proofs']
        K=(coords[:fr,0].astype(np.uint64)<<9)|coords[:fr,1]
        assert np.all(K[1:]>K[:-1])
        S=None; C=None
        if any(j>=w for j in chosen):
            spec=next(z for z in V['cases'] if z['momentum_degree']==d)
            f=scales/spec['operand']
            assert sha(f)==spec['sha256']==a['input_sources']['literal_scalar_sha256']
            C=np.load(f);assert np.array_equal(C['masks'],coords[fr:,0])
            S=C['values']
        if d==8:
            f=direct_H15/'H15-exact-frame.npz'
            assert sha(f)==a['input_sources']['direct_frame_sha256']
            C=np.load(f); assert np.array_equal(C['coordinates'],coords[:fr])
            direct_values='signed_limbs' if 'signed_limbs' in C else 'values'
            direct={direct_values:C[direct_values]}
        elif d==9:
            f=direct_H13/'H13-exact-frame.json'; h=J(f)
            assert sha(f)==a['input_sources']['direct_frame_sha256']
            direct={'values':np.array(h['complete_anchor_basis'],dtype=np.int64).T}
        def task(j):
            global_id=j+c0
            if j>=w:
                return (np.arange(fr,len(coords)),{'values':S[:,j-w]},1,None)
            if d>=8:
                return (np.arange(fr),{k:v[:,j] for k,v in direct.items()},1,None)
            p=proofs[j]; block=p['block']; trial=p['trial']
            g=frame_root/f'H{31-2*d}-frames'/f'H{block}'
            selection=J(g/'device-selection.json')
            meta=next(x for x in selection['selected'] if x['trial']==trial)
            plan_file=g/meta['rational']
            name=plan_file.name.removesuffix('.plan')
            raw,rep=g/(name+'.tsv'),g/(name+'.json')
            q=dict(rational_plan=plan_file,rational_plan_sha256=meta['rational_sha256'],
                   existing_projection=(raw,rep) if raw.is_file() and rep.is_file() else None)
            stage=J(g/'transfer-plan.json')
            ids,exact,c=exact_vector(q,stage,g/stage['exact_short_plan'],solver,root/f'col{global_id:03d}',p)
            ix=np.searchsorted(K,ids)
            assert np.all(ix<len(K)) and np.array_equal(K[ix],ids)
            return ix,exact,int(c['exact_denominator']),c
        with ThreadPoolExecutor(max_workers=7) as ex:
            cols=list(ex.map(task,chosen))
        width=max([2]+[g['signed_limbs'].shape[-1] for _,g,_,_ in cols if 'signed_limbs' in g])
        A=np.zeros((len(coords),len(chosen),width),dtype=np.uint32)
        for j,(ix,g,x,t) in enumerate(cols):
            temp=np.zeros((len(ix),width),dtype=np.uint32)
            write_signed_block(temp,g);A[ix,j,:]=temp
            k=c0+chosen[j]
            rescale[selected.index(k)]=x
            if t:details[str(k)]=t
        pieces.append((coords,{'signed_limbs':A},d))
        c0=c1
    width=max([2]+[G['signed_limbs'].shape[-1] for _,G,_ in pieces if 'signed_limbs' in G])
    coords=np.concatenate([Z for Z,_,_ in pieces])
    sizes=[list(next(iter(X.values())).shape[:2]) for _,X,_ in pieces]
    A=np.zeros((len(coords),n,width),dtype=np.uint32)
    r=c=0
    for (_,X,_),(m,k) in zip(pieces,sizes,strict=True):
        write_signed_block(A[r:r+m,c:c+k],X);r+=m;c+=k
    assert (r,c)==A.shape[:2]
    cap=max(cbound(X) for _,X,_ in pieces)
    del pieces
    coords.astype('<u4').tofile(out/'source-keys.u32')
    L=np.load(packet/'full-layout.npz')
    L['A3_words'].astype('<u4').tofile(out/'A3-words.u32')
    L['bracket'].astype('<i4').tofile(out/'B-imag.i32')
    T={k:L[k] for k in L.files if k not in ('A3_words','bracket')}
    metric=[f'Metric{k}' for k in range(26,15,-2)]
    p=out/'weighted-packet.npz'
    np.savez_compressed(p,signed_limbs=A,input_count=n,metric_labels=np.array(metric),**T)
    del A
    metric_bank(results,old_stage,old_kernel,coords,W,out,labels=metric)
    export=defaultdict(list)
    for k,i in rows:
        if k!='upper':export['A3' if k=='top' else k].append(i)
    dump(out/'pivot-export.json',{k:sorted(v) for k,v in export.items()})
    indices=[j for j,n0 in zip(range(3,10),COUNTS,strict=True)
             if any(sum(COUNTS[:j-3])<=k<sum(COUNTS[:j-2]) for k in selected)]
    f=out/'packet.json'
    dump(f,dict(schema='11d-frozen-Maxwell-full-exact-pivot-source-v1',source_count=n,
         source_table_shape=[len(coords),n],source_global_numerator_bound=str(cap),
         modular_column_rescalings=[str(x) for x in rescale],joint_columns=selected,
         selected_source_groups=[f'p{j}' for j in indices],verified_transported_source_columns=details,
         bottom_index=J(packet/'layout.json')['bottom_index'],
         hashes={k:sha(out/k) for k in ('source-keys.u32','A3-words.u32','B-imag.i32','weighted-packet.npz',
                                      'metric-gauge.npz','pivot-export.json')},
         inputs=dict(modular_witness=sha(modular/'sealed-873-mod257.json'),
                     profile=sha(packet/'layout.json'),weights=sha(weights))))
    dump(out/'source-partitions.json',dict(packet_sha256=sha(f),source_shape=[len(coords),n],ordered_part_shapes=sizes))
    dump(out/'full-expected-rows.json',{'raw_row_counts':plan['raw_row_counts']})
    print(n,'exact source columns in',len(coords),'literal coordinates; maximum numerator bound',cap.bit_length(),'bits',flush=True)


def solve(packet,root,capacity,upper,modular,out):
    from reconstruct_frozen_Maxwell_176_pivots import residues
    from reconstruct_frozen_Maxwell_degree31 import gaussian_solve,evaluate,numbers
    B=J(capacity); e=J(packet/'pivot-export.json')
    stage=J(packet/'packet.json');cols=stage['joint_columns'];n=len(cols)
    A=J(modular/'sealed-873-mod257.json')
    assert A['selected_columns']==cols and n==len(A['independent_rows'])
    assert sha(modular/'sealed-873-mod257.json')==stage['inputs']['modular_witness']
    vals,h=residues(root,B,e,n)
    M={}
    for k,x in e.items():
        for at,j in enumerate(x):M[k,j]=list(zip(vals[k][0][at],vals[k][1][at],strict=True))
    for j,row in enumerate(J(upper)['rows']):
        assert len(row)==71
        M['upper',j]=[tuple(map(int,row[k])) if k<71 else (0,0) for k in cols]
    matrix=[M['A3' if k=='top' else k,i] for k,i in A['independent_rows']]
    rhs=[(-2*B['denominator']['A3'],0)]+[(0,0)]*(n-1)
    x=gaussian_solve(matrix,rhs); z=dict(enumerate(x))
    assert [evaluate(r,z) for r in matrix]==rhs
    dump(out,dict(schema='11d-frozen-Maxwell-full-rational-pivot-candidate-v1',
                  exact_verified_pivot_rows=n,source_columns=cols,candidate=numbers(z),
                  normalization=-2,hashes=dict(packet=sha(packet/'packet.json'),upper=sha(upper),
                    modular=sha(modular/'sealed-873-mod257.json'),capacity=sha(capacity),fields=h),
                  scope='Exact on the selected square subsystem. Full residual proof remains required.'))
    print('normalized exact pivot solution',n,'rows',flush=True)


def canary(packet,modular,check):
    S=J(packet/'packet.json'); plan=J(modular/'full-rank-plan.json')
    k=check/'rows.npz'; g=J(check/'device.json'); e=J(packet/'pivot-export.json')
    assert g['residue_sha256']==sha(k) and g['packet_sha256']==sha(packet/'packet.json')
    cols=S['joint_columns']; n=len(cols)
    d=np.array([int(x)%P for x in S['modular_column_rescalings']],dtype=np.int64)
    f=modular/'with-top.u16c'
    assert plan['row_hashes'][f.name]==sha(f)
    lookup={tuple(z):i+1 for i,z in enumerate(plan['labels'])}
    m=np.memmap(f,dtype='<u2',mode='r',shape=(len(lookup)+1,873))
    T=np.load(k); assert set(T.files)==set(e)
    for tag,rows in e.items():
        p=[0 if tag=='A3' and j==0 else lookup[tag,j] for j in rows]
        assert np.array_equal(T[tag].astype(np.int64)%P,m[p][:,cols]*d%P),tag
    dump(check/'parity.json',dict(columns=n,rows=sum(map(len,e.values())),prime=P,
         exact_input_sha256=sha(packet/'packet.json'),selected_residue_sha256=sha(k),
         full_rank_operand_sha256=sha(f)))
    print('all selected exact input residues agree with full modular operation',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    q=p.add_subparsers(dest='act',required=True)
    for name,args in (
        ('build',('packet','modular','weights','old_stage','old_kernel','cubic','frame_root','scales',
                  'direct_H15','direct_H13','results','out','solver')),
        ('solve',('packet','root','capacity','upper','modular','out')),
        ('canary',('packet','modular','check'))):
        a=q.add_parser(name)
        for k in args:a.add_argument(k,type=Path)
    v=vars(p.parse_args())
    globals()[v.pop('act')](**v)
