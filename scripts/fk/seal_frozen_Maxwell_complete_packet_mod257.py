#!/usr/bin/env python3
"""Join literal degrees and certify a normalized full Maxwell packet over F257."""
import argparse
from pathlib import Path

import numpy as np

from run_frozen_Maxwell_complete_packet import J,sha,P
from seal_frozen_Maxwell_B5_frame import dump,read_jsonl

GROUPS=(
    (29,('D29','E29','Metric26')),
    (27,('D27','E27')),
    (25,('D25','E25','Metric24')),
    (23,('D23','E23','Metric22')),
    (21,('D21','E21','Metric20')),
    (19,('D19','E19','Metric18')),
    (17,('D17','E17','Metric16')),
)
COUNTS=(176,175,203,168,111,38,2)
I=16


def cov(info,rows,tagcount=None):
    D=J(info)
    assert D['residue_sha256']==sha(rows)
    assert D['prime']==P and D.get('imag',D.get('i_residue'))==I
    r=np.load(rows)
    if tagcount is not None:
        assert D['columns']==tagcount
    return r


def corrected_quartic(old,scalar,out):
    """Replace only the three chart-dependent fourth-order scalar columns."""
    q=old/'quartic-device-i16.json'
    a=old/'quartic-rows-i16.npz'
    D=J(q); assert D['output_sha256']==sha(a) and (D['prime'],D['imag'])==(P,I)
    s=scalar/'band-rows-i16.npz'
    e=scalar/'band-device-i16.json'
    V=cov(e,s,3)
    assert J(scalar/'band-stage.json')['mode']=='scalar'
    out.mkdir(parents=True,exist_ok=True)
    dst=out/a.name
    X=np.load(a)
    y={}
    changed=[]
    for k in X.files:
        A=X[k].copy(); assert A.shape[1]==175
        B=V[k] if k in V else np.zeros((len(A),3),dtype=np.int16)
        assert B.shape==(len(A),3)
        changed.append((k,int(np.count_nonzero((A[:,172:].astype(np.int64)-B)%P))))
        A[:,172:]=B; y[k]=A
    np.savez_compressed(dst,**y)
    D['origin_uncorrected_sha256']=sha(q)
    D['output_sha256']=sha(dst)
    D['literal_scalar_correction']=dict(receipt_sha256=sha(e),changed_cells=changed,
                                       authenticated_rotated_scale=J(scalar/'band-stage.json')['input_sources'])
    composite=out/'quartic-stage.json'
    dump(composite,dict(schema='11d-frozen-Maxwell-quartic-literal-scalar-overlay-v1',
         source_frame_stage_sha256=sha(old/'quartic-stage.json'),
         scalar_stage_sha256=sha(scalar/'band-stage.json'),
         retained_frame_columns=172,rotated_scalar_columns=3,
         old_column_zero_by_grade=J(old/'quartic-stage.json')['zero_by_grade']))
    D['stage_sha256']=sha(composite)
    dump(out/q.name,D)
    return


def join(packet,upper,old,quartic,out):
    L=J(packet/'layout.json')
    S=[packet/f'p{d}' for d in range(3,10)]
    data=[]
    inputs=[]
    for f,n in zip(S,COUNTS,strict=True):
        stage=f/'band-stage.json'; b=J(stage)
        assert b['layout_sha256']==sha(packet/'layout.json')
        g=f/'band-device-i16.json'
        assert J(g)['operand_sha256']==sha(stage)
        a=f/'band-rows-i16.npz'
        H=cov(g,a,n); data.append(H)
        inputs.append(dict(degree=b['momentum_degree'],stage=sha(stage),residue=sha(a),receipt=sha(g)))
    C=cov(old/'device.json',old/'rows.npz',176)
    for k in C.files:
        if k=='A3':
            assert np.array_equal(data[0]['top'][0]%P,C[k][0]%P)
        else:
            assert np.array_equal(data[0][k]%P,C[k]%P),k
    y=quartic/'quartic-rows-i16.npz'
    assert J(quartic/'quartic-device-i16.json')['output_sha256']==sha(y)
    Q=np.load(y)
    for k in Q.files:
        z=data[1][k] if k in data[1] else np.zeros_like(Q[k])
        assert np.array_equal(z%P,Q[k]%P),k
    n=sum(COUNTS);assert n==873
    def slice_join(k,rows):
        values=[]
        for s,c in zip(data,COUNTS,strict=True):
            a=s[k] if k in s else np.zeros((rows,c),dtype=np.int16)
            assert a.shape==(rows,c)
            values.append(a.astype(np.int32))
        return (np.concatenate(values,axis=1)%P).astype('<u2')
    T=slice_join('top',1); B=slice_join('bottom',1)
    assert T[0,:71].any() and not T[0,71:].any() and B[0,554:].any()
    A=J(upper)['rows']
    assert len(A)==13 and all(len(x)==71 for x in A)
    pad=np.zeros((13,n),dtype='<u2')
    for j,v in enumerate(A):
        pad[j,:71]=[(int(x)+I*int(y))%P for x,y in v]
    labels=[['upper',j] for j in range(13)]
    cut={};raw={}
    out.mkdir(parents=True,exist_ok=True)
    a=out/'constraint.u16c'; b=out/'with-top.u16c'; bb=out/'with-bottom.u16c'
    with a.open('wb') as x,b.open('wb') as y,bb.open('wb') as z:
        T.tofile(y);T.tofile(z)
        for f in (x,y,z):pad.tofile(f)
        for d,tags in GROUPS:
            for k in tags:
                q=slice_join(k,L['sizes'][k])
                ix=np.flatnonzero(np.any(q,axis=1))
                labels.extend([k,int(j)] for j in ix)
                for f in (x,y,z):q[ix].tofile(f)
                raw[k]=dict(available_rows=len(q),nonzero_rows=len(ix))
            cut[str(d)]=len(labels)
        B.tofile(z)
    assert [f.stat().st_size for f in (a,b,bb)]==[2*n*(len(labels)+k) for k in range(3)]
    dump(out/'full-rank-plan.json',dict(schema='11d-frozen-Maxwell-complete-873-rank-input-v1',
         prime=P,imag=I,columns=n,ordered_source_counts=COUNTS,block_inputs=inputs,
         layout_sha256=sha(packet/'layout.json'),upper_sha256=sha(upper),
         earlier_literal_prefix_sha256=sha(old/'rows.npz'),corrected_quartic_sha256=sha(quartic/'quartic-device-i16.json'),
         row_hashes={f.name:sha(f) for f in (a,b,bb)},labels=labels,cutoff_rows=cut,raw_row_counts=raw,
         top=T[0].tolist(),bottom=B[0].tolist()))
    print('full joined literal packet',len(labels),'nonzero rows;',n,'columns',flush=True)


def solve(M,rhs,p=P):
    A=np.c_[M,rhs].astype(np.int64)%p
    piv=[]
    for k in range(M.shape[1]):
        j=len(piv)
        if j==len(M):break
        a=np.flatnonzero(A[j:,k])
        if not len(a):continue
        q=int(a[0])+j
        A[[j,q]]=A[[q,j]]
        A[j]=A[j]*pow(int(A[j,k]),-1,p)%p
        c=A[:,k].copy(); c[j]=0
        A=(A-c[:,None]*A[j])%p
        piv.append(k)
    assert len(piv)==len(M)
    x=np.zeros(M.shape[1],dtype=np.int64);x[piv]=A[:,-1]
    assert np.array_equal((M@x)%p,rhs)
    return x,piv


def seal(root):
    f=root/'full-rank-plan.json'; L=J(f)
    n=L['columns']; m=len(L['labels'])
    info=[]; bodies=[]
    for k,key in enumerate(('constraint','with-top','with-bottom')):
        a=root/(key+'.u16c'); b=root/(key+'.log')
        assert L['row_hashes'][a.name]==sha(a)
        R,Ix=read_jsonl(b)
        assert R['rows']==n and R['columns']==m+k and R['prime']==P
        assert len(Ix)==R['rank'] and Ix==sorted(set(Ix)) and (not Ix or max(Ix)<m+k)
        info.append((R,Ix,sha(b)))
        bodies.append(np.memmap(a,dtype='<u2',mode='r',shape=(m+k,n)))
    (a,ai,_),(b,bi,_),(c,ci,_)=info
    cat={}
    for d,_ in GROUPS:
        j=L['cutoff_rows'][str(d)]
        s=sum(k<j for k in ai);t=sum(k<j+1 for k in bi)
        assert s<=t<=s+1
        cat[str(d)]=dict(constraint_rank=s,with_top_rank=t,normalized_solvable_mod257=t>s)
    result=dict(schema='11d-frozen-Maxwell-complete-873-mod257-v1',prime=P,imag=I,source_columns=n,
                cutoffs=cat,rank=b['rank'],rank_with_bottom=c['rank'],rank_inputs_sha256=sha(f),
                row_log_sha256=[r[2] for r in info],literal_nonzero_constraint_rows=m,
                all_lorentz_covariant_Maxwell_matter_source_degrees=[0,9],
                scope='Complete stated polynomial Maxwell packet at one exact split finite field. Not a rational lift or an off-shell F/K construction.')
    if b['rank']==a['rank']+1:
        assert bi[0]==0
        V=bodies[1]
        rhs=np.r_[1,np.zeros(len(bi)-1,dtype=np.int64)]
        v,selected=solve(V[bi].astype(np.int64),rhs)
        for j in range(1,m+1,8192):
            assert not np.any((V[j:min(j+8192,m+1)]@v)%P)
        bot=int(bodies[2][-1]@v)%P
        result.update(normalization=1,bottom=bot,
                      bottom_is_fixed_by_constraints_and_top=c['rank']==b['rank'],
                      bottom_nonzero=bot!=0,
                      normalized_combination=[[int(j),int(v[j])] for j in np.flatnonzero(v)],
                      selected_columns=selected,
                      independent_rows=[['top',0] if j==0 else L['labels'][j-1] for j in bi])
    else:
        assert b['rank']==a['rank']
    dump(root/'sealed-873-mod257.json',result)
    print(cat,'bottom',result.get('bottom','no witness'),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    q=p.add_subparsers(dest='action',required=True)
    for n,k in (('corrected_quartic',('old','scalar','out')),
                ('join',('packet','upper','old','quartic','out')),
                ('seal',('root',))):
        a=q.add_parser(n)
        for key in k:a.add_argument(key,type=Path)
    a=vars(p.parse_args())
    globals()[a.pop('action')](**a)
