#!/usr/bin/env python3
"""Apply the exact cubic dual identity to two wider, authenticated columns."""
import argparse
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from hashlib import file_digest
import json

import numpy as np


def sha(f):
    with f.open('rb') as a:
        return file_digest(a,'sha256').hexdigest()


def J(f):
    return json.loads(f.read_text())


def stage(source,obstruction,new,d25,d23,out):
    O=J(obstruction)
    assert O['normalization_row_in_constraint_span'] and O['verified_source_columns']==176
    Z=np.load(source/'weighted-packet.npz')
    B=np.fromfile(source/'B-imag.i32',dtype='<i4').reshape(32,32)
    p=np.fromfile(source/'A3-words.u32',dtype='<u4')
    want={k:[] for k in ('D25','D23')}
    coeff={}
    C25=J(d25); C23=J(d23)
    for k,u,v in O['coefficients']:
        tag,j=O['independent_rows'][k]
        assert tag in ('upper','D29','Metric24','D27','D25','D23')
        if tag in want:
            want[tag].append(j)
            f=(C25 if tag=='D25' else C23)['denominator'][tag]
            coeff[tag,j]=[str(Fraction(u)*f),str(Fraction(v)*f)]
    srcids=set()
    for k,x in want.items():
        a,b=Z[k+'_by_word'],Z[k+'_by_word_valid']
        found=np.any(b&np.isin(a[...,1],x),axis=1)
        L='DA'+k[1:]+'_inputs'
        srcids.update(map(int,Z[L][found][:,:,1][Z[L+'_valid'][found]]))
    ax=Z['A3_by_word']; good=Z['A3_by_word_valid']
    chosen=np.flatnonzero(np.isin(np.bitwise_count(p),[22,24])&
                           np.any(good&np.isin(ax[...,1],sorted(srcids)),axis=1)).tolist()
    assert chosen
    def bits(m):
        return [k for k in range(32) if m>>k&1]
    S={19:set(),21:set()}
    for w in map(int,p[chosen]):
        n=w.bit_count()
        for k in combinations(bits(w),3):
            S[n-3].add(w^sum(1<<j for j in k))
        if n==22:
            for k in bits(w):
                S[21].add(w^(1<<k))
            for a,b in combinations(bits(w),2):
                q=w^(1<<a)^(1<<b)
                for c in range(32):
                    if c not in (a,b) and (not q>>c&1) and np.any(B[:,c]):
                        S[21].add(q|(1<<c))
    vals=[]
    coords=[]
    for j,g in enumerate((19,21)):
        f=new/f'H{g}.npz'
        assert J(new/f'H{g}-transfer.json')['output_sha256']==sha(f)
        D=np.load(f)
        X=D['coordinates']
        ix=np.flatnonzero(np.isin(X[:,0],list(S[g])))
        assert len(ix)
        v=np.zeros((len(ix),2),dtype=np.int64)
        v[:,j]=D['values'][ix,0]
        vals.append(v); coords.append(X[ix])
    x=np.concatenate(vals); coords=np.concatenate(coords).astype('<u4')
    out.mkdir(parents=True,exist_ok=True)
    coords.tofile(out/'source-keys.u32')
    p[chosen].tofile(out/'A3-words.u32')
    B.tofile(out/'B-imag.i32')
    names=['A3_rows',*(f'{k}{s}' for k in ('D25','D23','DA25_inputs','DA23_inputs')
           for s in (('_by_word','_by_word_valid','_row_count') if not k.startswith('DA') else ('','_valid')))]
    np.savez_compressed(out/'bridge.npz',**{k:Z[k] for k in names},
                        A3_by_word=ax[chosen],A3_by_word_valid=good[chosen],
                        values=x)
    r=dict(schema='11d-Maxwell-H19-H21-D23-dual-bridge-stage-v1',
           obstruction_sha256=sha(obstruction),probed_rows=want,selected_A3_words=len(chosen),
           source_coordinates=[len(q) for q in vals],selected_coefficients=[[k,j,*q] for (k,j),q in coeff.items()],
           packet_sha256=sha(out/'bridge.npz'))
    (out/'bridge-stage.json').write_text(json.dumps(r,indent=2,sort_keys=True)+'\n')
    print(r,flush=True)


def gpu(prior,bank,root,weights):
    from run_frozen_Maxwell_degree31_gpu import Device
    from run_frozen_Maxwell_weighted_gpu import all_arrays,cartan_operator,gpu_a,gpu_d
    a=J(root/'bridge-stage.json')
    assert a['packet_sha256']==sha(root/'bridge.npz')
    K=all_arrays(weights); S=all_arrays(prior/'stage.npz'); U=all_arrays(root/'bridge.npz')
    E=all_arrays(prior/'raw-DA3-primitive-curl.npz')
    cols=np.repeat(np.arange(5280),np.diff(E['offsets'].astype(np.int64)))
    out=[]
    for p,i in ((257,16),(257,241)):
        D=Device(p,i)
        D.mark('initial')
        C,_=D.matrix(prior,S,bank)
        V=D.g(K['V3I'],int(K['V3I_div']))
        for j in range(0,C.shape[1],8192):
            w=C[:,j:j+8192].contiguous()
            C[:,j:j+8192]=D.center(D.dot(V,w,165*D.m**2))
        A=gpu_a(D,C,D.scalar(D.center(D.data(U['values']))),U,root)
        del C
        Q=np.zeros((10560,5280),dtype=np.int16)
        Q[E['rows'],cols]=((E['real']+i*E['imag']+D.m)%p-D.m).astype(np.int16)
        R=cartan_operator(D,D.data(Q),4,K)
        Z={k:gpu_d(D,R,A,U,k,'DA'+k[1:]+'_inputs').cpu().numpy().astype(np.int64)%p for k in a['probed_rows']}
        def mod(x):
            f=Fraction(x)
            return f.numerator*pow(f.denominator,-1,p)%p
        assert np.array_equal(Z['D25'][0],[0,mod('-705290102230471875/64')])
        answer=np.zeros(2,dtype=np.int64)
        for k,j,u,v in a['selected_coefficients']:
            answer+=(mod(u)+i*mod(v))*Z[k][j]
        out.append(dict(prime=p,imag=i,old_dual_on_new_H19_H21=(answer%p).tolist(),
                        known_exact_H21_D25_row_reproduced=True))
    one=any(any(r['old_dual_on_new_H19_H21']) for r in out)
    val=dict(schema='11d-Maxwell-D23-dual-bridge-receipt-v1',old_dual_identity_broken=one,fields=out,
             scope='Applies the earlier exact dual relation to two new globally covariant inputs. A nonzero residue rules out extending that relation, not all possible new obstructions.')
    (root/'bridge-receipt.json').write_text(json.dumps(val,indent=2)+'\n')
    print(val,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    q=p.add_subparsers(dest='action',required=True)
    a=q.add_parser('stage')
    for k in ('source','obstruction','new','d25','d23','out'):a.add_argument(k,type=Path)
    a=q.add_parser('gpu')
    for k in ('prior','bank','root','weights'):a.add_argument(k,type=Path)
    d=p.parse_args()
    if d.action=='stage':stage(d.source,d.obstruction,d.new,d.d25,d.d23,d.out)
    else:gpu(d.prior,d.bank,d.root,d.weights)
