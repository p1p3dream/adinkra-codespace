#!/usr/bin/env python3
"""Exact B5 root replay of the global frozen A3 coefficient tensors."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np


def sha(path):
    with path.open("rb") as stream:
        s=sha256()
        for bytes_ in iter(lambda: stream.read(1<<20),b""):
            s.update(bytes_)
        return s.hexdigest()


def stage(fixture,out):
    from stage_frozen_Maxwell_top_intertwiners import gamma_matrices
    from stage_frozen_Maxwell_B5_endpoint import POS,SIM,dual,root_matrices
    cl=json.loads(fixture.read_text())
    (_,_,_,S,V,H,_,_), roots=root_matrices(cl)
    H=H[1:].reshape(320,320)
    invH=np.kron(dual(V)[1:,1:],dual(S))
    assert np.array_equal(invH@H,np.eye(320))
    eta=np.array([-1]+[1]*10)
    def matrix(cols):
        x=np.zeros((len(cols),len(cols)))
        for j,col in enumerate(cols):
            for i,c in col.items(): x[i,j]=float(c)
        return x
    def integral(mat):
        assert np.array_equal(mat,mat.round())
        assert np.max(np.abs(mat.real))<=8
        return mat.astype(np.complex128)
    spin=[];vec=[];geo=[];frame=[];den=[]
    for r in SIM:
        for s,v,h in roots[POS.index(r)]:
            raw=(S@matrix(s)@dual(S),V@matrix(v)@dual(V),H@matrix(h)@invH)
            d=next(z for z in (1,2,4,8,16,32,64,128,256,512)
                   if all(np.array_equal(z*a,(z*a).round()) for a in raw))
            A,B,F=(integral(d*a) for a in raw)
            den.append(d)
            spin.append(A);vec.append(B);geo.append(B*eta[:,None]*eta[None,:]);frame.append(F)
    charge=np.zeros((32,32),dtype=np.int64)
    for j,(i,c) in enumerate(cl['C_inverse_columns']): charge[i,j]=-c
    B=(charge@gamma_matrices(cl)).real.astype('<i2')
    assert np.array_equal(B,B.transpose(0,2,1))
    for d,v in zip(spin,vec,strict=True):
        assert np.array_equal(np.einsum('ab,bij->aij',v,B),d.T@B+B@d)
    out.mkdir(parents=True,exist_ok=True)
    B.tofile(out/'global-raw-brackets.i16')
    np.savez(out/'global-raw-roots.npz',spin=spin,vec=vec,geo=geo,frame=frame)
    (out/'root-stage.json').write_text(json.dumps(dict(fixture_sha256=sha(fixture),
        roots_sha256=sha(out/'global-raw-roots.npz'),brackets_sha256=sha(out/'global-raw-brackets.i16'),
        root_denominators=den,checked_bracket_intertwining=10),indent=2,sort_keys=True)+'\n')


def ext(a,k):
    from scipy.sparse import csr_matrix
    spaces=list(combinations(range(a.shape[0]),k))
    index={b:i for i,b in enumerate(spaces)}
    rows=[]; cols=[]; values=[]
    for j,b in enumerate(spaces):
        for n,x in enumerate(b):
            for i in np.flatnonzero(a[:,x]):
                z=b[:n]+(int(i),)+b[n+1:]
                if len(set(z))!=k: continue
                rows.append(index[tuple(sorted(z))]);cols.append(j)
                values.append(complex(a[i,x])*(-1)**sum(z[l]>z[r] for l,r in combinations(range(k),2)))
    return csr_matrix((values,(rows,cols)),shape=(len(spaces),len(spaces)),dtype=np.complex128)


def verify(raw,root,out,mutation=False):
    from scipy.sparse import csr_matrix, eye, kron, vstack
    o=out
    sh=json.loads((root/'root-stage.json').read_text())
    assert sha(root/'global-raw-roots.npz')==sh['roots_sha256']
    assert sha(root/'global-raw-brackets.i16')==sh['brackets_sha256']
    F=165; H=320
    shapes={"cubic":(4960,raw/'cube-raw.i16','<i2'),
            "linear":(32*11,o/'global-linear.i32','<i4'),
            "scale_wedge":(496,o/'global-scale.i32','<i4'),
            "scale_constant":(11,o/'global-scale.i32','<i4')}
    # Check specialization at p_7=1, p_8=i using the original raw pinned banks.
    linear=np.memmap(shapes['linear'][1],dtype='<i4',mode='r',shape=(F,H,32,11))
    fixed=np.memmap(raw/'linear-raw.i32',dtype='<i4',mode='r',shape=(F,H,32,2))
    assert all(np.array_equal(-linear[j,:,:,8],fixed[j,:,:,0]) and
               np.array_equal(linear[j,:,:,7],fixed[j,:,:,1]) for j in range(F))
    scale=np.memmap(shapes['scale_wedge'][1],dtype='<i4',mode='r',shape=(F,507))
    fixed2=np.memmap(raw/'scale-raw.i32',dtype='<i4',mode='r',shape=(F,497,2))
    assert np.array_equal(scale[:,:496],fixed2[:,:496,1]) and not fixed2[:,:496,0].any()
    assert np.array_equal(scale[:,496+7],fixed2[:,496,0])
    assert np.array_equal(scale[:,496+8],fixed2[:,496,1])
    roots=np.load(root/'global-raw-roots.npz')
    verdict={}
    for label,(d,file,typ) in shapes.items():
        if label=='cubic':
            data=np.memmap(file,dtype=typ,mode='r',shape=(F,H,d))
            M=vstack([csr_matrix(data[j].T,dtype=np.int64) for j in range(F)],format='csr')
            if mutation:
                M[0,0] += 1
        elif label=='linear':
            L=linear.reshape(F,H,d)
            M=vstack([csr_matrix(L[j].T,dtype=np.int64) for j in range(F)],format='csr')
        else:
            M=csr_matrix((scale[:,:496] if label=='scale_wedge' else scale[:,496:]).reshape(F*d,1).astype(np.int64))
        bad=[]; tested=0
        for S,V,G,A in zip(*(roots[t] for t in ('spin','vec','geo','frame')),strict=True):
            op=(ext(S,3) if label=='cubic' else
                kron(csr_matrix(S),eye(11,dtype=np.int64),format='csr')+
                kron(eye(32,dtype=np.int64),csr_matrix(V),format='csr') if label=='linear' else
                ext(S,2) if label=='scale_wedge' else csr_matrix(V))
            du=kron(ext(G,3),eye(d,dtype=np.int64),format='csr')+kron(eye(F,dtype=np.int64),op,format='csr')
            # Checked absolute sum bound, also covering subtraction and the
            # 320-term source action. Gaussian integer operations in complex128
            # are exact under the checked envelope (abs rounded up).
            bound=int(np.max(np.abs(M.data),initial=0))*(
                int(np.ceil(np.max(np.asarray(abs(du).sum(axis=1)))))+
                int(np.ceil(np.max(np.abs(A).sum(axis=0)))))
            assert 4*bound<2**52
            res=du@M
            if label in ('cubic','linear'): res-=M@csr_matrix(A)
            res.eliminate_zeros()
            bad.append(res.nnz)
            tested+=res.shape[0]*res.shape[1]
        verdict[label]=dict(operator_shape=M.shape,coefficients=M.nnz,
                            checked_identities=tested,nonzero_root_residuals=bad)
        print(label,verdict[label],flush=True)
    assert (any(verdict['cubic']['nonzero_root_residuals']) if mutation
            else all(not any(d['nonzero_root_residuals']) for d in verdict.values()))
    (o/('mutation.json' if mutation else 'global-A3-covariance.json')).write_text(json.dumps(dict(
        schema='11d-frozen-literal-A3-global-B5-covariance-v1',symbols=verdict,
        roots_stage=sh,mutation=mutation,
        specializations_identical={'line':F*H*32*2,'scale':F*497*2},
        pinned_input_sha256={f:sha(raw/f) for f in ('strict-A3-formal-plan.bin','gamma.i16','h-dual.i16','cube-raw.i16',
                                                  'linear-raw.i32','scale-raw.i32')},
        full_polynomial_coefficients_sha256={f:sha(o/f) for f in ('global-linear.i32','global-scale.i32')},
        ),sort_keys=True,indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);q=p.add_subparsers(dest='action',required=True)
    a=q.add_parser('stage');b=q.add_parser('verify')
    for x in ('fixture','out'): a.add_argument(x,type=Path)
    for x in ('raw','root','out'): b.add_argument(x,type=Path)
    b.add_argument('--mutation',action='store_true')
    v=vars(p.parse_args()); globals()[v.pop('action')](**v)
