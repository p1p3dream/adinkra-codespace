#!/usr/bin/env python3
"""Lift the fixed PBW28 normalization over Gaussian integers at powers of 257."""

import argparse
import atexit
import json
import os
from pathlib import Path
import struct
import subprocess
import time

import numpy as np

from frozen_Maxwell_signed_limbs import decode_signed
from lift_frozen_flat30_prime_power import Root, Literal
from reconstruct_frozen_flat30_gaussian import packet
from run_frozen_flat_degree4_sample import split_csr
from run_frozen_flat_top_leading import load, put, sh


P = 257


def centered(a):
    return (a+P//2)%P-P//2


class ResidentCompact:
    def __init__(self, binary, factor, rank, wave=None, seed=None):
        self.rank=rank
        self.wave=wave is not None
        cmd=[str(binary.resolve()),str(factor.resolve())]
        if self.wave:
            cmd+=['--wave',str(wave.resolve()),str(seed)]
        self.proc=subprocess.Popen(cmd,
            text=True,stdin=subprocess.PIPE,stdout=subprocess.PIPE)
        atexit.register(self.close)
        ready=json.loads(self.proc.stdout.readline())
        assert ready['resident_ready'] and ready['prime']==P
        print('resident compact factor loaded',factor,round(ready['wall_seconds'],3),flush=True)

    def __call__(self, rhs, out):
        paths=[str(p.resolve()) for p in (rhs,out)]
        assert not any(c.isspace() for p in paths for c in p)
        self.proc.stdin.write(' '.join(paths)+'\n')
        self.proc.stdin.flush()
        receipt=json.loads(self.proc.stdout.readline())
        assert receipt['rank']==self.rank and receipt.get('wavefront',False)==self.wave

    def close(self):
        if not self.proc.stdin.closed:
            self.proc.stdin.close()
        rc=self.proc.wait()
        if rc:
            raise RuntimeError(f'resident compact server exited with {rc}')


def invert_cuda(A, kernel, work):
    import torch
    n=len(A)
    assert A.shape==(n,n) and A.min()>=0 and A.max()<P
    assert n*(P//2)**2<2**24
    f=work/'square-with-negative-identity.u16c'
    with f.open('wb') as w:
        np.asarray(A.T,dtype='<u2',order='C').tofile(w)
        (np.eye(n,dtype='<u2')*(P-1)).tofile(w)
    q=work/'inverse-kernel.bin'
    subprocess.run([str(kernel.resolve()),str(n),str(2*n),str(n),str(f),str(q)],check=True)
    with q.open('rb') as r:
        assert struct.unpack('<8sIII',r.read(20))==(b'FKBAS001',P,2*n,n)
        G=np.fromfile(r,dtype='<u2').reshape(2*n,n).astype(np.int64)
    assert G.max()<P and np.array_equal(G[n:],np.eye(n,dtype=np.int64))
    def dev(t):
        return torch.as_tensor(centered(t),dtype=torch.float32,device='cuda')
    I=torch.remainder((dev(A)@dev(G[:n])).to(torch.int64),P).cpu().numpy()
    assert np.array_equal(I,np.eye(n,dtype=np.int64))
    return G[:n]


class PivotOperator(Literal):
    def __init__(self, cache_dir, normalization, keys_digest, E, roots, kernel, work):
        import torch
        work.mkdir(exist_ok=True)
        f=cache_dir/'checked-exact-pivots.json'
        H=load(f)
        assert H['characteristic_zero_operator'] and H['normalization_sha256']==sh(normalization)
        cache=cache_dir/'operator'
        meta=load(cache/'literal-square-operator.json')
        control=cache/'literal-square-control.json'
        assert H['operator_control_sha256']==sh(control) and load(control)['all_entries_match']
        assert meta['source_coordinates_sha256']==keys_digest
        q=cache/'literal-square-operator.npz'
        assert sh(q)==H['operator_sha256']==meta['operator_sha256']
        self.p=P
        N=load(normalization)
        self.i=N['imag']
        assert self.i**2%P==P-1
        self.ids=np.asarray(N['pivot_columns'])
        with np.load(q) as a:
            self.ix=a['indices'];self.off=a['offsets'];self.den=a['denominators']
            self.rhs=a['rhs'].astype(object)*self.den.astype(object)[:,None]
            self.r,self.s=(decode_signed({k:a[f'{tag}_{k}'] for k in ('values','signed_limbs')
                                      if f'{tag}_{k}' in a}).astype(object) for tag in ('real','imag'))
            rows,cols=map(int,a['shape'])
        assert rows==len(self.ids)==N['rank']==H['rows']
        assert cols==len(E)+sum(v.n for v in roots)==H['root_coordinate_count']
        assert self.off[-1]==len(self.r)==len(self.s)==len(self.ix)
        assert self.ix.min()>=0 and self.ix.max()<cols
        self.inverse_den=np.array([pow(int(d),-1,P) for d in self.den],dtype=np.int64)
        R=(self.r%P).astype(np.int64);S=(self.s%P).astype(np.int64)
        row=np.repeat(np.arange(rows),np.diff(self.off))
        e=torch.as_tensor(centered(E),dtype=torch.float32,device='cuda')
        blocks=[e,*[v.device for v in roots]]
        assert all(x.dtype==torch.float32 for x in blocks)
        self.inverses=[]
        for tag,i in [('plus',self.i),('minus',P-self.i)]:
            A=np.empty((rows,len(self.ids)),dtype=np.int64)
            x0=k0=0
            av=centered(R+i*S)
            for B in blocks:
                n,k=B.shape
                select=np.flatnonzero((self.ids>=k0)&(self.ids<k0+k))
                if len(select):
                    active=(self.ix>=x0)&(self.ix<x0+n)
                    rr=row[active]; cc=self.ix[active].astype(np.int64)-x0
                    ptr=np.r_[0,np.cumsum(np.bincount(rr,minlength=rows))]
                    ptr,fold=split_csr(ptr,512)
                    assert np.array_equal(np.repeat(fold,np.diff(ptr)),rr)
                    assert int(np.diff(ptr).max(initial=0))*(P//2)**2<2**24
                    op=torch.sparse_csr_tensor(
                        torch.as_tensor(ptr,device='cuda'),torch.as_tensor(cc,device='cuda'),
                        torch.as_tensor(av[active],dtype=torch.float32,device='cuda'),
                        size=(len(fold),n),device='cuda')
                    fold=torch.as_tensor(fold,device='cuda')
                    for rg in np.array_split(select,(len(select)+47)//48):
                        ids=torch.as_tensor(self.ids[rg]-k0,device='cuda')
                        part=torch.sparse.mm(op,torch.index_select(B,1,ids)).to(torch.int64)
                        dst=torch.zeros((rows,len(rg)),device='cuda',dtype=torch.int64)
                        dst.index_add_(0,fold,torch.remainder(part,P))
                        A[:,rg]=torch.remainder(dst,P).cpu().numpy()
                x0+=n;k0+=k
            assert x0==cols and k0==N['sample_shape'][1]
            A=(A*self.inverse_den[:,None])%P
            if tag=='plus':
                square=normalization.parent/'literal-square.u16'
                assert sh(square)==N['square_sha256']
                assert np.array_equal(A,np.fromfile(square,dtype='<u2').reshape(A.shape))
            dest=work/tag
            dest.mkdir(exist_ok=True)
            self.inverses.append(invert_cuda(A,kernel,dest))
        self.checked_cache_sha=sh(f)


def lift(anchor, d3_signed, d3_root, d4_signed, d4_root, normalization, gaussian,
         cache, factors, keys, out, digits, resume_from=None, resident=None, resident_names=(),
         wavefront=False):
    import torch
    assert digits>=2
    out.mkdir(parents=True,exist_ok=True)
    assert not (out/'digit-0001.npy').exists()
    torch.backends.cuda.matmul.allow_tf32=False
    torch.set_float32_matmul_precision('highest')
    N=load(normalization)
    R,y,receipt=packet(gaussian)
    assert N['prime']==R['prime']==P and R['full_lift_checked_in_both_embeddings']
    assert R['common_pivots_sha256']==sh(normalization) and R['row_count_checked']==621944
    assert R['source_coordinates_sha256']==sh(keys)
    ordered_keys=np.fromfile(keys,dtype='<u4').reshape(-1,3)
    f=anchor/'exact-leading-sources.npz'
    assert load(f.with_suffix('.json'))['source_sha256']==sh(f)
    with np.load(f) as data:
        E=data['X'].astype(np.int64)
        assert np.array_equal(data['source_keys'],ordered_keys[:len(E)])
    h,k=E.shape
    assert int(np.abs(E).max())*(P-1)*k<2**62
    roots=[];names=[];signed_digests={};factor_digests={}
    start=h
    for signed,ref,degree in [(d3_signed,d3_root,3),(d4_signed,d4_root,4)]:
        T=load(signed/'layout.json')
        assert T['minimum_source_momentum_degree']==T['maximum_source_momentum_degree']==degree
        for v in T['leading_source_anchor_cases']:
            n=v['name']; names.append(n)
            s=signed/v['signed_coo']
            assert sh(s)==v['signed_sha256']
            signed_digests[n]=v['signed_sha256']
            b=ref/(n+'.basis.bin')
            d=load(b.with_suffix('.json'))
            assert d['basis_sha256']==sh(b) and d['nonzero_original_residuals']==0
            m=v['columns']
            x=signed/(n+'-coordinates.bin')
            assert sh(x)==v['source_coordinates_sha256']
            q=ordered_keys[start:start+m]
            assert len(q)==m and np.array_equal(q[:,:2],np.fromfile(x,dtype='<u4').reshape(-1,2))
            assert np.all(q[:,2]==int(v['scalar']))
            start+=m
            a=factors/n
            ledger=a/'factors.sha256'
            for line in ledger.read_text().splitlines():
                z,name=line.split(maxsplit=1)
                assert sh(a/Path(name).name)==z
            factor_digests[n]=sh(ledger)
            roots.append(Root(P,s,b,a,out/n,gpu_arithmetic=True))
    assert names==['H23','scale24','H21','scale22'] and start==len(ordered_keys)==R['source_coordinates']
    A=PivotOperator(cache,normalization,sh(keys),E,roots,d4_root/'dense-kernel',out/'inverse')
    workers={}
    wave_digests={}
    assert not wavefront or resident is not None
    if resident is not None:
        assert resident_names and len(resident_names)==len(set(resident_names))
        assert all(n in names for n in resident_names)
        torch.cuda.empty_cache()
        for n,v in zip(names,roots,strict=True):
            if n in resident_names:
                plan=None
                if wavefront:
                    a=factors/n
                    for line in (a/'wavefront.sha256').read_text().splitlines():
                        z,rel=line.split(maxsplit=1)
                        assert sh(a/Path(rel).name)==z
                    plan=a/'wavefront.bin'
                    wave_digests[n]=sh(plan)
                workers[n]=ResidentCompact(resident,v.factor,v.sk['rank_lower_bound'],plan,v.sk['seed'])
    rng=np.cumsum([k,*[len(v.ids) for v in roots]])
    pos=np.cumsum([h,*[v.n for v in roots]])
    coeff=y['coefficients'].astype(np.int64)
    init=[y['weighted_source'][a:b].astype(np.int64) for a,b in zip(pos[:-1],pos[1:],strict=True)]
    assert coeff.shape==(rng[-1],2) and len(y['weighted_source'])==pos[-1]
    assert np.array_equal(E@coeff[:k]%P,y['weighted_source'][:h])
    assert all(np.array_equal(x[v.ids],coeff[a:b])
        for x,v,a,b in zip(init,roots,rng[:-1],rng[1:],strict=True))
    free=np.ones(len(coeff),dtype=bool)
    free[A.ids]=False
    assert not np.any(coeff[free])
    config=dict(prime=P,gaussian_start_sha256=receipt,source_coordinates_sha256=sh(keys),
        common_pivots_sha256=sh(normalization),exact_operator_sha256=A.checked_cache_sha,
        earlier_basis_sha256=sh(f),signed_root_sha256=signed_digests,factor_ledgers_sha256=factor_digests,
        deterministic_basis_order=names,verified_all_signed_root_rows=sum(v.m for v in roots),
        verified_literal_pivot_rows=len(A.rhs),full_literal_layout_claim=False,characteristic_zero_claim=False)
    timings=[]
    resume_batch=1

    def mark(j):
        q=out/'prime-power-status.tmp'
        put(q,dict(**config,digits_verified=j,modulus_bits=(P**j).bit_length(),digits=timings,
                   gpu_resident_compact_roots=list(workers),gpu_wavefront_sha256=wave_digests,
                   resume_replay_digits_per_batch=resume_batch))
        q.replace(out/'prime-power-status.json')

    def save(j,c,x,elapsed,measured):
        f=out/f'digit-{j:04d}.npy'
        q=f.with_suffix('.tmp')
        with q.open('wb') as w:
            z=np.vstack((c,*x))
            assert z.min()>=0 and z.max()<P
            np.save(w,z.astype('<u2'))
        q.replace(f)
        timings.append(dict(digit=j,wall_seconds=elapsed,sha256=sh(f),**measured))
        mark(j)
        print('verified quartic prime-power digit',j,'elapsed',round(elapsed,3),flush=True)

    def divide(U,label):
        assert not np.any(U%P), f'{label} fails after modular correction'
        return U//P

    def full(c,x):
        return np.vstack((E@c,*x))

    def advance(r,b,c,x):
        r=[divide(a-v.exact(z),n) for v,a,z,n in zip(roots,r,x,names,strict=True)]
        b=divide(b-A.exact(full(c,x)),'literal pivot')
        return r,b

    r=[np.zeros((v.m,2),dtype=np.int64) for v in roots]
    b=A.rhs.copy()
    begin=1
    if resume_from is None:
        r,b=advance(r,b,coeff[:k],init)
        save(1,coeff[:k],init,0.0,{})
    else:
        old=load(resume_from/'prime-power-status.json')
        assert all(old[key]==value for key,value in config.items())
        begin=old['digits_verified']
        assert 1<=begin<digits
        assert [a['digit'] for a in old['digits']]==list(range(1,begin+1))
        cuts=np.cumsum([k,*[v.n for v in roots]])
        exact_cap=max(int(np.abs(E).max())*k,*[v.conservative_signed_l1 for v in roots])
        resume_batch=max(j for j in range(1,5) if exact_cap*P**j<2**62)
        for j0 in range(0,begin,resume_batch):
            chunk=old['digits'][j0:j0+resume_batch]
            packed=np.zeros((cuts[-1],2),dtype=np.int64)
            for place,entry in enumerate(chunk):
                j=entry['digit']
                f=resume_from/f'digit-{j:04d}.npy'
                assert sh(f)==entry['sha256']
                U=np.load(f).astype(np.int64)
                assert U.shape==(cuts[-1],2) and U.min()>=0 and U.max()<P
                c=U[:k]; x=[U[a:b] for a,b in zip(cuts[:-1],cuts[1:],strict=True)]
                if j==1:
                    assert np.array_equal(c,coeff[:k])
                    assert all(np.array_equal(a,b) for a,b in zip(x,init,strict=True))
                assert not np.any(np.vstack((c,*[z[v.ids] for v,z in zip(roots,x,strict=True)]))[free])
                packed+=P**place*U
                os.link(f,out/f.name)
                timings.append(entry)
            c=packed[:k];x=[packed[a:b] for a,b in zip(cuts[:-1],cuts[1:],strict=True)]
            Q=P**len(chunk)
            rt=[a-v.exact(u,max_modulus=Q) for v,a,u in zip(roots,r,x,strict=True)]
            bt=b-A.exact(full(c,x))
            assert all(not np.any(z%Q) for z in rt) and not np.any(bt%Q)
            r=[z//Q for z in rt];b=bt//Q
        mark(begin)
        print('resumed after independent signed and literal pivot replay of',begin,
              'digits, batch size',resume_batch,flush=True)
    for j in range(begin+1,digits+1):
        t=time.monotonic()
        u=[];particular_times={}
        for v,x,n in zip(roots,r,names,strict=True):
            s=time.monotonic()
            u.append(v.particular(factors/'replay',x,
                   compact_solver=None if wavefront else workers.get(n),
                   full_solver=workers.get(n) if wavefront else None))
            particular_times[n]=time.monotonic()-s
        s=time.monotonic()
        c=np.zeros_like(coeff)
        c[A.ids]=A.solve(b-A.exact(full(c[:k],u)))
        x=[(z+v.times(c[a:b]))%P
            for v,z,a,b in zip(roots,u,rng[:-1],rng[1:],strict=True)]
        assert all(np.array_equal(z[v.ids],c[a:b]) for v,z,a,b in zip(roots,x,rng[:-1],rng[1:],strict=True))
        w=time.monotonic()
        r,b=advance(r,b,c[:k],x)
        end=time.monotonic()
        save(j,c[:k],x,end-t,dict(nonhomogeneous_root_replay_wall_seconds=particular_times,
            literal_solve_and_basis_correction_wall_seconds=w-s,
            residual_replay_wall_seconds=end-w))
        if (out/'stop-after-digit').exists():
            print('checkpoint requested after verified digit',j,flush=True)
            break
    for worker in workers.values():
        worker.close()


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for key in ('anchor','d3_signed','d3_root','d4_signed','d4_root','normalization',
                'gaussian','cache','factors','keys','out'):
        a.add_argument(key,type=Path)
    a.add_argument('--digits',type=int,default=8)
    a.add_argument('--resume-from',type=Path)
    a.add_argument('--resident',type=Path)
    a.add_argument('--resident-names',nargs='*',default=())
    a.add_argument('--wavefront',action='store_true')
    lift(**vars(a.parse_args()))
