#!/usr/bin/env python3
"""CUDA tensor replay of all literal upper/first-lower Maxwell matter rows."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import time

import numpy as np
import torch

TRI=np.array(tuple(combinations(range(32),3)),dtype=np.int64)
PAIR=np.array(tuple(combinations(range(32),2)),dtype=np.int64)
A=165
D=32
N=320
F=71


def sh(f):
    return sha256(f.read_bytes()).hexdigest()


class Device:
    def __init__(self,P,i,wide=False):
        assert i*i%P==P-1
        if wide:
            assert 5<=P<2**21 and 6*(P//2)**3<2**63
        self.wide=wide
        self.scalar_dtype=torch.float64 if wide else torch.float16
        self.word_dtype=torch.int64 if wide else torch.int32
        self.dot_limit=2**53 if wide else 2**24
        self.p=P; self.i=i; self.m=P//2
        self.max_dot_bound=0
        self.events={}
        torch.backends.cuda.matmul.allow_tf32=False
        torch.backends.cuda.matmul.allow_fp16_reduced_precision_reduction=False
        torch.backends.cuda.matmul.allow_bf16_reduced_precision_reduction=False
        torch.set_float32_matmul_precision('highest')

    def mark(self,name):
        torch.cuda.synchronize()
        self.events[name]=time.monotonic()
        print(name,self.events[name],flush=True)

    def center(self,a):
        return torch.remainder(a+self.m,self.p)-self.m

    def data(self,a):
        v=np.asarray(a)
        return torch.from_numpy(v.copy()).cuda()

    def g(self,a,div=1):
        z=self.data(a)
        z=z[...,0].to(torch.int64)+self.i*z[...,1].to(torch.int64)
        if self.wide:
            z=self.center(z)
        z=z*pow(div,-1,self.p)
        return self.center(z)

    def scalar(self,a):
        return a.to(self.scalar_dtype)

    def dot(self,a,b,bound,batch=False):
        self.max_dot_bound=max(self.max_dot_bound,bound)
        assert bound+(self.m if self.wide else 0)<self.dot_limit,(bound,a.shape,b.shape)
        f=torch.bmm if batch else torch.mm
        if self.wide:
            return f(a.double(),b.double())
        try:
            return f(a.half(),b.half(),out_dtype=torch.float32)
        except TypeError:
            return f(a.float(),b.float())

    def wedge(self,S,k):
        ix=self.data(TRI if k==3 else PAIR)
        rs=[]
        for j in range(0,len(ix),384):
            y=ix[j:j+384]
            at=lambda a,b:S[y[None,:,a],ix[:,None,b]]
            a0,a1=at(0,0),at(0,1)
            b0,b1=at(1,0),at(1,1)
            z=a0*b1-a1*b0
            if k==3:
                a2,b2=at(0,2),at(1,2)
                c0,c1,c2=at(2,0),at(2,1),at(2,2)
                z=z*c2 + a2*(b0*c1-b1*c0) - b2*(a0*c1-a1*c0)
            rs.append(self.scalar(self.center(z)))
        return torch.cat(rs,dim=1)

    def matrix(self,root,st,bank):
        inv=self.g(st['S_inv'],int(st['div']))
        H=self.g(st['H']).T.contiguous()
        W=self.wedge(inv,3)
        self.mark('Cartan_wedge3')
        c=np.memmap(bank/'cube-raw.i16',dtype='<i2',mode='r',shape=(A,N,len(TRI)))
        b=np.fromfile(bank/'linear-raw.i32',dtype='<i4').reshape(A,N,D,2)
        s=np.fromfile(bank/'scale-raw.i32',dtype='<i4').reshape(A,len(PAIR)+1,2)
        L=self.g(b,2)
        K=self.g(s,2)
        z=self.g(s[:,-1],4)
        L=self.center(self.dot(L.view(A*N,D),inv.T,D*self.m**2)).view(A,N,D)
        L=self.center(self.dot(H.expand(A,-1,-1),L,N*self.m**2,batch=True))
        U=self.center(self.dot(K[:,:-1],self.wedge(inv,2),len(PAIR)*self.m**2))
        total=N*len(TRI)+N*D+len(PAIR)+1
        packed=torch.empty((A,total),device='cuda',dtype=self.scalar_dtype)
        packed[:,N*len(TRI):N*len(TRI)+N*D]=L.flatten(1)
        packed[:,N*len(TRI)+N*D:-1]=U
        packed[:,-1]=z
        for j in range(0,A,11):
            t=self.scalar(self.center(self.data(c[j:j+11]).int()).reshape(-1,len(TRI)))
            wb=len(TRI)*self.m**2 if self.wide else int(t.float().abs().sum(dim=1).max().item())*self.m
            if wb+(self.m if self.wide else 0)<self.dot_limit:
                y=self.center(self.dot(t,W,wb))
            else:
                assert not self.wide
                y=torch.zeros((len(t),len(TRI)),device='cuda',dtype=torch.float32)
                for k in range(0,len(TRI),512):
                    tc=t[:,k:k+512].contiguous()
                    w=W[k:k+512].contiguous()
                    z=self.dot(tc,w,512*self.m**2)
                    y=self.center(y+ self.center(z))
            y=y.reshape(-1,N,len(TRI))
            y=self.center(self.dot(H.expand(len(y),-1,-1),y,N*self.m**2,batch=True))
            packed[j:j+len(y),:N*len(TRI)]=y.flatten(1)
        self.mark('literal_A3_Cartan_operator')
        return packed,inv

    def route(self,st,C):
        X=self.center(self.data(st['X'])).half()
        routes=st['routes']
        off=st['offsets']
        t=512
        groups=[]
        words=[]
        for w,(a,b) in enumerate(zip(off[:-1],off[1:])):
            for k in range(a,b,t):
                block=routes[k:min(k+t,b)]
                groups.append(np.pad(block,((0,t-len(block)),(0,0))))
                words.append(w)
        R=self.data(np.stack(groups))
        ow=self.data(np.array(words,dtype=np.int64))
        out=torch.zeros((len(off)-1,A,F),device='cuda',dtype=torch.int32)
        for a in range(0,len(groups),32):
            r=R[a:a+32]
            q=r[...,0].reshape(-1)
            v=C[:,q].reshape(A,-1,t).permute(1,0,2).contiguous()
            z=X[r[...,1]]
            factor=self.center(r[...,2]+self.i*r[...,3]).int()
            w=self.center(z.int()*factor[...,None]).half()
            b=self.center(self.dot(v,w,t*self.m**2,batch=True))
            out.index_add_(0,ow[a:a+32],b.int())
        self.mark('A3_exterior_32_and_30')
        return self.center(out)

    def primitive(self,root,st,bank,inv):
        # Aggregate raw derivatives per output word, then apply the literal
        # 5280 -> 10560 derived equation bank once by CSR SpMM.
        B=self.g(st['B'])
        lookup={tuple(t):j+1 for j,t in enumerate(PAIR.tolist())}
        mask=(1<<32)-1
        idx=np.zeros((D,D),dtype=np.int64)
        sg=np.zeros((D,D),dtype=np.int32)
        for s in range(D):
            for u in range(D):
                if s!=u:
                    idx[s,u]=lookup[tuple(sorted((s,u)))]
                    sg[s,u]=(-1)**(u-int(s<u))
        J=self.data(idx)
        Z=self.data(sg)
        sign=self.data(np.array([(-1)**k for k in range(D)],dtype=np.int32))
        raw=bank[J]*Z[...,None,None]+(B.T*sign[:,None])[...,None,None]*bank[0]
        raw=self.center(raw)
        Y=self.dot(inv.T.expand(D,-1,-1),raw.reshape(D,D,A*F),D*self.m**2,batch=True)
        Y=self.center(Y.reshape(D,D,A,F).permute(2,1,0,3).reshape(A*D,D*F)).contiguous()
        Q=np.load(root/'raw-DA3-primitive-curl.npz')
        input_id=np.repeat(np.arange(A*D),np.diff(Q['offsets'].astype(np.int64)))
        r=Q['rows'].astype(np.int64)
        order=np.argsort(r,kind='stable')
        input_id=input_id[order]
        coef=((Q['real'][order].astype(np.int64)+self.i*Q['imag'][order])%self.p)
        coef=(coef+self.m)%self.p-self.m
        cnt=np.bincount(r,minlength=10560)
        bound=int(cnt.max())*self.m**2
        self.max_dot_bound=max(self.max_dot_bound,bound)
        assert bound<2**24
        offsets=np.r_[0,np.cumsum(cnt,dtype=np.int64)]
        C=torch.sparse_csr_tensor(self.data(offsets),self.data(input_id),
            self.data(coef.astype(np.float32)),size=(10560,A*D),device='cuda')
        d=self.center(torch.sparse.mm(C,Y.float())).reshape(10560,D,F)
        self.mark('literal_degree31_descendant')
        return d,Y


def old_witness(a,i,p):
    # Independent normalized prediction: -26880 times I_p of the highest
    # four-form. At this anchor that contraction is -2 v1+ ^ v2+ ^ v3+.
    form=tuple(combinations(range(11),3))
    ref=np.zeros(A,dtype=np.int64)
    for b in range(8):
        t=tuple(1+2*j+((b>>j)&1) for j in range(3))
        ref[form.index(t)]=(53760*pow(-i,b.bit_count(),p))%p
    assert np.array_equal((18*a[0,:,1]+a[0,:,2])%p,ref)
    return int(np.count_nonzero(ref))


def run(q):
    d=Device(q.prime,q.i)
    d.mark('initial')
    x=np.load(q.stage/'stage.npz')
    C,I=d.matrix(q.stage,x,q.literal_bank)
    A3=d.route(x,C)
    del C
    match=old_witness(A3[:1].cpu().numpy(),q.i,q.prime)
    Y,raw=d.primitive(q.stage,x,A3,I)
    a=A3.to(torch.int16).cpu().numpy()
    shape=Y.shape
    keep=torch.nonzero(torch.any(Y.reshape(-1,F)!=0,dim=1)).flatten()
    z=Y.reshape(-1,F)[keep].to(torch.int16).cpu().numpy()
    j=keep.cpu().numpy()
    q.out.mkdir(parents=True,exist_ok=True)
    m=q.out/'degree31-residues.npz'
    more={}
    if q.Euler is not None:
        V=np.load(q.Euler)
        mx=d.g(V['Maxwell'])
        rp=d.g(V['Rarita'])
        X=d.center(d.dot(mx,A3.permute(1,0,2).reshape(A,-1),A*d.m**2))
        X=X.reshape(A,-1,F).permute(1,0,2).reshape(-1,F)
        rb=int(rp.abs().sum(dim=1).max().item())*d.m
        R=d.center(d.dot(rp,raw,rb)) if rb<2**24 else None
        if R is None:
            R=torch.zeros((len(rp),D*F),device='cuda',dtype=torch.float32)
            for k in range(0,A*D,512):
                R=d.center(R+d.center(d.dot(rp[:,k:k+512],raw[k:k+512],512*d.m**2)))
        R=R.reshape(-1,F)
        assert not torch.any(X[:A])
        for name,Y in (('Maxwell_Euler',X[A:]),('Rarita_Euler',R)):
            take=torch.nonzero(torch.any(Y!=0,dim=1)).flatten()
            more[name+'_indices']=take.cpu().numpy()
            more[name+'_values']=Y[take].to(torch.int16).cpu().numpy()
        d.mark('ordinary_Euler_upper_bands')
    np.savez_compressed(m,indices=j,values=z,A3_top=a[0],full_shape=shape,**more)
    elapsed={k:float(v-d.events['initial']) for k,v in d.events.items()}
    (q.out/'device.json').write_text(json.dumps(dict(
        schema='11d-frozen-Maxwell-degree31-CUDA-v1',
        input_stage_sha256=sh(q.stage/'manifest.json'),hardware=torch.cuda.get_device_name(),
        Euler_bank_sha256=None if q.Euler is None else sh(q.Euler),
        prime=q.prime,i_residue=q.i,computed_source_columns=F,full_shape=list(shape),
        independent_old_witness_top_components=match,arithmetic_integer_bound=d.max_dot_bound,
        timing_seconds_from_start=elapsed,literal_nonzero_rows=len(z),residues_sha256=sh(m),
        ),indent=2,sort_keys=True)+'\n')
    print('descendant nonzero rows',len(z),flush=True)


def main():
    par=argparse.ArgumentParser(description=__doc__)
    for key in ('stage','literal_bank','out'):
        par.add_argument(key,type=Path)
    par.add_argument('--prime',type=int,default=257)
    par.add_argument('--i',type=int,default=16)
    par.add_argument('--capacity',type=Path)
    par.add_argument('--Euler',type=Path)
    q=par.parse_args()
    if q.capacity is None:
        run(q)
        return
    root=q.out
    bounds=json.loads(q.capacity.read_text())
    for p in bounds['primes']:
        i=next(i for i in range(1,(p+1)//2) if i*i%p==p-1)
        for k,sign in ((i,'plus'),(p-i,'minus')):
            cur=root/(str(p)+'-'+sign)
            print('field',p,sign,flush=True)
            q.out,q.prime,q.i=cur,p,k
            run(q)


if __name__=='__main__':
    main()
