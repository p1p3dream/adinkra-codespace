"""Persistent, exact CUDA transform of the literal strict curvature banks."""

from ctypes import CDLL, POINTER, byref, c_float, c_int, c_uint32, c_uint64, c_void_p
from hashlib import sha256
from itertools import permutations
from pathlib import Path
import struct

import numpy as np


class ExteriorCUDA:
    def __init__(self, library, h, sd, triples, p):
        assert h.shape == (320, 320) and sd.shape == (32, 32)
        assert triples.shape == (4960, 3) and 2 < p <= 65536
        ht=np.ascontiguousarray(h.T,dtype=np.float32)
        s=np.ascontiguousarray(sd,dtype=np.float32)
        # The pedantic GEMMs sum nonnegative integer products. The final
        # bound also caps every possible reassociation and all partial sums.
        for A in (ht,s):
            assert A.min()>=0 and A.max()<p and np.all(A==np.floor(A))
            assert int(np.sum(A,axis=1,dtype=np.float64).max())*(p-1)<2**24
        ex=np.zeros((32,32,32),dtype=np.int32)
        entries=tuple(triples.T)
        ids=np.arange(1,4961,dtype=np.int32)
        for indexes in permutations(range(3)):
            parity=sum(a>b for i,a in enumerate(indexes) for b in indexes[i+1:])%2
            ex[tuple(entries[i] for i in indexes)]=(-1 if parity else 1)*ids
        assert np.count_nonzero(ex)==6*len(ids)
        offsets=np.ascontiguousarray(np.ravel_multi_index(entries,ex.shape),dtype=np.int32)
        assert np.array_equal(ex.ravel()[offsets],ids)
        self.lib=CDLL(str(Path(library).resolve()))
        self.lib.fk_strict_create.argtypes=[POINTER(c_void_p),c_int,*([c_void_p]*4)]
        self.lib.fk_strict_create.restype=c_int
        self.lib.fk_strict_apply.argtypes=[c_void_p,c_void_p,c_void_p,POINTER(c_float)]
        self.lib.fk_strict_apply.restype=c_int
        self.lib.fk_strict_destroy.argtypes=[c_void_p]
        self.lib.fk_strict_destroy.restype=None
        self.lib.fk_strict_load_plan.argtypes=[c_void_p,c_int,c_int,c_int,*([c_void_p]*5)]
        self.lib.fk_strict_load_plan.restype=c_int
        self.lib.fk_strict_form.argtypes=[c_void_p,c_int,c_int,c_void_p,c_void_p,POINTER(c_float)]
        self.lib.fk_strict_form.restype=c_int
        self.handle=c_void_p()
        if self.lib.fk_strict_create(byref(self.handle),p,
                                     *(x.ctypes.data for x in (ht,s,ex,offsets))):
            raise RuntimeError("CUDA exterior initialization failed")
        self.p=p
        self.triples=triples
        self.device_ms=0.0
        self.pullback_ms=0.0
        self.banks=0

    def load_plan(self, path, cl, br, mom, imag):
        raw=path.read_bytes()
        assert raw[:8]==b"FKSTRA31"
        n,=struct.unpack_from("<i",raw,8)
        vals=np.frombuffer(raw,dtype="<i4",offset=12).reshape(n,7)
        vals=vals[np.argsort(vals[:,0],kind="stable")]
        forms,count=np.unique(vals[:,0],return_counts=True)
        assert len(forms)==165 and all(int(f).bit_count()==3 and f<2048 for f in forms)
        off=np.r_[0,np.cumsum(count)]
        self.forms={int(f):(int(lo),int(num)) for f,lo,num in zip(forms,off,count)}
        rec=np.ascontiguousarray(vals[:,1:],dtype=np.int32)
        kind=rec[:,0]
        assert np.isin(kind,[0,1,2]).all()
        assert np.all((rec[kind!=2,3]>=0)&(rec[kind!=2,3]<11))
        assert np.all((rec[kind==1,4]>=0)&(rec[kind==1,4]<11))
        assert np.all(rec[kind==2,3:5]==11) and np.all(rec[kind==0,4]==11)
        assert np.all((rec[:,1:3]>=0)&(rec[:,1:3]<2048))
        # A raw row fixes the spin label s. A cubic record can then
        # contribute at most 32 times to a cubic bin and 96 to a linear
        # bin. The literal linear and scalar records contribute once.
        # This bounds each partial atomic sum and the two-term typed fold.
        cost=np.abs(rec[:,5].astype(np.int64))*np.where(kind==0,96,1)
        assert 2*int(np.add.reduceat(cost,off[:-1]).max())*(self.p-1)<2**31
        p=self.p
        moment=np.ascontiguousarray(mom*imag*pow(2,-1,p)%p,dtype=np.int32)
        bracket=np.ascontiguousarray(br,dtype=np.int32)
        assert bracket.shape==(32,32) and np.all((bracket>=0)&(bracket<p)) and moment.shape==(11,)
        G=cl["gamma_columns"]
        charge=[(j,-s) for j,s in cl["C_inverse_columns"]]
        masks=np.unique(rec[:,1:3])
        gam=np.empty((len(masks),32),dtype=np.int32)
        for i,q in enumerate(masks.tolist()):
            for j,(a,s) in enumerate(charge):
                for v in range(10,-1,-1):
                    if q&(1<<v):
                        a,c=G[v][a]
                        s*=c*(-1 if v==0 else 1)
                assert 0<=a<32 and abs(s)==1
                gam[i,j]=s*(a+1)
        rec[:,1:3]=np.searchsorted(masks,rec[:,1:3])
        typed=[]
        for v in range(1,11):
            for s in range(32):
                j,e=G[v][s]
                k,g=G[0][j]
                a,x=charge[s]
                b,y=charge[k]
                typed.append((x*(32*v+a+1),-e*g*y*(b+1)))
        typed=np.asarray(typed,dtype=np.int32)
        scale=11*imag*pow(2,-1,p)%p
        if self.lib.fk_strict_load_plan(self.handle,n,len(masks),scale,
                                       *(x.ctypes.data for x in (rec,gam,typed,bracket,moment))):
            raise RuntimeError("CUDA literal form plan initialization failed")

    def form(self,f):
        begin,n=self.forms[f]
        out=np.empty((320,4992),dtype=np.uint16)
        scalar=np.empty((32,32),dtype=np.uint16)
        ms=c_float()
        if self.lib.fk_strict_form(self.handle,begin,n,out.ctypes.data,scalar.ctypes.data,byref(ms)):
            raise RuntimeError("CUDA literal form bank failed")
        assert out.max()<self.p and scalar.max()<self.p
        self.device_ms+=ms.value
        self.banks+=1
        return out,scalar

    def load_pullback(self,half,columns,requests,nrows):
        assert self.handle and self.p in (257,509)
        self.lib.fk_strict_load_pullback.argtypes=[c_void_p,*([c_int]*4),
                                                  c_uint64,c_uint64,*([c_void_p]*7)]
        self.lib.fk_strict_load_pullback.restype=c_int
        self.lib.fk_strict_form_pullback.argtypes=[c_void_p,*([c_int]*4),c_void_p,c_void_p,
                                                  POINTER(c_float),POINTER(c_float)]
        self.lib.fk_strict_form_pullback.restype=c_int
        self.lib.fk_strict_pulled_row.argtypes=[c_void_p,c_int,c_void_p,POINTER(c_uint32)]
        self.lib.fk_strict_pulled_row.restype=c_int
        assert half.shape==(32,32) and half.min()>=0 and half.max()<self.p
        assert np.array_equal(half,half.T) and np.max(np.count_nonzero(half,axis=1))==1
        assert np.count_nonzero(half)==16
        partner=half.argmax(axis=1).astype(np.int32)
        hb=np.ascontiguousarray(half[np.arange(32),partner],dtype=np.int32)
        self.offsets=np.r_[0,np.cumsum([len(ll) for r,k,ll,*_ in columns])]
        self.ncols=int(self.offsets[-1])
        self.nrows=nrows
        assert 0<self.ncols<2**31
        frame_mask=0
        scale_mask=0
        bands=[]
        for r,k,ll,*_ in columns:
            assert 0<=r<=32 and k in ("H","scale")
            x=np.asarray(ll,dtype=np.uint64)
            assert x.shape==(len(ll),2) and np.all(x[:,0]<2**32)
            if k=="H":
                assert np.all(x[:,1]<320)
                frame_mask|=1<<r
            else:
                assert not x[:,1].any()
                x[:,1]=320
                scale_mask|=1<<r
            bands.append((x[:,0]<<9)|x[:,1])
        all_keys=np.concatenate(bands)
        order=np.argsort(all_keys).astype(np.uint32)
        keys=all_keys[order]
        assert not np.any(keys[1:]==keys[:-1])
        words,offsets=np.unique((keys>>9).astype(np.uint32),return_index=True)
        offsets=np.r_[offsets,self.ncols].astype(np.uint32)
        coords=np.ascontiguousarray(np.column_stack((keys&511,order)),dtype=np.uint32)
        count=0
        req=[]
        self.requests={}
        for f,rr in requests.items():
            if not rr:
                continue
            assert f in self.forms and len(rr)<65536 and len(set((r,w) for r,w,z in rr))==len(rr)
            assert all(0<=r<nrows and 0<=w<2**32 and 0<z<self.p for r,w,z in rr)
            req.extend(rr)
            self.requests[f]=(count,len(rr))
            count+=len(rr)
        req=np.array(req,dtype=np.uint32).reshape(count,3)
        ops=np.full((4992,3),-1,dtype=np.int32)
        ops[:4960]=self.triples
        ops[4960:,0]=np.arange(32)
        stage=(words,offsets,coords,req,partner,hb,ops)
        self.pullback_layout_sha256=sha256(b"".join(x.tobytes() for x in stage)).hexdigest()
        self.pullback_nrequests=count
        self.pullback_workspace_bytes=self.ncols*nrows*8
        if self.lib.fk_strict_load_pullback(
            self.handle,nrows,self.ncols,len(words),count,frame_mask,scale_mask,
            *(x.ctypes.data for x in stage)):
            raise RuntimeError("CUDA sparse pullback initialization failed")
        self.row=np.empty((self.ncols,2),dtype=np.uint32)

    def pull_form(self,f,controls=False):
        start,n=self.forms[f]
        lo,k=self.requests[f]
        out=np.empty((320,4992),dtype=np.uint16) if controls else None
        scalar=np.empty((32,32),dtype=np.uint16) if controls else None
        b_ms,p_ms=c_float(),c_float()
        if self.lib.fk_strict_form_pullback(self.handle,start,n,lo,k,
            out.ctypes.data if controls else None,scalar.ctypes.data if controls else None,
            byref(b_ms),byref(p_ms)):
            raise RuntimeError("CUDA sparse pullback failed")
        self.banks+=1
        self.device_ms+=b_ms.value
        self.pullback_ms+=p_ms.value
        return out,scalar

    def pulled_rows(self):
        for r in range(self.nrows):
            n=c_uint32()
            if self.lib.fk_strict_pulled_row(self.handle,r,self.row.ctypes.data,byref(n)):
                raise RuntimeError("CUDA sparse pullback compaction failed")
            s=self.row[:n.value]
            assert not len(s) or (s[:,0].max()<self.ncols
                                  and s[:,1].min()>0 and s[:,1].max()<self.p)
            order=np.argsort(s[:,0])
            ix,v=s[order].T
            assert not np.any(ix[1:]==ix[:-1])
            limits=np.searchsorted(ix,self.offsets)
            assert limits[0]==0 and limits[-1]==n.value
            yield [dict(zip((ix[lo:hi].astype(np.int64)-offset).tolist(),v[lo:hi].tolist()))
                   for lo,hi,offset in zip(limits[:-1],limits[1:],self.offsets[:-1],strict=True)]

    def load_projection(self,columns):
        self.lib.fk_strict_start_projection.argtypes=[c_void_p,c_int]
        self.lib.fk_strict_start_projection.restype=c_int
        self.lib.fk_strict_projection_band.argtypes=[c_void_p,*([c_int]*4),c_void_p]
        self.lib.fk_strict_projection_band.restype=c_int
        self.lib.fk_strict_project.argtypes=[c_void_p,c_void_p,POINTER(c_float),
                                             POINTER(c_int),POINTER(c_float)]
        self.lib.fk_strict_project.restype=c_int
        self.projection_width=sum(x[4] for x in columns)
        self.projection_bytes=sum(2*len(x[2])*x[4] for x in columns)
        assert self.projection_bytes<4*2**30
        if self.lib.fk_strict_start_projection(self.handle,self.projection_width):
            raise RuntimeError("CUDA projection workspace failed")
        out=0
        for j,(_,_,labels,fields,n,*_) in enumerate(columns):
            f=fields[str(self.p)]
            if "dense" in f:
                bank=np.ascontiguousarray(f["dense"],dtype=np.uint16)
                assert bank.shape==(len(labels),n) and (not n or bank.max()<self.p)
            else:
                bank=np.zeros((len(labels),n),dtype=np.uint16)
                support=f["kernel_sparse_columns"]
                assert len(support)==n
                for k,c in enumerate(support):
                    if c:
                        data=np.asarray(c,dtype=np.int64)
                        ii=data[:,0]
                        assert ii.min()>=0 and ii.max()<len(labels) and len(np.unique(ii))==len(ii)
                        bank[ii,k]=data[:,1]%self.p
            if self.lib.fk_strict_projection_band(
                self.handle,int(self.offsets[j]),int(self.offsets[j+1]),n,out,bank.ctypes.data):
                raise RuntimeError("CUDA projection basis upload failed")
            out+=n
        assert out==self.projection_width

    def project(self):
        z=np.empty((self.nrows,self.projection_width),dtype=np.uint16)
        ms,r_ms=c_float(),c_float()
        rank=c_int()
        if self.lib.fk_strict_project(self.handle,z.ctypes.data,byref(ms),byref(rank),byref(r_ms)):
            raise RuntimeError("CUDA sparse projection failed")
        assert z.max()<self.p
        assert 0<=rank.value<=min(z.shape)
        return z,ms.value/1000,rank.value,r_ms.value/1000

    def __call__(self,C,L):
        assert self.handle and C.shape==(320,4960) and L.shape==(320,32)
        bank=np.empty((320,4992),dtype=np.float32)
        for src,cols in ((C,slice(4960)),(L,slice(4960,None))):
            assert np.issubdtype(src.dtype,np.integer) and src.min()>=0 and src.max()<self.p
            bank[:,cols]=src
        out=np.empty(bank.shape,dtype=np.uint16)
        ms=c_float()
        if self.lib.fk_strict_apply(self.handle,bank.ctypes.data,out.ctypes.data,byref(ms)):
            raise RuntimeError("CUDA exterior transform failed")
        assert out.max()<self.p
        self.device_ms+=ms.value
        self.banks+=1
        return out

    def close(self):
        if self.handle:
            self.lib.fk_strict_destroy(self.handle)
            self.handle=c_void_p()
