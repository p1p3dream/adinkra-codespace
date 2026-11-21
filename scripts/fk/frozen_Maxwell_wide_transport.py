"""Fixed-width exact 128-bit transport wrapper with explicit signed bounds."""
import ctypes as C

import numpy as np

LIM=1<<126
MASK=(1<<64)-1


def as_word(a):
    a=int(a)
    return a&MASK,(a>>64)&MASK


def from_word(a):
    a,b=map(int,a)
    return a+(b<<64)


class Wide:
    def __init__(self,lib):
        self.f=C.CDLL(str(lib))
        P=C.c_void_p; S=C.c_size_t; I=C.c_uint64
        for name,args,rest in (
            ('fk_wide_step',[P,S,P,S,S,P,P,P,S],C.c_int),
            ('fk_wide_acc',[P,P,S,I,I],None),
            ('fk_wide_max',[P,S,P],None),
            ('fk_wide_primitive',[P,S,S,P],C.c_int),
        ):
            a=getattr(self.f,name);a.argtypes=args;a.restype=rest

    @staticmethod
    def pack(A):
        Z=np.empty(A.shape+(2,),dtype=np.uint64)
        if A.dtype==np.int64:
            Z[...,0]=A.astype(np.uint64)
            Z[...,1]=(A>>63).astype(np.uint64)
        else:
            for j,x in enumerate(A.flat):
                assert abs(int(x))<LIM
                Z.reshape(-1,2)[j]=as_word(x)
        return Z

    def absolute(self,A):
        B=np.zeros(2,dtype=np.uint64)
        self.f.fk_wide_max(A.ctypes.data,A.size//2,B.ctypes.data)
        return from_word(B)

    def apply(self,a,n,x,y,c,norm):
        bound=self.absolute(a)*norm
        if bound>=LIM:raise OverflowError(bound)
        assert len(x)==len(y)==len(c) and x.dtype==y.dtype==c.dtype==np.int32
        b=np.zeros((n,a.shape[1],2),dtype=np.uint64)
        ret=self.f.fk_wide_step(a.ctypes.data,len(a),b.ctypes.data,n,a.shape[1],
                               x.ctypes.data,y.ctypes.data,c.ctypes.data,len(x))
        assert ret==0
        return b,bound

    def accumulate(self,a,b,q,previous):
        assert a.shape==b.shape
        bound=previous+abs(q)*self.absolute(b)
        if bound>=LIM:raise OverflowError(bound)
        self.f.fk_wide_acc(a.ctypes.data,b.ctypes.data,a.size//2,*as_word(q))
        return bound

    def primitive(self,a):
        k=a.shape[1]
        ret=np.zeros((k,2),dtype=np.uint64)
        assert self.f.fk_wide_primitive(a.ctypes.data,len(a),k,ret.ctypes.data)==0
        return [str(from_word(x)) for x in ret]

    def array(self,A):
        if self.absolute(A)<2**63:
            return dict(values=A[...,0].copy().view(np.int64))
        return dict(signed_limbs=A.view(np.uint32).reshape(A.shape[:-1]+(4,)))
