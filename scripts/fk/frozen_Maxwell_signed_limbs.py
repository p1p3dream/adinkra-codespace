"""Small portable exact integer arrays without pickled object data."""

import numpy as np


def encode_signed(values,shape=None):
    v=list(values)
    s=1+max((abs(x).bit_length() for x in v),default=0)
    if s<=63:
        a=np.array(v,dtype=np.int64)
        return {'values':a if shape is None else a.reshape(shape)}
    w=(s+31)//32
    a=np.zeros((len(v),w),dtype=np.uint32)
    mask=(1<<32)-1
    for j,x in enumerate(v):
        for i in range(w):
            a[j,i]=(x>>(32*i))&mask
    if shape is not None:
        a=a.reshape((*shape,w))
    return {'signed_limbs':a}


def decode_signed(obj):
    if 'values' in obj:
        return obj['values']
    v=obj['signed_limbs']
    width=v.shape[-1]
    q=1<<(32*width)
    out=[]
    for row in v.reshape(-1,width):
        i=sum(int(x)<<(32*j) for j,x in enumerate(row))
        out.append(i-q if int(row[-1])>>31 else i)
    return np.array(out,dtype=object).reshape(v.shape[:-1])


def reduce_signed(obj,p):
    if 'values' in obj:
        return obj['values']%p
    x=obj['signed_limbs']
    q=np.zeros(x.shape[:-1],dtype=np.int64)
    for j in range(x.shape[-1]-1,-1,-1):
        q=(q*(2**32%p)+x[...,j])%p
    return (q-(x[...,-1]>>31)*pow(2,32*x.shape[-1],p))%p


def write_signed_block(target, source):
    """Place an existing machine-word or limb block without object conversion."""
    if 'values' in source:
        a=source['values']
        assert a.dtype==np.int64
        if target.ndim==a.ndim:
            target[:]=a
            return
        assert target.shape[:-1]==a.shape and target.shape[-1]>=2
        target[...,0]=a
        target[...,1]=a>>32
        for j in range(2,target.shape[-1]):
            target[...,j]=a>>63
    else:
        a=source['signed_limbs']
        assert a.dtype==np.uint32 and a.shape[:-1]==target.shape[:-1]
        n=a.shape[-1]
        assert 0<n<=target.shape[-1]
        target[...,:n]=a
        for j in range(n,target.shape[-1]):
            target[...,j]=-(a[...,-1]>>31)
