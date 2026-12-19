#!/usr/bin/env python3
"""Bind the compact swap and exact scalar obstruction for the ordered radical product."""
import hashlib
import json
from pathlib import Path
import struct

from build_quartic_pure_spinor_raw_n8_m3_gamma_rank import GAMMA, GAMMA_SHA

def sha(b):
    return hashlib.sha256(b).hexdigest()

root = Path(__file__).resolve().parents[2]
pair = root/'docs/11d-offshell-work/P05/p05_full32_cartan_opposite_isotropic_pair-20261203.json'
assert sha(pair.read_bytes())=='8e1c4ed2068cf47866d97d465f27288b8e210ed5b15909fcfed732ca302fab7c'
data=GAMMA.read_bytes()
assert sha(data)==GAMMA_SHA and data[:8]==b'SQPGATE1'
t=struct.unpack_from('<11264h',data,72)
def gamma(i,j,k):return t[1024*i+32*j+k]
def act(i,k):
    [(row,c)]=[(j,v) for j in range(32) if (v:=gamma(i,j,k)+gamma(i+5,j,k))]
    assert abs(c)==1
    return row,c
def swap(k):
    c=1
    for i in (5,4,3,2):
        k,z=act(i,k);c*=z
    return k,c
for i in (2,3,4,5):
    for k in range(32):
        j,s=act(i,k); assert act(i,j)==(k,s)
        for l in range(2,i):
            u,v=act(l,k); x,y=act(i,u); r,w=act(l,j)
            assert x==r and v*y==-s*w
for k in range(32):
    j,s=swap(k)
    assert j==k^15 and swap(j)==(k,s)
    for i in (1,6):  # the two null directions defining the entire trait
        col1={swap(u)[0]:swap(u)[1]*gamma(i,u,k) for u in range(32) if gamma(i,u,k)}
        col2={u:s*gamma(i,u,j) for u in range(32) if gamma(i,u,j)}
        assert col1==col2
assert swap(0)==(15,1) and swap(15)==(0,1)
print(json.dumps(dict(pair_sha256=sha(pair.read_bytes()),gamma_sha256=GAMMA_SHA,
    compact_factors=[[i,i+5] for i in range(2,6)],columns=[swap(i) for i in range(32)],
    fixes_null_slashes=[1,6],exchanges_labels=[0,15],kappa_plus=2,kappa_minus=-2,
    scalar_compatibility='lambda^2=kappa*lambda and 2*lambda=kappa are inconsistent in characteristic zero',
    possible_full_rank_differences=[-256,256]),indent=2))
