"""Exact spin-frame check of the theta-pair channel basis, not an image computation."""
from itertools import combinations
from pathlib import Path
from hashlib import sha256
import json
import numpy as np
import p05_full32_nonminimal_metric_five_radical_euler as frame

directory="h_spinor_1760_physical_join_v1"
file="device_report.json.basis.bin"
key=f"{directory}/{file}"
digest=sha256((frame.R/key).read_bytes()).hexdigest()
assert digest==frame.BINDS[key]
G=frame.load(directory,16392,(11,32,32),'i1',b'H1760MJ1',file).astype(np.int32)
C=frame.load(directory,16392+11264,(32,32),'i1',b'H1760MJ1',file).astype(np.int32)
assert np.array_equal(C.T@C,np.eye(32,dtype=int))
# A dense Frobenius Gram is unnecessary: each word has only 32 nonzero entries.
blocks={}
counts={}
for k in range(6):
    skew=sym=0
    for I in combinations(range(11),k):
        w=np.eye(32,dtype=np.int32)
        for i in I: w=w@G[i]
        b=C@w
        if np.array_equal(b,-b.T): skew+=1
        else:
            assert np.array_equal(b,b.T)
            sym+=1
        assert np.all(abs(b).sum(axis=1)==1)
        cols=tuple(np.argmax(abs(b),axis=1))
        blocks.setdefault(cols,[]).append(b[np.arange(32),list(cols)])
    counts[k]=[skew,sym]
assert counts=={0:[1,0],1:[0,11],2:[0,55],3:[165,0],4:[330,0],5:[0,462]}
for a in blocks:
    for b in blocks:
        if a!=b: assert all(i!=j for i,j in zip(a,b))
    m=np.stack(blocks[a])
    assert np.array_equal(m@m.T,32*np.eye(len(m),dtype=int))
print(json.dumps({"frame_sha256":digest,"skew_and_symmetric_counts_by_gamma_degree":counts,
    "pairwise_frobenius_gram":"32 times identity (integer basis check, not the Lorentz metric)",
    "skew_basis_dimension":496,"full_matrix_basis_dimension":1024,
    "scope":"Theta-pair tensor basis only, no B8 image rank or membership."},indent=2))
