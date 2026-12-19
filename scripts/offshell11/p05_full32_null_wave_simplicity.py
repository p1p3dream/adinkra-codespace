"""Certify simplicity of the ordinary physical null wave, without forming word matrices."""
from itertools import combinations_with_replacement
from pathlib import Path
from hashlib import sha256
import json
import numpy as np
import sympy as sp
from scipy.sparse import csr_matrix, eye
P=Path(__file__).resolve().parents[2]/"results/physical_null_susy_closure_v1"
def run():
    raw=(P/'device_report.json.bin').read_bytes();h=sha256(raw).hexdigest()
    manifest=json.loads((P/'report.json').read_bytes())
    assert any(x["path"].endswith("/device_report.json.bin") and x["sha256"]==h for x in manifest["artifacts"])
    assert raw[:8]==b"NULLSUS1";a=np.frombuffer(raw,offset=8,dtype='<i4').astype(np.int64)
    n=32*128**2
    assert a.size==2*n+1024
    b=[csr_matrix(q) for q in a[:n].reshape(32,128,128)]
    f=[csr_matrix(q) for q in a[n:2*n].reshape(32,128,128)]
    g=a[2*n:].reshape(32,32);assert np.array_equal(g,g.T)
    # Each product sum has at most 256 terms of size <= 12. No integer overflow.
    assert np.abs(a[:n]).max()<=2 and np.abs(a[n:2*n]).max()<=6
    I=eye(128,dtype=np.int64,format='csr')
    for i,j in combinations_with_replacement(range(32),2):
        for l,r in ((b,f),(f,b)):
            assert (l[i]@r[j]+l[j]@r[i]-12*int(g[i,j])*I).nnz==0
    G=sp.Matrix(g);idx=list(G.rref()[1]);assert len(idx)==16
    det=G.extract(idx,idx).det();assert det!=0
    Z=csr_matrix((128,128),dtype=np.int64)
    for v in G.nullspace():
        den=sp.ilcm(*[q.q for q in v])
        for mats in (b,f):
            assert sum((int(c*den)*m for c,m in zip(v,mats) if c),Z).nnz==0
    return dict(binary_sha256=h,exact_gram_rank=16,principal_rows=idx,principal_determinant=int(det),
                annihilating_radical_dimension=16,verified_unordered_pairs=528,
                exact_cells=2*528*128**2,physical_wave_dimension=256,
                simple_complex_Cl16_module_dimension=2**8,clifford_copies=1,
                scope="Ordinary 11D physical waves at the archived nonzero null momentum; not pre-Euler or a new auxiliary completion.")
if __name__=='__main__':print(json.dumps(run(),indent=2))
