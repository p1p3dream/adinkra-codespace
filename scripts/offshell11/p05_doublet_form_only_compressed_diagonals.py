"""Evaluate the already sealed common Gram on each rank-68 diagonal image."""
from hashlib import sha256
import json

from p05_doublet_form_only_common_gram import bind
from p05_doublet_gauge_spin32 import ROOT, s
from p05_six_silent_one_form_exact import dm


def main():
    root=ROOT/'docs/11d-offshell-work/P05'
    saved=root/'p05_doublet_form_only_common_gram_full-20261202.json'
    sha=sha256(saved.read_bytes()).hexdigest()
    assert sha=='b17873923b2b943be41cd80e21b5a87205ada4004582ce7eb680699720a53dcc'
    data=json.loads(saved.read_bytes())
    assert data['mode']=='full' and data['tuple_space_dim']==278
    witness=data['result']['witness']
    assert witness['kind']=='common_Gram' and witness['matrix_shape']==[278,278]
    G=dm(s.SparseMatrix(278,278,{(i,j):s.sympify(c) for i,j,c in witness['entries']}))
    V,T,_=bind()
    charges=[]
    for i,v in enumerate(V):
        m=dm(v)
        r,pc=m.rref(method='GJ')
        size=len(pc); assert size==68
        U=m.extract(range(278),pc)
        W=r.extract(range(size),range(80))
        assert (U*W-m).is_zero_matrix
        target=dm(T[i,i])
        Tc=target.extract(pc,pc)
        lhs=dm(U.to_Matrix().conjugate().T)*G*U
        assert (lhs-Tc).is_zero_matrix
        assert (dm(W.to_Matrix().conjugate().T)*Tc*W-target).is_zero_matrix
        charges.append(dict(charge=i,image_rank=size,image_basis_old_columns=list(pc),
           exact_compressed_cells=size*size,compressed_residual_nonzero_count=0,
           target_descends_through_image_coordinates=True))
    print(json.dumps(dict(schema='p05-six-metric-only-compressed-diagonals-v1',
        common_witness_sha256=sha,tuple_space_dim=278,charges=charges,
        exact_compressed_scalar_cells=sum(d['exact_compressed_cells'] for d in charges),
        scope='saved common Gram, eight diagonal image evaluations only; no new solve'),indent=2))


if __name__=='__main__':main()
