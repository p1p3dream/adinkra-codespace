"""Invariant same-host detection of a forced star radical (no completion fit)."""
import json
from hashlib import sha256
from itertools import combinations

from p05_doublet_uncontracted_active_dual_invariant import bind_state
from p05_doublet_uncontracted_euler_first_bracket import adj,root
from p05_doublet_dirac_quadratic_odd_square import kernel,sparse_vec
from p05_doublet_gauge_spin32 import eye,s
from p05_six_silent_one_form_exact import dm


def stack(seq):
    return seq[0].hstack(*seq[1:])


def mdag(x):
    return dm(adj(x.to_Matrix()))


def candidate(A,slots,M):
    ids=[32*(i-1)+j for i in slots for j in range(32)]
    C=A.extract(range(224),ids)
    N=dm(kernel(C.to_Matrix()))
    L=mdag(N)*M
    rk=len(L.rref(method='GJ')[1])
    w=None
    if rk:
        (k,j),z=sorted(L.to_Matrix().todok().items())[0]
        n=N.to_Matrix()[:,k]
        assert (C*dm(n)).is_zero_matrix
        assert (adj(n)*M.to_Matrix())[j]==z
        w=dict(slots=slots,radical_vector_local_coords=sparse_vec(n),detector_column=j,value=str(z))
    return dict(star_slots=slots,supported_radical_dimension=N.shape[1],forced_detection_rank=rk),w


def main():
    X,Y,C,G,h,g=bind_state()
    ks=list(range(1,8))
    Mp=stack([Y[0,i] for i in ks]);Mm=stack([Y[i,0] for i in ks])
    M=Mp.hstack(Mm)
    S,pc=G.hstack(M).rref(method='GJ')
    assert pc==tuple(range(278)) and S.extract(range(278),range(278))==dm(eye(278))
    L=S.extract(range(278),range(278,278+448))
    assert (G*L-M).is_zero_matrix
    A=mdag(Mp)*L.extract(range(278),range(224))
    assert len(A.rref(method='GJ')[1])==162
    W={i:mdag(L.extract(range(278),range(224+32*(i-1),224+32*i))) for i in ks}
    reports=[]; best=None
    for i in ks:
        es=[j for j in ks if j!=i]
        M=stack([-W[i]*Y[i,j] for j in es])
        a,w=candidate(A,[i],M)
        if w:
            j,col=divmod(w['detector_column'],32); w['detector_edge']=[i,es[j]];w['detector_form_column']=col
        reports.append(a)
        if w and (best is None or a['forced_detection_rank']>best['forced_detection_rank']):
            best=dict(w,forced_detection_rank=a['forced_detection_rank'])
    for i,j in combinations(ks,2):
        M=(-W[i]*Y[i,j]).vstack(W[j]*Y[j,i])
        a,w=candidate(A,[i,j],M)
        if w:w['detector_edge']=[i,j]
        reports.append(a)
        if w and (best is None or a['forced_detection_rank']>best['forced_detection_rank']):
            best=dict(w,forced_detection_rank=a['forced_detection_rank'])
    p=root()/'p05_doublet_uncontracted_active_dual_star-20261202.json'
    pin=sha256(p.read_bytes()).hexdigest()
    assert pin=='886d194d2daf3bb620230f20de7d2be27d8940b6fdfcec0a641400b93b9010f6'
    r=max(v['forced_detection_rank'] for v in reports)
    print(json.dumps(dict(schema='p05-six-active-dual-star-radical-detection-v1',
        star_budget_receipt_sha256=pin,common_gram_sha256=g,saved_return_sha256=h,
        supported_radical_tests=reports,strongest_literal_witness=best,
        forced_minimum_star_vector_rank=162+r,previous_upper_bound=214,
        conclusion='minimum-rank star excluded' if r else 'no supported-radical obstruction found',
        scope='only same-host pairings independent of four-charge completion; not a general factorization'),indent=2))


if __name__=='__main__':main()
