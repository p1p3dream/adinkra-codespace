"""Selected one-120 cubic carrier: complete trait depths and determinant index."""
from itertools import combinations
from pathlib import Path
from hashlib import sha256
import json
import numpy as np
from flint import nmod_mat
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from p05_full32_scalar_cubic_envelope import kr

ROOT = Path(__file__).resolve().parents[2]
Q = 101


def archived_gamma():
    layout = json.loads((ROOT/'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']['H1760MJ1']
    path = ROOT/layout['path']
    assert sha256(path.read_bytes()).hexdigest() == layout['sha256']
    g = np.fromfile(path, dtype='i1', count=11*32*32, offset=16392).astype('int64').reshape(11,32,32)
    E = np.eye(32,dtype='int64')[:,(g[0] @ g[1]).diagonal() == 1]
    return [E.T @ x @ E for x in g[2:]], layout['sha256']


def mode(j, s):
    # Jordan-Wigner X,Y pairs; i=10 in F_101.
    b = 1 << (j//2)
    sign = (-1)**((s & (b-1)).bit_count())
    if j % 2:
        sign *= 10*(1-2*bool(s & b))
    return s ^ b, sign % Q


def projection(h, sigma, k, independent):
    states = [s for s in range(256) if (-1)**s.bit_count() == sigma]
    idx = {s:i for i,s in enumerate(states)}
    rows, cols, vals = [], [], []
    for t, axes in enumerate(combinations(range(9),k)):
        M = np.eye(16,dtype=int)
        for j in axes:
            M = M @ h[j]
        pairs = [(int(j),int(l)) for j,l in zip(*np.nonzero(np.triu(M,1)))]
        # The phase division is common to each entire row, not a cell correction.
        phases = {(j+l)%2 for j,l in pairs}
        assert len(phases) == 1
        scale = pow(10,-phases.pop(),Q)
        for j,l in pairs:
            for s in states:
                z,v = mode(l,s)
                y,w = mode(j,z)
                val = (v*w*int(M[j,l])*scale+Q//2)%Q-Q//2
                assert abs(val) == 1
                for a in ((j,l) if independent else (0,)):
                    rows.append(128*t+idx[y])
                    cols.append(128*a+idx[s])
                    vals.append(val)
    dim = 2048 if independent else 128
    A = coo_matrix((vals,(rows,cols)),shape=((t+1)*128,dim),dtype=np.int64).tocsr()
    G = (A.T @ A).tocsr()
    G.eliminate_zeros()
    n, comp = connected_components(G,directed=False)
    ranks = []
    for u in range(n):
        ids = np.flatnonzero(comp == u)
        rk = nmod_mat(G[ids][:,ids].toarray().tolist(),Q).rank()
        assert rk == len(ids)
        ranks.append(rk)
    assert sum(ranks) == dim
    return ranks


def run():
    data = ROOT/'docs/11d-offshell-work/P05'
    pins = {'cubic_index':'ec07b632d4fe45f4c8f45bdaa086be6c0203368f8a180697d5be906a4fe151ea',
            'depth6_orbit':'05f4a6dc9f75ac6046f684247e3cdbbeb786fb4f84b85426d78aa842d1d7b9d9'}
    for k,v in pins.items():
        raw=(data/f'p05_full32_scalar_{k}-20261203.json').read_bytes()
        assert sha256(raw).hexdigest()==v
        if k=='cubic_index':
            full=json.loads(raw)['layer_counts_in_units_of_65536']
    h, gamma = archived_gamma()
    principal = [projection(h,+1,2,True),projection(h,-1,3,True)]
    odd = [projection(h,+1,3,False),projection(h,-1,2,False)]
    bands=[sum(1<<j for j in a) for k in (0,1,3) for a in combinations(range(16),k)]
    other=[]
    for rs in ([0],[1],[0,2],[1,3]):
        g=[sum(kr(16,d,i) for i in rs)%Q for d in range(17)]
        other.append(nmod_mat([[g[(a^b).bit_count()] for a in bands] for b in bands],Q).rank())
    assert other==[1,16,121,576]
    # Units here are full oscillator dimension, summed over field parity.
    F=[sum(full[r:])-120 for r in range(5)]+[697-576-60,0,0,0]
    layer=[a-b for a,b in zip(F,F[1:])]
    assert layer==[1,16,120,560,516,61,0,0]
    W=sum(F[1:])*65536
    assert W==4305*65536 and W//256%64 == 0
    return dict(pins=pins,gamma_sha256=gamma,prime=Q,
                even_deleted_36_and_84_gram_block_ranks=principal,
                odd_deleted_84_and_36_gram_ranks=[sum(x) for x in odd],
                other_band_cumulative_ranks=other,selected_F_units_65536=F,
                selected_layer_units_65536=layer,weighted_depth_sum=W,
                selected_reduced_weight_mod64=W//256%64,required_residue=63,
                scope="One pinned positive 120 with both complete 0,1,3 and complementary bands. Fixed saturated trait and generic nondegenerate Ward kinetic; determinant veto requires exactly 256 simple delta zeros and no others.")


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
