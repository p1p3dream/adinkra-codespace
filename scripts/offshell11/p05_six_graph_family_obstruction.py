"""Exact constant obstruction, using just the left tensor and the outer core."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import bind, mf, entries
from p05_doublet_carrier_spin4_complement_rank4 import flatten
from p05_doublet_carrier_spin4_returns import da, read


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('--out', required=True, type=Path)
    out = args.parse_args().out
    paired, ph = read('six-atlas-paired-columns-20261202.json',
                      'f6a9af85438a1a2cb3d2fcaec291b085842cf291903dc6f0311d7832d1315831')
    b = paired['blocks'][0]
    assert b['isotype'] == '1,3'
    A = mf(98,8,b['chiral_98_by_8'])
    V = mf(98,6,b['invisible_98_by_6'])
    B = mf(98,2,b['two_rhs_bases_98_by_2'])
    def cancel(M,p,q):
        # Top eight form coordinates; seven paired column slots.
        cols = list(range(M.shape[1]))
        return M.extract([7*i+p for i in range(8)],cols)+M.extract([7*i+q for i in range(8)],cols)
    pairs = [(0,5),(2,4)]
    assert all(cancel(A,*pair).is_zero_matrix for pair in pairs)
    sides, emb, ker, _ = bind()
    left = sides[0]
    top = list(range(8))
    F = [(left['K'][j]*emb*ker).extract(top,list(range(6))) for j in (0,2)]
    S = left['Si'].extract(top,top)
    assert S == da(S)
    R = [da(f)*S for f in F]
    G00, G22, G02 = R[0]*F[0], R[1]*F[1], R[0]*F[1]
    basis = [G00-G22,G02,da(G02),G00]
    H = [r*cancel(V,*pair) for pair in pairs for r in R]
    targets = [r*cancel(B,*pair) for pair in pairs for r in R]
    cols = [flatten(x) for x in basis+H]
    rr,pivots = cols[0].hstack(*cols[1:]).rref()
    assert tuple(pivots)==(0,1,2,3)
    C = rr.extract(list(range(4)),list(range(4,8)))
    D = C.domain
    lam = [C.to_dok().get((3,k),D.zero) for k in range(4)]
    for j,h in enumerate(H):
        t = basis[0].scalarmul(C.to_dok().get((0,j),D.zero))
        for k in range(1,4):
            t += basis[k].scalarmul(C.to_dok().get((k,j),D.zero))
        assert h == t
    blocks = [targets[j].scalarmul(lam[0])-targets[0].scalarmul(lam[j]) for j in (1,2,3)]
    M = blocks[0].hstack(*blocks[1:])
    assert M.shape==(6,6) and M.det()!=D.zero
    rep=dict(source_paired_columns_sha256=ph,side=b['isotype'],canceled_column_pairs=pairs,
             basis=['G00-G22','G02','G02_dagger','G00'],coefficient_matrix=entries(C),
             scalars=[str(D.to_sympy(z)) for z in lam],
             target_difference_matrix=entries(M),determinant=str(D.to_sympy(M.det())),
             conclusion='For any plane P obeying the three zero outer-core compressions, the canceled equations imply P^dagger M=0, hence P=0. No nonzero plane, regardless of W, can pass on this TN graph and outer-zero core branch.')
    blob=(json.dumps(rep,indent=2)+'\n').encode()
    out.write_bytes(blob)
    print(sha256(blob).hexdigest(),rep['scalars'],rep['determinant'])

if __name__=='__main__':
    main()
