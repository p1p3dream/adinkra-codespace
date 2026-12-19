"""Bind the literal saturated rank-three cores and certify support obstructions."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from p05_doublet_carrier_spin4_complement_extended16 import bind, entries, mf
from p05_doublet_carrier_spin4_returns import da, read
from p05_doublet_gauge_spin32 import eye, s
from p05_six_silent_one_form_exact import dm


def select(n, r):
    return dm(s.SparseMatrix(len(r), n, {(i, j): 1 for i, j in enumerate(r)}))


def pivcore(Q):
    """Division-free basis of ker Q in one rank-two pivot chart."""
    assert Q.shape == (2, 9)
    piv = list(Q.rref(method="GJ")[1])
    assert len(piv) == 2
    free = sorted(set(range(9)) - set(piv))
    A = Q.extract([0, 1], piv)
    d = A.det()
    N = (select(9, free).transpose().scalarmul(d)
         - select(9, piv).transpose() * A.inv().scalarmul(d) * Q.extract([0, 1], free))
    assert (Q * N).is_zero_matrix and N.rank() == 7
    return N


def hblocks(H):
    # Avoid irrational rescaling; this is diag(H/4,H/2,H/4).
    return dm(s.diag(H.to_Matrix()/4, H.to_Matrix()/2, H.to_Matrix()/4))


def hbasis():
    for i in range(3):
        yield dm(s.SparseMatrix(3, 3, {(i,i): 1}))
    for i, j in [(0,1),(0,2),(1,2)]:
        for v in (1, s.I):
            yield dm(s.SparseMatrix(3, 3, {(i,j): v, (j,i): s.conjugate(v)}))


def hcoords(X):
    a = X.to_Matrix()
    assert X == da(X)
    return [a[i,i] for i in range(a.rows)] + [
        z for i in range(a.rows) for j in range(i+1, a.rows)
        for z in a[i,j].as_real_imag()
    ]


def system(U, sd, Q):
    V = (sd['K'][0]*U).hstack(*(k*U for k in sd['K'][1:]))
    L = (Q[0]*U).hstack(*(q*U for q in Q[1:]))
    N = pivcore(L)
    Hmap = dm(s.Matrix([hcoords(da(N)*hblocks(H)*N) for H in hbasis()]).T)
    W = V*N
    g = dm(s.Matrix(hcoords(da(W)*sd['Si']*W)))
    assert Hmap.shape == (49,9) and Hmap.rank() == 9
    return V,L,N,Hmap,g


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--matrix', type=Path, required=True)
    a = p.parse_args()
    sf, _, _, refs = bind()
    archived, _ = read('p05_doublet_carrier_spin4_complement_rank2_h33-20261202.json',
         '27b7c483fa22607f880dd2b34eefa0ec9a1345c698011fd2b2f66a2e2de5b102')
    w, _ = read('p05_doublet_carrier_spin4_complement_rank2_h33_matrix-20261202.json',
         archived['witness_matrix_sha256'])
    tau = mf(20,20,w['input_flavor_swap'])
    sw = mf(14,14,w['detector_output_swap'])
    qs = []
    for d in sf:
        z = d['L'].extract([14,15], list(range(14)))
        qs.append([z*k-e for k,e in zip(d['K'],d['Z'])])
    for j, sign in enumerate((1,-1,1)):
        assert qs[1][j] == (qs[0][2-j]*tau).scalarmul(sign)
        assert sf[1]['K'][j] == (sw*sf[0]['K'][2-j]*tau).scalarmul(sign)

    A,B,C,D = (select(20,list(range(i,i+4))) for i in (2,6,10,14))
    O = dm(s.zeros(4,20))
    P = select(4,[0,1])
    u = A.hstack(C,O)
    v = O.hstack(-B,D)
    top = B.hstack(D,O).vstack(O.hstack(-A,C))
    bot = (u+v).vstack((P*(u-v)).scalarmul(s.I))
    K = sf[0]['K'][0].hstack(*sf[0]['K'][1:])
    Q = qs[0][0].hstack(*qs[0][1:])
    M0 = qs[0][0]*A.transpose()
    M2 = qs[0][2]*D.transpose()
    assert K == top.vstack(bot)
    assert Q == M0*u+M2*v
    # Exact exhaustion of the three channel kernels' action when A=D=0.
    Ad = B.transpose().hstack(C.transpose())
    assert (qs[0][0]*Ad).is_zero_matrix and (qs[0][2]*Ad).is_zero_matrix
    assert sf[0]['K'][0]*Ad == select(14,list(range(4))).transpose()*B*Ad
    assert sf[0]['K'][2]*Ad == select(14,list(range(4,8))).transpose()*C*Ad

    ds = []
    for d in sf:
        x,y = list(range(4)),list(range(4,8))
        cross = d['Si'].extract(x,y)
        assert cross.rank() == 4
        degs = []
        for rr in (x,y):
            R = d['Si'].extract(rr,rr)
            ds0 = [R.extract(list(range(k)),list(range(k))).det() for k in range(1,5)]
            assert all(not z.y and z.x for z in ds0)
            assert [z.x > 0 for z in ds0] == [True,False,False,False]
            degs.append([str(R.domain.to_sympy(z)) for z in ds0])
        ds.append(dict(cross=entries(cross),determinant=str(cross.domain.to_sympy(cross.det())),
                       diagonal_leading_minors=degs))

    # Check the shared chart wiring on one unrestricted rational rank-three
    # input. This is a regression control, not a search or a no-go witness.
    U = dm(s.SparseMatrix(20,3,{(i,j): ((i+3*j+1)**3%17-8)
          +s.I*((2*i+j+2)**2%19-9) for i in range(2,18) for j in range(3)}))
    assert U.rank() == 3 and U != tau*U and U != -tau*U
    Csys = [system(U,d,q) for d,q in zip(sf,qs)]
    # Check that the same Hermitian unknown reconstructs the combined rows.
    H = dm(s.Matrix([[2,1+s.I,0],[1-s.I,0,s.I],[0,-s.I,3]]))
    hv = dm(s.Matrix([2,0,3,1,1,0,0,0,1]))
    for d,(V,L,N,hm,g) in zip(sf,Csys):
        direct = da(N)*(hblocks(H)-da(V)*d['Si']*V)*N
        assert hm*hv-g == dm(s.Matrix(hcoords(direct)))
    arrays = dict(graph_maps=[[entries(m) for m in z] for z in qs],
                  graph_bottom_coefficients=[entries(M0),entries(M2)],leading_blocks=ds)
    enc = (json.dumps(arrays,separators=(',',':'))+'\n').encode()
    a.matrix.write_bytes(enc)
    receipt = dict(schema='p05-rank-three-saturated-core-support-v1',**refs,
       saturated_core_shape=[7,7],rank_three_common_metric_unknowns=9,
       saturated_chart_rows_per_side=49,unique_metric_on_each_saturated_side=True,
       control_shared_chart_rows=98,regression_control_is_not_a_candidate=True,
       projected_flavor_span_rank_bound='rank(V stacked with L) <= 4*f',
       necessary_rank_on_saturated_side='rank(V stacked with L) >= 9-nullity(L M L^dagger)',
       common_flavor_span_two='definite signatures excluded; mixed requires singular two-square L M L^dagger',
       one_outer_slot_zero='negative index of J is at most one on a saturated side',
       both_outer_slots_zero='all signatures excluded on a saturated side',
       remaining_general_stratum='unresolved; the scope is fixed returns, c=0, mismatch rank 2 on at least one side',
       matrix_sha256=sha256(enc).hexdigest())
    a.out.write_text(json.dumps(receipt,indent=2)+'\n')


if __name__ == '__main__':
    main()
