"""Origin Ward/bracket gate for the fixed Euler-dressed zero auxiliary section."""
import json
from hashlib import sha256
from itertools import combinations_with_replacement

from p05_doublet_gauge_spin32 import Data, Fiber, Lift, ROOT, eye, join, rank, s, zero
from p05_six_silent_one_form_exact import ns, piv
from p05_six_full_signed_clifford_embedding import reduce_matrix, echelon


def row_conditions(fs):
    """Unknown row tuple d_i on ordinary odd space: d_i f_j + d_j f_i = 0."""
    nf,nb=fs[0].shape
    entries={}
    for a,(i,j) in enumerate(combinations_with_replacement(range(8),2)):
        for x,y in ((i,j),(j,i)):
            for (z,k),v in fs[y].todok().items():
                key=(nb*a+k,nf*x+z)
                entries[key]=entries.get(key,0)+v
    return s.SparseMatrix(36*nb,8*nf,entries)


def main():
    D=Data(); gb,gf,_=D.gauge_coefficients()
    rb,_=Fiber.time_section(D.B,gb[0],D.b0)
    rf,_=Fiber.time_section(D.F,gf[0],D.f0)
    B=rb[:,piv(rb)]; F=rf[:,piv(rf)]
    assert (B.cols,F.cols)==(44,80)
    f=[Lift(F).coordinates(rf*x[0]*B) for x in D.fb]
    gram=D.E.T*D.C*D.g[0]*D.E
    assert gram==4*eye(8)
    kb,kf=(rank(D.kb[(0,0)]*B),rank(D.kf[0]*F))
    assert (kb,kf)==(44,80)
    K=row_conditions(f)
    results=[]
    for p in (1009,1013):
        j=next(x for x in range(p) if x*x%p==p-1)
        _,pp=echelon(reduce_matrix(K,p,j),p)
        results.append(dict(prime=p,image_of_i=j,condition_rank=len(pp),condition_nullity=K.cols-len(pp)))
    if all(x['condition_rank']==K.cols for x in results):
        dim=0
        ev=[0]*8
    else:
        basis=ns(K)
        assert zero(K*basis)
        dim=basis.cols
        assert rank(basis)==dim
        ev=[rank(basis[i*80:(i+1)*80,:]) for i in range(8)]
    assert all(x['condition_nullity']>=dim for x in results)
    assert (K.shape,dim,ev)==((1584,640),10,[10]*8)
    required=F.cols-B.cols
    print(json.dumps(dict(schema='p05-six-euler-dressed-origin-ward-v1',
        fixed_taylor_orders={'K_B':2,'K_F':1,'K_X':0,'K_Y':0,'Q_F_from_B':1,'Q_Y_from_B_minimum':3,
            'Q_X_from_F_minimum_from_Ward':1,'Q_B_from_Y_minimum_from_Ward':1},
        old_kinetic_ranks_on_quotient=[kb,kf],old_charge_gram='4 I_8',
        condition_shape=list(K.shape),condition_rank_checks=results,
        exact_tuple_dimension=dim,evaluation_rank_bounds_per_charge=ev,
        required_repair_rank_per_charge=required,
        max_rank_of_old_odd_square_coefficient=[B.cols+r for r in ev],
        quadratic_escape_minimum_mixed_residual_row_rank=required-dim,
        leading_diagonal_fails_for_charges=[i for i,r in enumerate(ev) if r<required],
        source_receipts={n:sha256((ROOT/'docs/11d-offshell-work/P05'/n).read_bytes()).hexdigest() for n in
          ('six-nr-full-forward-20261202.json','six-full-signed-boson-brackets-20261202.json')},
        scope='ordinary odd auxiliary outputs delayed at least cubic on stationary section; regular maps and nondegenerate algebraic auxiliary blocks; no new ray gauge'),indent=2))


if __name__=='__main__':main()
