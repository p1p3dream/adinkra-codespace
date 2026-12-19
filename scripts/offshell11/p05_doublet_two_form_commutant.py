"""Exact T-only commutant decision before any polynomial lift."""
from hashlib import sha256
import json

from p05_doublet_projector_commutant import (
    charge_model, clifford_commutant, constraints, ld_minor, old_projections,
)
from p05_doublet_gauge_spin32 import ROOT, eye, s, zero


def main():
    D,F,B,W,Q=charge_model()
    vac,end,_,_=clifford_commutant(Q)
    S,V=old_projections(D,F,B)
    # The full old even wave has precisely the three external types.
    # This uses the complement of the scalar and one-form idempotents;
    # it does not measure tensor-projection ranks on any orbit.
    T=eye(32)-S-V
    assert T*T==T
    C=constraints(end,T)
    assert vac==[0,4] and len(end)==16
    minor=ld_minor(C)
    identity=s.SparseMatrix(16,1,{(5*i,0):1 for i in range(4)})
    assert zero(C*identity)
    pins={
      'p05_doublet_projector_commutant-20261202.json':'84496e1e1ac9be4e342428b1d51fb9e8ef885f50d951778a850098b666239983'
    }
    root=ROOT/'docs/11d-offshell-work/P05'
    assert all(sha256((root/k).read_bytes()).hexdigest()==v for k,v in pins.items())
    print(json.dumps(dict(schema='p05-old-twoform-projector-commutant-v1',
        prior_one_form_certificate=pins,
        transported_graded_Clifford_commutant_dimension=16,
        two_form_constraint_rank=15,
        two_form_constraint_minor=minor,
        two_form_commutant_dimension=1,
        surviving_multiplicity_generator='I4',
        idempotents='0 or identity only',
        decision='retain full signed 32|32 physical target; no polynomial lifting attempted',
        scope='necessary regular covariant test on unchanged signed old gauge/Euler quotient; no individual block projection census'),
        indent=2))


if __name__=='__main__':main()
