"""Moving-frame Smith control: distinguish arbitrary currents from meromorphically solvable ones."""
import json
from hashlib import sha256
from pathlib import Path
import sympy as s

BASE=Path(__file__).resolve().parents[2]/'docs/11d-offshell-work/P05'


def run():
    pins={'nonsaturated_gauge_source':'2a893a4d9b79e53ab452242d9da7582a8d885527311f29bf36f816f0d2f9c3a4',
          'unramified_fock_ward':'7e5f60678a9879cb413ac2e0c637b01c6615061901f13a37263311f44135d527'}
    for k,digest in pins.items():
        assert sha256((BASE/f'p05_full32_{k}-20261203.json').read_bytes()).hexdigest()==digest
    t=s.Symbol('delta')
    P=s.Matrix([[1,0,0],[t,1,0],[0,t,1]])
    M=s.Matrix([[1,t,0],[0,1,0],[-t,0,1]])
    assert P.det()==M.det()==1
    D=s.diag(0,1,t)
    K=M.inv().T*D*P.inv()
    assert K.rank()==2 and K.subs(t,0).rank()==1
    assert (K*P[:,0]).applyfunc(s.expand)==s.zeros(3,1) and (K.T*M[:,0]).applyfunc(s.expand)==s.zeros(3,1)
    j=M.inv().T
    assert M[:,0].dot(j[:,0])==1
    rhs=M.T*j
    assert rhs==s.eye(3)
    # Meromorphic solutions for the two generically solvable currents.
    X=P[:,1:]*s.diag(1,1/t)
    assert (K*X-j[:,1:]).applyfunc(s.cancel)==s.zeros(3,2)
    dual=P.inv().T[:,1:]
    W=(dual.T*X).applyfunc(s.cancel)
    assert W==s.diag(1,1/t)
    assert dual.T*P[:,0]==s.zeros(2,1)
    return dict(inputs_sha256=pins,generic_rank=2,special_rank=1,
                gauge_in_this_control="zero",ungauged_generic_flat_rank=1,
                full_equation_cokernel_free_rank=1,finite_torsion_length=1,
                solvable_source_inverse_diagonal=["1","1/delta"],
                scope="Exact DVR linear-algebra control; not a 32-charge or Lorentz-covariant field model.")


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
