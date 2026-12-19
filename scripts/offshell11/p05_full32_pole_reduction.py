"""Exact finite source-pair controls over C[[delta]] via residue coefficients."""
from hashlib import sha256
from pathlib import Path
import json
from sympy import Matrix, eye, zeros

P = Path(__file__).resolve().parents[2] / "docs/11d-offshell-work/P05"


def model(m, rp, rm):
    # Hyperbolic linking form on two cyclic modules of order delta^m.
    # Coordinates are both strings of successive powers from 0 to m-1.
    # Multiplying an isotropic generator by all allowable delta powers means
    # annihilating the residue rows tests the *entire* Laurent principal part.
    H = zeros(2*m)
    for k in range(m):
        H[k,2*m-1-k] = H[2*m-1-k,k] = 1
    assert abs(H.det()) == 1
    def strings(r):
        return eye(2*m)[:,r:m]
    Np, Nm = strings(rp), strings(rm)
    assert Nm.T*H*Np == zeros(m-rm,m-rp)
    def orth(N):
        return Matrix.hstack(*(N.T*H).nullspace())
    Vp, Vm = orth(Nm), orth(Np)
    Q = Vm.T*H*Vp
    rank = Q.rank()
    assert rank == Vp.cols-Np.cols == Vm.cols-Nm.cols == rp+rm
    return [m,rp,rm,rank]


def run():
    pins = {
        "unramified_fock_ward":"7e5f60678a9879cb413ac2e0c637b01c6615061901f13a37263311f44135d527",
        "ordinary_unramified_smith":"6990913c619d00d0b0c74f7f1c7442bb6a38910addbab9055c39d681253770c0",
    }
    for k,v in pins.items():
        raw=(P/f"p05_full32_{k}-20261203.json").read_bytes()
        assert sha256(raw).hexdigest()==v
    tests=[model(m,rp,rm) for m in range(1,5) for rp in range(m+1) for rm in range(m+1)]
    matched=[r for m,a,b,r in tests if a==b]
    assert all((256*r)%512==0 for r in matched)
    H=Matrix([[0,1],[1,0]])
    U=Matrix([[1,1],[1,-1]])
    assert U.T*H*U==Matrix.diag(2,-2)
    return dict(inputs_sha256=pins, hyperbolic_residue_models_checked=len(tests),
                matched_models_checked=len(matched), active_simple_dimension=256,
                unmatched_m_rplus_rminus_reduced_length_per_active=model(1,1,0),
                nonisotropic_line_and_orthogonal_complement_pairings=[2,-2],
                scope="Perfect finite opposite pole pairing; reduction by mutually orthogonal charge-stable submodules of equal lengths at the two signs. Not a theorem about arbitrary derived comparisons or arbitrary source readouts.")


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
