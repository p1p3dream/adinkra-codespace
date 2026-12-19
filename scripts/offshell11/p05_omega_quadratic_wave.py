#!/usr/bin/env python3
"""Exact finite physical wave of the analytic omega plus vector action."""
import argparse
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json

from p05_six_hyper_slice import ROOT, join, np, s, sparse, zero
from p05_omega_first_fermion import form, moment, wedge
from p05_omega_native_charge_anchor import Frame

I=s.I


def elimination_factors():
    # Exact top components after solving E^2 B0=E^2 B1=0 and
    # B2=-K t u-u-, from the degree-two equation. E raises harmonics.
    E=s.Matrix([[0,1],[-1,0]])
    J=s.diag(E,E)
    top2=form(J)
    theta4=wedge(top2,top2)[15]
    assert theta4==8
    t=s.Matrix([[s.Symbol('a'),s.Symbol('b')],[s.Symbol('b'),s.Symbol('c')]])
    x=s.Matrix([[s.Symbol('d'),s.Symbol('e')],[s.Symbol('e'),s.Symbol('f')]])
    pair=lambda m,n:s.trace(m.T*E*n*E.T)
    four=lambda pat,m,n:s.expand(sum(m[i,j]*n[k,l]*moment(tuple(zip(pat,(i,j,k,l))))
                                          for i,j,k,l in product(range(2),repeat=4)))
    m=four('+-+-',t,t)
    n=four('++--',t,t)
    assert s.expand(m+pair(t,t)/6)==0 and s.expand(n-pair(t,t)/3)==0
    assert s.expand(m+2*n-pair(t,t)/2)==0  # The second term uses spacetime IBP.
    assert s.expand(four('++--',t,x)-pair(t,x)/3)==0
    assert s.expand(sum(t[i,j]*moment((('+',i),('-',j))) for i,j in product(range(2),repeat=2)))==0
    assert -s.S.Half*theta4==-4  # phi mass: (1/2) (-i q theta^2 phi)^2
    # Cross and fermion kinetic signs in a canonical J frame. Check on the
    # full trace-free, symplectic-self-transpose span of the five gammas.
    A=s.Matrix(4,4,s.symbols('m:16'))
    basis=[s.Matrix(4,4,list(x)) for x in s.linear_eq_to_matrix(list(A.T*J-J*A)+[s.trace(A)],list(A))[0].nullspace()]
    assert len(basis)==5
    for u in basis:
        B=J*u
        assert wedge(top2,form(B))=={}
        raised=J*B*J.T
        assert raised==J*u.T
        for a,b in product(range(4),repeat=2):
            z=wedge(wedge({1<<a:1},{1<<b:1}),form(B)).get(15,0)
            assert z==-2*raised[a,b]
        for v in basis:
            assert wedge(form(B),form(J*v)).get(15,0)==-2*s.trace(u*v)
    return dict(analytic_raising_constraints=['E^2 B0=0','E^2 B1=0','E^2 B2=-2 K E B0'],
                harmonic_auxiliary_inverse_only=True,triplet_weight='1/2',
                vector_auxiliary='X=q t',mass_from_X='-K_V (q t)^2/4',
                scalar_phi_mass='-K_V (q phi)^2/2',
                canonical_spin_trace_tests=len(basis)**2,
                fermion_top_slot_checks=len(basis)*16)


def candidate(kv):
    # Reduced action result from the harmonic identities above, in the
    # published gauge vector coordinates. Fourier momentum is real.
    eta=s.diag(-1,1,1,1,1,1)
    p=s.Matrix(s.symbols('p0:5')+(s.Symbol('p7'),))
    m=p[-1];P=(p.T*eta*p)[0];up=eta*p
    K=s.diag(-kv*(P*eta-up*up.T),-kv*P*s.diag(1,s.Rational(1,2),s.Rational(1,2),1))
    G=p.col_join(s.zeros(4,1))
    assert zero(K*G)
    # For m != 0 the gauge b7=0 needs only m^{-1}, not p_{5d}^{-2}.
    pi=up[:5,:]
    eta5=eta[:5,:5]
    inv=s.diag(-(eta5+p[:5,:]*p[:5,:].T/m**2)/(kv*P),
          -s.diag(1,2,2,1)/(kv*P))
    ix=list(range(5))+list(range(6,10))
    assert zero((K[ix,ix]*inv-s.eye(9)).applyfunc(s.cancel))
    assert zero((inv*K[ix,ix]-s.eye(9)).applyfunc(s.cancel))
    assert zero(K[:5,:5]-(-kv*(P*eta5-pi*pi.T)))
    assert s.factor(K[ix,ix].det(method='domain-ge'))==s.factor(kv**9*m**2*P**8/4)
    # Rest frame of the five-dimensional massive modes. One nondynamical
    # vector entry and eight positive-norm wave coefficients.
    v=s.symbols('v',real=True)
    rest=K[ix,ix].subs({p[0]:v,**{i:0 for i in p[1:5]}})
    assert rest[0,0]==kv*m**2
    assert rest[1:,1:].diff(v)==2*kv*v*s.diag(1,1,1,1,1,s.Rational(1,2),s.Rational(1,2),1)
    return p,P,K


def old_comparison(p,expected):
    f=ROOT/'results/component_susy_euler_polynomial_v1/device.json.bin'
    sha=sha256(f.read_bytes()).hexdigest()
    assert sha=='478137027af1a25e2582b7519317a6786700c3f84e45b12c4f3385320bd14b3e'
    raw=np.memmap(f,mode='r',dtype='<i2',offset=56,shape=(66,232,232))
    vec=lambda i:s.eye(11)[:,i]
    z=vec(5)+I*vec(6);w=vec(9)-I*vec(10)
    ii=list(combinations(range(11),3));ij=list(combinations_with_replacement(range(11),2))
    def met(h):
        return s.Matrix([h[a,b] for a,b in ij]+[0]*165)
    def form3(a):
        t=join([vec(a),z,w])
        return s.Matrix([0]*66+[t[list(r),:].det() for r in ii])
    S=join([form3(a) for a in (0,1,2,3,4,7)]+[
        met(z*w.T+w*z.T),met(z*z.T),met(w*w.T),form3(8)])
    assert S.rank()==10
    # The fixed root map sends varphi=i sigma; conjugate root uses -i.
    # The three triplet images are t22,t11,i(t12+t21), whose paired
    # norm squares are 1,1,2 in the t^{ij}t_ij convention.
    # expected is expressed on unit old inputs, including these phases
    # and weights. Use exactly the normalized old kinetic (-1/4 of the
    # evenly rescaled archive), independent of mixed-arrow computations.
    for j,k in combinations_with_replacement(range(6),2):
        a=(0,1,2,3,4,7)[j];b=(0,1,2,3,4,7)[k]
        A=raw[ij.index((a,b)),:231,:231].astype(np.int64)
        A[66:]*=2
        block=-S.conjugate().T*sparse(A)*S/4
        want=expected.diff(p[j]).diff(p[k])/(2 if j==k else 1)
        assert zero(block-want), (j,k,list((block-want).todok().items())[:20])
    return dict(ordinary_archive_sha256=sha,ordinary_root_coefficient_matrices_checked=21,
                ordinary_root_scalar_entries_checked=2100,
                dimensions_of_potentials=10,unit_gauge_coordinates=[0,1,2,3,4,7],
                four_scalar_order=['sigma','H','bar_z3_squared','b8'],
                candidate_field_correspondence={'varphi':'i sigma','t22':'H','t11':'bar_z3_squared','t12=t21':'i b8'})


def fermions():
    F=Frame()
    d=s.symbols('d0:5');q=s.Symbol('q')
    eta=s.diag(-1,1,1,1,1)
    D=sum((a*b for a,b in zip(d,(g.T for g in F.G))),s.zeros(4))
    wave=(s.Matrix(d).T*eta*s.Matrix(d))[0]+q*q
    assert zero(D*D+(wave-q*q)*s.eye(4))
    # Native chi kinetic -i K_V/8, KL Psi kinetic +i K_V/2 in
    # the common antisymmetric-spin convention, plus +K_V/2 chi q Psi.
    # Use chi=2 lambda first, with the inherited (opposite) reality.
    A=(-I*D).row_join(q*s.eye(4)).col_join((q*s.eye(4)).row_join(I*D))
    assert zero(A*A-wave*s.eye(8))
    # Algebraic, non-gauge elimination of one block, valid for p7 != 0.
    assert zero(A*s.eye(8)[:,4:] - (q*s.eye(4)).col_join(I*D))
    assert zero(q*s.eye(4)+(I*D)*(I*D)/q-wave*s.eye(4)/q)
    wr=(-I*D).row_join(q*s.eye(4)).col_join((-q*s.eye(4)).row_join(I*D))
    assert zero(wr*wr-(wave-2*q*q)*s.eye(8))
    return dict(native_Grassmann_kinetic_coefficients_in_KV=['-i/8','i/2','1/2 q'],
                blocks_order=['chi','Psi','mixed'],canonical_half_chi_operator=[['-i slash_d','q'],['q','i slash_d']],
                operator_dimension_per_isospin=8,operator_dimension_per_complex_root=16,
                single_linear_factor_on_each_null_mode=True,complex_fermion_polarizations=8,
                q_unit_elimination=True,wrong_one_sided_mixing_mutation='Box5 - q^2')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--candidate-only',action='store_true',help='do not open the ordinary Euler array')
    args=parser.parse_args()
    e=elimination_factors()
    p,delta,K=candidate(s.Integer(2))
    f=fermions()
    # Bind previous gauge and coefficient matches, not by re-solving them.
    base=ROOT/'docs/11d-offshell-work/P05'
    bindings={
        'p05_omega_first_fermion-20261202.json':'46d31dfc2ae276ffcac354db305087dc9742d67c12eadd35ff0fec7b2dd638f6',
        'p05_omega_native_charge_anchor-20261202.json':'410713d4beb96b7fb15c07400d747133785280af7a70d2c80c214f3d217e16d4',
        'six-auxiliary-panel-20261202.json':'6b770d8b4ed1b8014c0ed1bf90be8601bd5ee7574a65d3430c898d3af2d782dc',
    }
    for n,h in bindings.items():assert sha256((base/n).read_bytes()).hexdigest()==h
    old=None if args.candidate_only else old_comparison(p,K)
    print(json.dumps(dict(schema='p05-omega-quadratic-one-root-wave-v1',bindings=bindings,
        harmonic=e,old_boson_comparison=old,
        boson=dict(common_normalized_KV=2,wave_polynomial=str(delta),generic_gauge_kernel_rank=1,
                    shell_gauge_kernel_rank=1,vector_wave_polarizations=4,scalar_wave_polarizations=4,
                    simple_propagating_poles_only=True,spurious_external_null_pole=False,
                    positive_rest_frame_crossing_weights=[2,2,2,2,2,1,1,2]),
        fermion=f,
        scope=('quadratic one-complex-root action; native candidate only' if args.candidate_only else
               'quadratic one-complex-root action; bosonic literal coefficient equality, native fermion pole and rank only')),
        separators=(',',':')))


if __name__=='__main__':main()
