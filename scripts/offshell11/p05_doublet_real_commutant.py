"""Real opposite-weight commutant, with constant Weyl and Cartan chain maps."""
from hashlib import sha256
import json

from p05_doublet_gauge_spin32 import (
    AXES, EXT, MTR, I, ROOT, UNIT, Data, Lift, eye, gauge,
    rank, s, zero,
)


def spin_lift(g,planes):
    out=eye(32)
    for a,b in planes:
        out=out*(eye(32)+g[b]*g[a])
    return out/2


def rotation(planes):
    perm=list(range(11))
    sg=[1]*11
    for a,b in planes:
        perm[a],perm[b]=b,a
        sg[a],sg[b]=1,-1
    return perm,sg


def tensor_permutation(perm,sg,coords,alt):
    loc={u:i for i,u in enumerate(coords)}
    ent={}
    for j,t in enumerate(coords):
        m=[perm[a] for a in t]
        sign=(-1)**sum(a>b for i,a in enumerate(m) for b in m[i+1:]) if alt else 1
        ent[loc[tuple(sorted(m))],j]=sign*s.prod(sg[a] for a in t)
    return s.SparseMatrix(len(coords),len(coords),ent)


def diagonal(*xs):
    return s.SparseMatrix.diag(*xs)


def build(D,planes):
    p,sign=rotation(planes)
    sp=spin_lift(D.g,planes)
    assert sp.T*sp==eye(32) and zero(sp*D.E-D.E)
    for a in range(11):
        assert zero(sp*D.g[a]-sign[a]*D.g[p[a]]*sp)
    assert all(p[a]==a and sign[a]==1 for a in AXES)
    U={i:tensor_permutation(p,sign,EXT[i],True) for i in (1,2,3)}
    H=tensor_permutation(p,sign,MTR,False)
    B=diagonal(H,U[3])
    G=diagonal(U[1],U[2])
    F=s.kronecker_product(U[1],sp)
    V=s.SparseMatrix(231,231,{
        (k,k):1 for k,t in enumerate(MTR+EXT[3]) if sum(a<5 for a in t)==1})
    assert zero(B*V-V*B)
    for a in AXES:
        h,t,f,d2=gauge(UNIT[:,a])
        assert zero(B*diagonal(h,t)-diagonal(h,t)*G)
        assert zero(F*f-f*sp)
        assert zero(U[2]*d2-d2*U[1])
        assert zero(U[1]*UNIT[:,a]-UNIT[:,a])
    return B,F


def archive_wards(D,b,f,to_minus):
    conj=lambda x:x.conjugate() if to_minus else x
    x=Lift(conj(D.B)).coordinates(b*D.B)
    y=Lift(conj(D.F)).coordinates(f*D.F)
    assert rank(x)==58 and rank(y)==88
    for k in D.kb.values():assert zero(b*k-conj(k)*x)
    for k in D.kf.values():assert zero(f*k-conj(k)*y)
    for j in range(8):
        assert zero(x*D.bf[j]-conj(D.bf[j])*y)
        for a in AXES:
            k=D.fb[j][a]
            assert zero(y*k-conj(k)*x)
    return dict(even_Euler=21,odd_Euler=6,literal_BF=8,literal_FB=48)


def main():
    D=Data()
    # The internal SU(2) fixes z2, the full external spacetime and p7.
    # R sends (z1,z3)->(z3,-z1); J sends (z1,z3)->(i z1,-i z3).
    rB,rF=build(D,[(5,9),(6,10)])
    jB,jF=build(D,[(6,5),(9,10)])
    cases=[archive_wards(D,rB,rF,True),archive_wards(D,jB,jF,False)]
    for C,r,j in ((D.B,rB,jB),(D.F,rF,jF)):
        assert zero(j*C-I*C)
        assert zero(j*C.conjugate()+I*C.conjugate())
        assert zero(r*r*C+C) and zero(j*j*C+C)
        assert zero((r*j+j*r)*C)
        for U in (r,j):
            assert U.conjugate()==U
        # A positive complex local projector that actually mixes signs.
        P=(eye(C.rows)-I*r)/2
        X=C.row_join(C.conjugate())
        assert zero((P*P-P)*X) and zero((P+P.conjugate()-eye(C.rows))*X)
        assert rank((P*X).applyfunc(s.expand))==C.cols
    root=ROOT/'docs/11d-offshell-work/P05'
    pins={
      'p05_doublet_projector_commutant-20261202.json':'84496e1e1ac9be4e342428b1d51fb9e8ef885f50d951778a850098b666239983',
      'p05_doublet_two_form_commutant-20261202.json':'31f8e8b4dfcdac96a93194bc018b7fed77dc436905373067ba337fab37bccf66',
    }
    assert all(sha256((root/n).read_bytes()).hexdigest()==v for n,v in pins.items())
    print(json.dumps(dict(schema='p05-real-opposite-weight-covariant-commutant-v1',input_certificates=pins,
        pair_even_odd_raw_field_dims=[116,176],pair_real_wave_dims=[64,64],
        tested_axes=AXES,constant_chain_rotations=['Weyl_R','Cartan_J'],
        coefficientwise_archive_checks=cases,
        real_Weyl_square='-I',real_Cartan_square='-I',anticommute=True,
        signed_conjugate_equivalence=True,
        induced_complex_paired_commutant='Mat2(C)',induced_real_paired_commutant='H',
        real_proper_invariant_wave_images=False,
        explicit_complex_projector='(I-iR)/2',
        complex_projector_even_odd_raw_ranks=[58,88],
        complex_projector_wave_ranks=[32,32],
        complex_conjugate_projector_is_complement=True,
        scope='real polynomial operators in ordinary formal derivative convention, unchanged signed +/-1 gauge/Euler pair, external covariant regular physical limit'),
        indent=2))


if __name__=='__main__':main()
