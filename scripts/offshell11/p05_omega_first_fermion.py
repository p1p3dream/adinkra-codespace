#!/usr/bin/env python3
"""Exact harmonic cross terms and two fixed exterior-polarization comparisons."""
from itertools import combinations, product
from math import factorial
import json

from p05_six_hyper_slice import (
    ROOT, bound, coordinates, formats, join, np, s, sha256, sparse, zero,
)

I=s.I


def moment(word):
    # u+=(a,b), u-=(-bar b,bar a). Haar moment
    # <|a|^(2m) |b|^(2n)> = m!n!/(m+n+1)!.
    powers=[0]*4;sign=1
    for charge,j in word:
        if charge=='+': powers[j]+=1
        elif j==0:powers[3]+=1;sign=-sign
        else:powers[2]+=1
    a,b,c,d=powers
    if a!=c or b!=d:return s.S.Zero
    return s.Rational(sign*factorial(a)*factorial(b),factorial(a+b+1))


def wedge(A,B):
    out={}
    for a,c in A.items():
        for b,d in B.items():
            if a&b:continue
            k=a|b
            sg=(-1)**sum((a>>(i+1)).bit_count() for i in range(4) if b>>i&1)
            out[k]=out.get(k,0)+sg*c*d
    return {k:s.expand(v) for k,v in out.items() if s.expand(v)}


def form(M):
    return {(1<<a)|(1<<b):2*M[a,b] for a,b in combinations(range(4),2)
            if M[a,b]!=0}


def analytic():
    e=s.Matrix([[0,1],[-1,0]])
    J=s.diag(e,e)
    TT=form(J)
    assert wedge(TT,TT)=={15:8}
    for a,b in product(range(4),repeat=2):
        assert wedge(TT,wedge({1<<a:1},{1<<b:1})).get(15,0)==2*J[a,b]
    tests=[]
    for i,j,k,l in product(range(2),repeat=4):
        assert moment((('+',i),('-',j)))==e[i,j]/2
        r=moment((('+',i),('+',j),('-',k),('-',l)))
        assert r==(e[i,k]*e[j,l]+e[i,l]*e[j,k])/6
        tests.append(r)
    # Spin bilinear normalization, on the full traceless symplectic-self-
    # transpose subspace, using Appendix A.1 and the explicit volume above.
    mat=s.Matrix(4,4,s.symbols('x:16'))
    eq=list(mat.T*J-J*mat)+[s.trace(mat)]
    basis=[s.Matrix(4,4,list(v)) for v in s.linear_eq_to_matrix(eq,list(mat))[0].nullspace()]
    assert len(basis)==5
    for a,b in product(basis,repeat=2):
        assert wedge(form(J*a),form(J*b)).get(15,0)==-2*s.trace(a*b)
    # The theta^1 times theta^3 product has the odd coefficient crossing
    # sign -1, whereas theta^0 times theta^4 does not.
    kappa,m=s.symbols('kappa M')
    yukawa=(-kappa)*(-4)*2*s.Rational(1,2)*m
    aux=(-kappa)*(-s.Rational(3,2))*8*s.Rational(1,3)*m
    b_kin=8*kappa*m
    assert yukawa==aux==b_kin/2
    t=s.Matrix([[s.Symbol('t0'),s.Symbol('t1')],[s.Symbol('t1'),s.Symbol('t2')]])
    tn=s.trace(t.T*e*t*e.T)
    mixed=s.expand(sum(t[i,j]*t[k,l]*moment((('+',i),('-',j),('+',k),('-',l)))
                       for i,j,k,l in product(range(2),repeat=4)))
    ends=s.expand(sum(t[i,j]*t[k,l]*moment((('+',i),('+',j),('-',k),('-',l)))
                      for i,j,k,l in product(range(2),repeat=4)))
    assert s.expand(mixed+tn/6)==s.expand(ends-tn/3)==0
    assert s.expand(mixed+2*ends-tn/2)==0
    # Real symmetric SU(2) triplet matrices: c=bar(a), b=-bar(b).
    # These two map a fixed epsilon to different fermions at equal norm.
    ex=[s.eye(2)/s.sqrt(2),s.Matrix([[0,I],[I,0]])/s.sqrt(2)]
    residual=[]
    for t in ex:
        lowered=e*t*e.T
        assert s.trace(t.T*lowered)==1
        residual.append(list(t*s.eye(2)[:,0]))
    assert residual[0]!=residual[1]
    return dict(harmonic_four_slot_checks=len(tests),theta_two_slot_checks=16,
                spin_bilinear_checks=len(basis)**2,
                coefficients_in_kappa_times_volume=dict(fermion=4,triplet_auxiliary=4,
                    singlet_kinetic_Kb=8),
                free_triplet_kinetic_weight_relative_to_singlet="1/2 on t^ij t_ij",
                same_norm_triplet_action_examples=[[str(x) for x in v] for v in residual])


def physical():
    gamma=bound('H1760MJ1').read_bytes()
    g=list(map(sparse,np.frombuffer(gamma,dtype='i1',count=11*1024,offset=16392).reshape(11,32,32)))
    T=[g[i]*g[i+1] for i in (5,7,9)]
    E=join((T[0]-T[1]).col_join(T[1]-T[2]).nullspace())
    pos=lambda i:s.eye(11)[:,i]
    z=pos(5)+I*pos(6);w=pos(9)-I*pos(10);w2=pos(7)-I*pos(8)
    sym=list(combinations(range(11),3))
    def tensor(x):
        return s.Matrix([x[a,b] for a in range(11) for b in range(a,11)]+[0]*165)
    def exterior(*v):
        A=join(v)
        return s.Matrix([0]*66+[A[list(i),:].det() for i in sym])
    h=tensor(z*z.T)
    sigma=tensor(z*w.T+w*z.T)
    a2=exterior(pos(2),z,w)
    a3=exterior(pos(3),z,w)
    b7=exterior(pos(7),z,w)
    b8=exterior(pos(8),z,w)
    hyper_A=exterior(z,w2,w)
    assert hyper_A==-b7+I*b8

    def receipt(n):
        return json.loads((ROOT/'docs/11d-offshell-work/P05'/n).read_text())
    slice_rec=receipt('six-hyper-slice-20261202.json')
    gauge=receipt('six-adjoint-gauge-20261202.json')
    assert gauge['transformations']==['delta a = k alpha','delta b = q alpha']
    assert slice_rec['transverse_derivative']['charge']==4
    path=bound('QGAUGEP1')
    fb=np.memmap(path,mode='r',dtype='<i4',offset=formats['QGAUGEP1']['arrays'][1]['offset'],
                 shape=(11,32,352,231))
    def arrow(x,p,c):
        q=E*c
        out=s.zeros(352,1)
        for i in p:
            for (j,_),v in q.todok().items():
                A=np.asarray(fb[i,j])
                for (k,_),z in x.todok().items():
                    for r in np.flatnonzero(A[:,k]):
                        out[int(r),0]+=v*int(A[r,k])*z/6
        return out.applyfunc(s.expand)
    c4=s.eye(8)[:,4]
    c=s.Matrix([-1,0,0,I,0,0,0,0])/4
    assert zero(arrow(h,(0,1),c4))
    value=arrow(h,(7,),c4)
    claims=slice_rec['transverse_derivative']['curvature_0i_flattened']
    assert {i:str(v) for (i,_),v in value.todok().items()}=={i:v for i,v in claims}
    assert not zero(value[64:,:]) and zero(value[:32,:])
    assert zero(arrow(sigma,(0,1),c)[64:,:]-value[64:,:])
    # No fit to a3: charge coefficients computed by the transverse
    # Clifford map of the independently fixed scalar-arrow charge.
    out={};labels_by_axis={}
    for axis,a in ((2,a2),(3,a3)):
        labels_by_axis[axis]=coordinates(E,g[axis]*E)
        cv=-labels_by_axis[axis]*c
        assert zero(arrow(a,(0,1),cv)[64:,:]-value[64:,:])
        assert not zero(arrow(a,(0,1),-cv)[64:,:]-value[64:,:])
        out[axis]=[str(x) for x in cv]
    assert out[2]==list(map(str,c))
    assert out[3]!=out[2]
    G2,G3=(labels_by_axis[i] for i in (2,3))
    assert G2**2==G3**2==s.eye(8) and zero(G2*G3+G3*G2)
    assert -(I*G3)*(I*G2)*s.Matrix(list(map(s.sympify,out[2])))==s.Matrix(list(map(s.sympify,out[3])))

    # Normal crossing of the literal old action, without using a SUSY fit.
    ep=ROOT/'results/component_susy_euler_polynomial_v1/device.json.bin'
    digest=sha256(ep.read_bytes()).hexdigest()
    assert digest=='478137027af1a25e2582b7519317a6786700c3f84e45b12c4f3385320bd14b3e'
    K=np.memmap(ep,mode='r',dtype='<i2',offset=56,shape=(66,232,232))
    def part(i):
        ans=K[i,:231,:231].astype(np.int64);ans[66:]*=2
        return sparse(ans)
    cross=2*part(0)+part(1)
    base=part(0)+part(1)+part(11)  # p0=p1=1; 11 is the (1,1) coefficient.
    labels=('H','A','sigma','a2','a3','b7','b8')
    vecs=(h,hyper_A,sigma,a2,a3,b7,b8)
    assert all(zero(base*v) for v in vecs)
    norms={lab:s.expand((v.conjugate().T*cross*v)[0]) for lab,v in zip(labels,vecs)}
    assert norms==dict(H=-8,A=-32,sigma=-16,a2=-16,a3=-16,b7=-16,b8=-16)
    assert zero(b7.conjugate().T*cross*b8)
    return dict(euler_archive_sha256=digest,scalar_charge=list(map(str,c)),
                vector_charges_by_axis=out,curvature_support=len(value[64:,:].todok()),
                normalized_old_normal_pairings_without_common_minus_four_division=norms,
                relative_kinetic_Kb7_over_Kvector=1,
                singlet_datum='Gauge b is the e7 wedge omega component, not the full complex six seed A=-b7+i b8.',
                scalar_vector_arrow_ratio_magnitude=1,
                vector_holdout_rotation="-(i Gamma3)(i Gamma2) in source-sign Clifford convention",
                tests='all transverse gravitino cells, independently assigned unit polarization; sign mutation rejected')


def main():
    res=physical()
    res['normalized_old_normal_pairings_without_common_minus_four_division']={
        k:int(v) for k,v in res['normalized_old_normal_pairings_without_common_minus_four_division'].items()}
    print(json.dumps(dict(schema='p05-omega-first-fermion-and-vector-holdout-v1',
        harmonic=analytic(),old=res,
        consequence='With the unit b7 and a gauge maps, Kb=Kvector; the native cross terms have coefficient Kvector/2. The triplet image of H in the shared charge frame is not fixed by kinetic plus gauge.',
        scope='first-order harmonic candidate coupling and ordinary relative-arrow check, not an absolute mixed supersymmetry match'),
        separators=(',',':')))


if __name__=='__main__':
    main()
