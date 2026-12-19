"""Pinned 5D vector-linear BF source, gauge descent, and prefit falsifiers."""
from itertools import combinations,combinations_with_replacement
from hashlib import sha256
import json

from p05_doublet_gauge_spin32 import (
    AXES, Data, Fiber, Lift, ROOT, UNIT, MTR, Z, eye, join, rank, s, simp, zero, np, met,
)
from p05_omega_native_charge_anchor import Frame, flatten
from p05_omega_first_fermion import form, wedge
from p05_six_full_signed_clifford_embedding import reduce_matrix, echelon, oscillator


def wdg(p,r):
    m=len(p)
    a={u:i for i,u in enumerate(combinations(range(m),r))}
    b=list(combinations(range(m),r+1))
    return s.SparseMatrix(len(b),len(a),{
        (j,a[t[:k]+t[k+1:]]):(-1)**k*p[x]
        for j,t in enumerate(b) for k,x in enumerate(t) if p[x]})


def native_new_arrows(D):
    """No old charge arrow or coefficient comparison enters this source."""
    F=Frame()
    assert F.E==D.E
    # In the vector WZ normalization, undo 4 theta^2 theta for Psi.
    two=form(F.J)
    cubic=join([s.Matrix([4*wedge(two,{1<<j:1}).get(k,0)
                           for k in range(16) if k.bit_count()==3]) for j in range(4)])
    undo=s.SparseMatrix.diag(cubic.inv(),cubic.inv())
    source=[]
    for u in (5,9):
        S=s.SparseMatrix(5,231,{(m,MTR.index((m,u))):1 for m in range(5)})
        source.append(S*D.B)
    out=[]
    for j in range(8):
        coeff={}
        for m in AXES:
            if m==7:
                coeff[m]=Z(16,58)
                continue
            F.p=F.B[m]
            a=simp(undo*join([flatten(F.vector_response(eye(8)[:,j],a)) for a in range(5)]))
            coeff[m]=a*source[0]
            coeff[m]=simp(coeff[m].col_join(a*source[1]))
        out.append(coeff)
    return source,out


def gauge_test(D,gb,source,A):
    # Both locked old sources transform as A^u_m -> p_m xi^u.
    for k in AXES:
        p=eye(5)[:,k] if k<5 else Z(5,1)
        for i,H in enumerate(source):
            assert zero(H*gb[k]-p*eye(16)[i,:])
    n=0
    for a in A:
        for m,k in combinations_with_replacement(AXES,2):
            r=a[m]*gb[k]+(a[k]*gb[m] if k!=m else Z(16,16))
            assert zero(r)
            n+=1
    # Independent linear-multiplet potential C3 has gauge d C2 and
    # two preceding stages. Both bosonic gauge invariances of A wedge
    # d C3 follow from these polynomial identities.
    p=s.symbols('p0:5')
    assert zero(wdg(p,2)*wdg(p,1))
    assert zero(wdg(p,3)*wdg(p,2))
    return n


def measure_generated(aug,p,h_dim):
    j=next(i for i in range(p) if i*i%p==p-1)
    F=np.hstack([reduce_matrix(g,p,j) for g in aug])
    M,piv=echelon(F,p,True)
    assert len(piv)==h_dim
    free=sorted(set(range(F.shape[1]))-set(piv))
    N=np.zeros((F.shape[1],len(free)),dtype=np.int64)
    N[free,:]=np.eye(len(free),dtype=np.int64)
    N[piv,:]=-M[:h_dim,free]%p
    assert not np.any(F@N%p)
    dims=[]
    for parity in (0,1):
        e=[i for i in range(16) if i.bit_count()%2==parity]
        o=sorted(set(range(16))-set(e))
        K=sum(np.kron(2*g[np.ix_(o,e)],n.T) for g,n in zip(oscillator(p,j),np.vsplit(N,8)))%p
        dims.append(352-len(echelon(K,p)[1]))
    return dict(prime=p,i_image=j,generated_rank=len(piv),simple_Hom_dimension_upper_bounds=dims,
                maximal_carrier_rank_bound=8*sum(dims))


def graph_gate(D,gb,gf,A):
    rB,_=Fiber.time_section(D.B,gb[0],D.b0)
    rF,_=Fiber.time_section(D.F,gf[0],D.f0)
    B=rB[:,list(rB.rref()[1])]
    F=rF[:,list(rF.rref()[1])]
    lf=Lift(F)
    f=[lf.coordinates(rF*q[0]*B) for q in D.fb]
    a=[simp(q[0]*B) for q in A]
    aug=[u.col_join(v) for u,v in zip(f,a)]
    assert f[0].shape==(80,44) and a[0].shape==(16,44)
    r0=rank(join(f));r1=rank(join(a));r2=rank(join(aug))
    assert r0==80 and r1==16 and r2>r0
    cases=[measure_generated(aug,p,r2) for p in (1009,1013)]
    assert all(c['maximal_carrier_rank_bound']<r2 for c in cases)
    return dict(old_joint_rank=r0,new_gaugino_joint_rank=r1,augmented_joint_rank=r2,
                additional_directions_beyond_common_old_row_map=r2-r0,
                linear_spinor_rows_on_ordinary_section='zero',simple_embedding_pretest=cases)


def bf_wave_loss(D,source):
    # A nonzero published BF term, with an independent 3-form C, imposes
    # d A=0 from varying C after pulling the vector component back to h.
    p=eye(5)[:,0]+eye(5)[:,1]
    F=wdg(p,1)
    symbol=D.kb[(0,0)]+D.kb[(0,1)]+D.kb[(1,1)]
    z=UNIT[:,5]+s.I*UNIT[:,6]
    w=UNIT[:,9]-s.I*UNIT[:,10]
    e=UNIT[:,2]
    c=[]
    for x,H in zip((z,w),source):
        v=met(e*x.T+x*e.T).col_join(Z(165,1))
        b=D.basisB.coordinates(v)
        assert zero(symbol*b)
        assert H*b==e[:5,:]
        g=F*H*b
        idx=list(combinations(range(5),2)).index((0,2))
        assert g[idx]==1
        c.append(dict(F02=str(g[idx]),old_Euler_residual='zero'))
    # A scalar nonzero multiple or opposite-root pairing of the BF action
    # does not change the independent C equation.
    return c


def main():
    D=Data(); gb,gf,_=D.gauge_coefficients()
    source,A=native_new_arrows(D)
    checked=gauge_test(D,gb,source,A)
    gate=graph_gate(D,gb,gf,A)
    bad=bf_wave_loss(D,source)
    path=ROOT/'docs/11d-offshell-work/P05'
    pins={
        'p05_doublet_partner_gauge_chain-20261202.json':'a579933d5a646ae6f1db83fec88c2d1cb09253304ee33e246bd583a99c737e95',
        'p05_omega_native_charge_anchor-20261202.json':'410713d4beb96b7fb15c07400d747133785280af7a70d2c80c214f3d217e16d4',
    }
    assert all(sha256((path/n).read_bytes()).hexdigest()==x for n,x in pins.items())
    print(json.dumps(dict(schema='p05-specified-vector-linear-BF-prefit-v1',inputs=pins,
        source={'vector_WZ_and_flat_BF':'https://arxiv.org/pdf/hep-th/0507176v5',
                'linear_threeform_and_BF_components':'https://arxiv.org/pdf/1410.8682',
                'component_references':['(2.34)','(4.10)','(8.23)','(8.28)','(8.29b)'],
                'old_oneform_channels':['h_(mu,5)','h_(mu,9)'],
                'new_slots':'one gaugino and one linear spinor per metric-vector flavor; independent 3-form gauges; derivative-free lambda-rho pairing'},
        boson_to_new_spinor_coefficientwise_gauge_checks=checked,
        gauge_defects=0,generated_arrow_gate=gate,
        independent_threeform_Euler_forces='dA^u=0',
        excluded_old_waves=bad,
        scope='fixed native BF pullback and fixed ordinary section; no alternative couplings or auxiliary transformations fitted'),
        indent=2))


if __name__=='__main__':main()
