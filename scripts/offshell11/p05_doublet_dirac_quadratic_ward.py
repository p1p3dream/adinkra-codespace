"""Regular reciprocal and leading mixed-bracket test for the Dirac-dressed rows."""
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from math import isqrt, gcd
import json
import numpy as np

from p05_doublet_dilatino_vector_candidate import bind
from p05_doublet_euler_dressed_ward import row_conditions
from p05_doublet_four_partner_locality import EX5, ETA
from p05_doublet_gauge_spin32 import EXT, I, ROOT, Data, Fiber, Lift, Z, eye, join, rank, s, simp, zero
from p05_omega_native_charge_anchor import Frame, eps
from p05_six_full_signed_clifford_embedding import reduce_matrix, echelon
from p05_six_silent_one_form_exact import dm, piv

AB=list(combinations_with_replacement(range(5),2))
C4=list(combinations(range(11),4))


def mom_wedge_or_i(a,tgt,src,contraction=False):
    out={}
    for d,t in enumerate(tgt):
        if not contraction:
            if a in t:
                j=t.index(a)
                out[d,src.index(t[:j]+t[j+1:])]=(-1)**j
        elif a not in t:
            v=tuple(sorted((a,*t)))
            out[d,src.index(v)]=(-1)**v.index(a)*ETA[a]
    return s.SparseMatrix(len(tgt),len(src),out)


def form_euler(D):
    V=D.A; Vm=V.conjugate(); coord=Lift(V)
    wed=[mom_wedge_or_i(a,C4,EXT[3]) for a in range(5)]
    inter=[mom_wedge_or_i(a,EXT[3],C4,True) for a in range(5)]
    sym=s.diag(*(s.prod(ETA[a] for a in t if a<5) for t in EXT[3]))
    H=simp(Vm.T*sym*V)
    assert rank(H)==44
    ks={}; paired={}; ratios=[]
    for a,b in AB:
        kr=inter[a]*wed[b]
        if a!=b: kr=kr+inter[b]*wed[a]
        assert zero(D.kb[a,b][:66,14:]) and zero(D.kb[a,b][66:,:14])
        k=coord.coordinates(kr*V)
        literal=D.kb[a,b][66:,14:]
        lowered=sym*kr*V
        if not zero(lowered):
            ii,jj=next(iter(lowered.todok()))
            ratios.append(s.expand(literal[ii,jj]/lowered[ii,jj]))
            assert zero(literal-ratios[-1]*lowered)
        else:
            assert zero(literal)
        ks[a,b]=k
        paired[a,b]=simp(Vm.T*literal)
    assert len(set(ratios))==1 and ratios[0]!=0
    c=ratios[0]
    assert all(zero(paired[ab]-c*H*ks[ab]) for ab in AB)
    assert all(zero(paired[ab]-paired[ab].conjugate().T) for ab in AB)
    return ks,paired,H,c


def native_pairing(G):
    F=Frame()
    C=-I*F.J
    J=s.kronecker_product(eps,C)
    T=simp(F.F.inv()*F.F.conjugate())
    g8=[s.diag(g,g) for g in G]
    assert J.T==J and rank(J)==8 and T*T.conjugate()==eye(8)
    assert all(zero(T*a.conjugate()+a*T) for a in g8)
    assert all((J*a).T==J*a for a in g8)
    t=s.diag(*([T]*4))
    gamma=[s.diag(*([a]*4)) for a in g8]
    # The native action has the same Dirac coefficient on chi and lambda,
    # so chi'=sqrt(3) chi leaves relative factor 1/3 on the chi' blocks.
    j=-s.diag(J/3,J,J/3,J)
    pair=simp(t.T*j)
    Kp=[simp(pair*a) for a in gamma]
    Km=[a.T for a in Kp]
    pm=simp(-j*t)
    assert all(zero(x-pm*a.conjugate()) for x,a in zip(Km,gamma))
    assert rank(Kp[0])==32 and rank(Km[0])==32
    return F,g8,Kp,Km,pair,pm


def pot_row(D,t):
    assert len(t)==len(set(t))==3
    sg=(-1)**sum(a>b for i,a in enumerate(t) for b in t[i+1:])
    return sg*D.A[EXT[3].index(tuple(sorted(t))),:]


def algebraic_contractions(D,F,g8):
    pot=[]
    for u,sc in ((5,(5,9,10)),(9,(5,6,9))):
        ext=lambda ts:s.SparseMatrix.vstack(*(pot_row(D,t) for t in ts))
        pot.append((ext([(a,7,u) for a in range(5)]),ext([(a,8,u) for a in range(5)]),
                    ext([(*v,u) for v in EX5[2]]),I*pot_row(D,sc)/2,pot_row(D,(7,8,u))))
    out=[]
    for j in range(8):
        ep=F.F.inv()[:,j]
        g1=join([a*ep for a in g8])
        g2=join([g8[a]*g8[b]*ep for a,b in EX5[2]])
        rows=[]
        for A0,A1,H,S,P in pot:
            rows.extend((-g1*A0+I*g2*H-3*I*ep*S/2,-g1*A1-I*ep*P))
        out.append(simp(s.SparseMatrix.vstack(*rows)))
    return out


def reciprocal(D,A,G):
    _,Kb,H,c=form_euler(D)
    F,g8,Kp,Km,leftp,leftm=native_pairing(G)
    L=algebraic_contractions(D,F,g8)
    # Paired kinetic sign convention: Ward rhs is minus the opposite-sector
    # transpose. In the eta/lambda pairing only the lambda return is nonzero.
    JY=Z(32,32).row_join(eye(32)).col_join((-eye(32)).row_join(Z(32,32)))
    assert JY.T==-JY and JY**2==-eye(64)
    Bp=[]; Bm=[]; etime=[]
    for ai,x in zip(A,L):
        Up=simp(leftp*x*H.inv()/c)
        Um=simp(leftm*x.conjugate()*H.conjugate().inv()/c)
        bp=-Um.T; bm=-Up.T
        Bp.append(bp); Bm.append(bm)
        for a,b in AB:
            assert zero(ai[a][:,:14]) and zero(ai[b][:,:14])
            ap=ai[b][:,14:]; am=ap.conjugate()
            Ep=Kp[a]*ap; Em=Km[a]*am
            if a!=b:
                Ep=Ep+Kp[b]*ai[a][:,14:]
                Em=Em+Km[b]*ai[a][:,14:].conjugate()
            assert zero(Ep-Up*Kb[a,b]) and zero(Em-Um*Kb[a,b].T)
            assert zero(Kb[a,b]*Z(44,32).row_join(bp)+Em.col_join(Z(32,44)).T*JY)
            assert zero(Kb[a,b].T*Z(44,32).row_join(bm)+Ep.col_join(Z(32,44)).T*JY)
            if a==b==0:
                etime.append(Z(32,14).row_join(simp(Ep)))
    info=dict(raw_form_dimension=44,literal_form_euler_scalar=str(c),paired_form_rank=rank(H),
         native_dirac_unit_ranks=[rank(Kp[0]),rank(Km[0])],algebraic_pair_rank_per_sign=rank(JY),
         weighted_native_field_order=['chi_prime_plusroot','lambda_plusroot','chi_prime_minusroot','lambda_minusroot'],
         opposite_volume_gamma_check=True,paired_plus_minus_factorizations=2*8*15,
         paired_plus_minus_reciprocal_ward_equalities=2*8*15,
         reciprocal_degree=0,nonzero_reciprocal_ranks_plus=[rank(a) for a in Bp],
         nonzero_reciprocal_ranks_minus=[rank(a) for a in Bm])
    return etime,info


def reconstruct(x,m):
    if not x:
        return s.Integer(0)
    r,q=m,x
    a,b=0,1
    lim=isqrt(m//2)
    while q>lim:
        d=r//q
        r,q=q,r-d*q
        a,b=b,a-d*b
    if b<0:
        q,b=-q,-b
    assert 0<b<=lim and gcd(q,b)==1 and (q-x*b)%m==0
    return s.Rational(q,b)


def exact_kernel(K):
    """Recover a candidate via split primes, certify it over Q(i)."""
    mods=[]; residues=[]; pc_ref=None
    primes=(65521,65537)
    for p in primes:
        assert s.isprime(p)
        j=next(a for a in range(p) if a*a%p==p-1)
        A,pc=echelon(reduce_matrix(K,p,j),p,True)
        B,qu=echelon(reduce_matrix(K,p,-j),p,True)
        assert pc==qu and (pc_ref is None or pc==pc_ref)
        pc_ref=pc
        free=sorted(set(range(K.cols))-set(pc))
        v,w=-A[:len(pc),free],-B[:len(pc),free]
        residues.append(((v+w)*pow(2,-1,p)%p,(v-w)*pow(2*j,-1,p)%p))
        mods.append(dict(prime=p,i_image=j,rank=len(pc),opposite_i_rank=len(qu)))
    p,q=primes; m=p*q
    R,S=tuple(x+p*((y-x)*pow(p,-1,q)%q) for x,y in zip(*residues))
    o={(i,j):1 for j,i in enumerate(free)}
    for a,b in zip(*np.nonzero(R|S)):
        o[pc_ref[a],int(b)]=reconstruct(int(R[a,b]),m)+I*reconstruct(int(S[a,b]),m)
    N=s.SparseMatrix(K.cols,len(free),o)
    assert (dm(K)*dm(N)).is_zero_matrix and N[free,:]==eye(len(free))
    return N,mods


def row_solve(D,E):
    gb,gf,_=D.gauge_coefficients()
    rb,_=Fiber.time_section(D.B,gb[0],D.b0); rf,_=Fiber.time_section(D.F,gf[0],D.f0)
    B=rb[:,piv(rb)]; F=rf[:,piv(rf)]
    l=Lift(F)
    f=[l.coordinates(rf*x[0]*B) for x in D.fb]
    e=[simp(x*B) for x in E]
    assert all(zero(x*gb[0]) for x in E)
    K=row_conditions([x.col_join(y) for x,y in zip(f,e)])
    N,mods=exact_kernel(K)
    assert all(m['rank']==K.cols-N.cols for m in mods)
    do=[len(dm(N[112*i:112*i+80,:]).rref(method='GJ')[1]) for i in range(8)]
    po=[len(dm(N[112*i+80:112*(i+1),:]).rref(method='GJ')[1]) for i in range(8)]
    return dict(condition_shape=list(K.shape),rank_certificates=mods,exact_tuple_dimension=N.cols,
                projected_D_rank_by_charge=do,projected_P_rank_by_charge=po,required_D_rank=36,
                rejects_at_this_gate=any(m<36 for m in do))


def main():
    D=Data()
    _,a,G=bind(D)
    E,ward=reciprocal(D,a,G)
    gate=row_solve(D,E)
    root=ROOT/'docs/11d-offshell-work/P05'
    print(json.dumps(dict(schema='p05-six-dirac-dressed-quadratic-ward-v1',
        coefficients='old actual form Euler and opposite signed native Dirac pairing; untilted',
        prior_receipts={f:sha256((root/f).read_bytes()).hexdigest() for f in (
            'p05_doublet_dilatino_vector_candidate-20261202.json','p05_doublet_euler_dressed_ward-20261202.json')},
        polynomial_reciprocal=ward,mixed_row_gate=gate,
        scope='specified degree-two row and its ordinary gauge complex; linear mixed row test, not full Ward-linked odd-square or closure'),indent=2))


if __name__=='__main__':main()
