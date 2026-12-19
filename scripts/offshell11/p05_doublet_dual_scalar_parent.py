"""Change the gauge resolution by replacing two old scalars with dual 3-forms."""
from hashlib import sha256
from itertools import combinations
import json

from p05_doublet_gauge_spin32 import (
    EXT, AXES, I, ROOT, UNIT, Data, Fiber, Lift, Z, eye, join, linear, moment, rank, s, simp, tens, zero,
)
from p05_six_silent_one_form_exact import evaluate_arrows, ns, piv

E={i:list(combinations(range(5),i)) for i in range(6)}
eta=(-1,1,1,1,1)
metric=s.diag(*eta)


def wedge(p,k):
    return s.SparseMatrix(len(E[k+1]),len(E[k]),{
        (i,E[k].index(v[:j]+v[j+1:])):(-1)**j*p[a]
        for i,v in enumerate(E[k+1]) for j,a in enumerate(v) if p[a]})


def star(k):
    return s.SparseMatrix(len(E[5-k]),len(E[k]),{
        (j,i):(-1)**sum(a>b for a in v for b in w)*s.prod(eta[a] for a in v)
        for i,v in enumerate(E[k]) for j,w in enumerate(E[5-k]) if not (set(v)&set(w))})


def parent(p):
    return -star(4)*wedge(p,3)


def scalar_data(D,gb):
    u=UNIT[:,5]+I*UNIT[:,6]; v=UNIT[:,9]-I*UNIT[:,10]
    S=join([D.basisB.coordinates(Z(66,1).col_join(tens(vs))) for vs in
            ([u,v.conjugate(),v],[u,u.conjugate(),v])])
    raw=s.SparseMatrix(2,231,{(j,66+EXT[3].index(t)):I/2 for j,t in
                               enumerate(((5,9,10),(5,6,9)))})
    read=raw*D.B
    assert read*S==eye(2) and all(zero(read*gb[a]) for a in AXES)
    k0=D.kb[(0,0)]*S
    assert rank(k0)==2
    assert all(zero(D.kb[a,b]*S+(eta[a]*k0 if a==b else Z(231,2)))
                for a,b in combinations_replacement())
    # The archived scalar equations can be extracted without using any other fields.
    rr=[66+EXT[3].index(t) for t in ((5,9,10),(5,6,9))]
    W=Lift(k0[rr,:])
    assert all(zero(D.kb[a,b][rr,:]+(eta[a]*k0[rr,:]*read if a==b else Z(2,58)))
               for a,b in combinations_replacement())
    assert W.coordinates(k0[rr,:])==eye(2)
    return read,S


def combinations_replacement():
    return [(a,b) for a in range(5) for b in range(a,5)]


def parent_certificate():
    p=s.Matrix(s.symbols('p:5'))
    T=parent(p); d=[wedge(p,k) for k in range(4)]
    assert star(4)*star(1)==-eye(5)
    assert all(zero(d[j+1]*d[j]) for j in range(3))
    # DB variation is equivalent to p wedge J, with the fixed volume pairing.
    pairing=s.SparseMatrix(10,10,{(i,j):(-1)**sum(a>b for a in x for b in y)
              for i,x in enumerate(E[3]) for j,y in enumerate(E[2]) if not (set(x)&set(y))})
    u=T.T*metric
    sign=next((sg for sg in (-1,1) if zero(u-sg*pairing*d[1])))
    assert rank(pairing)==10
    records=[]
    for p in ([1,0,0,0,0],[1,1,0,0,0],[5,3,4,0,0]):
        T=parent(p); g=wedge(p,2); H=T.T*metric*T
        assert zero(T*g) and zero(H*g)
        qdim=10-rank(g)-rank(H)
        kres=ns(H)
        assert zero(wedge(p,1)*T*kres)
        if qdim:
            b=star(1)*s.Matrix(p)
            x=Lift(wedge(p,3)[:,piv(wedge(p,3))]).coordinates(b)
            assert x!=Z(x.rows,1) and rank(T*kres)==1
        records.append(dict(momentum=p,dual_gauge_rank=rank(g),dual_euler_rank=rank(H),physical=qdim,
                            curvature_rank_on_kernel=rank(T*kres),
                            reducibility_ranks=[rank(wedge(p,k)) for k in (0,1,2)]))
    assert [r['physical'] for r in records]==[0,1,1]
    return dict(algebraic_J_rank=rank(metric),wedge_adjoint_sign=sign,fibres=records)


def constant_dual_reverse(D,read):
    gl=[eta[a]*D.g[a] for a in range(5)]
    V=s.prod(gl,start=eye(32))
    assert V**2==-eye(32)
    assert all(zero(V*g-g*V) for g in gl)
    # Clifford identity p wedge Gamma_(3) = (*p) V - Gamma_(4) slash(p).
    for v in E[4]:
        for a in range(5):
            get=lambda w:s.prod([gl[k] for k in w],start=eye(32))
            left=((-1)**v.index(a))*get(tuple(k for k in v if k!=a)) if a in v else Z(32,32)
            coeff=star(1)[E[4].index(v),a]
            assert zero(left-coeff*V+get(v)*D.g[a])
    J=Lift(D.F)
    gamma3=[J.coordinates(s.kronecker_product(eye(11),-V*s.prod([gl[j] for j in t],start=eye(32)))*D.F)
            for t in E[3]]
    rawblock=s.kronecker_product(s.diag(*[int(a in (5,6,9,10)) for a in range(11)]),eye(32))
    keep=J.coordinates(rawblock*D.F)
    r=[read*b for b in D.bf]
    assert all(zero(x-x*keep) for x in r)
    out=[[s.SparseMatrix.vstack(*[x[j,:]*g for g in gamma3]) for j in range(2)] for x in r]
    return r,out


def wave_arrows(D,gb,gf,g2,read,S):
    r,dual=constant_dual_reverse(D,read)
    receipts=[]
    for k in ([1,1,0,0,0],[5,3,4,0,0]):
        p=[s.Integer(v) for v in k+[0]*6]
        bg,gg=linear(gb,p),linear(gf,p)
        reB,_=Fiber.time_section(D.B,bg,D.b0)
        reF,_=Fiber.time_section(D.F,gg,D.f0)
        kb,kf=moment(D.kb,p),linear(D.kf,p)
        assert [rank(bg),rank(gg),rank(linear(g2,p))]==[14,8,2]
        assert zero(kb*bg) and zero(kf*gg)
        W=reF[:,piv(reF)]
        Y=W*ns(simp(kf*W))
        assert Y.cols==32 and zero(kf*Y)
        slash=sum((D.g[a]*p[a] for a in range(5)),Z(32,32))
        assert zero(slash**2)
        vec=D.F*Y
        assert all(zero(slash*vec[32*a:32*(a+1),:]) for a in (5,6,9,10))
        scale=star(1)*s.Matrix(k)
        T=parent(k)
        ind=piv(wedge(k,3))
        L=Lift(wedge(k,3)[:,ind])
        U=eye(10)[:,ind]*L.coordinates(scale)
        assert T*U==s.Matrix(k)
        for j in range(8):
            for u in range(2):
                assert zero(dual[j][u]*gg)
                out=dual[j][u]*Y
                assert zero(wedge(k,3)*out-scale*r[j][u,:]*Y)
                assert zero(T.T*metric*T*out)
                # Insertion of J for the old scalar column preserves every
                # Euler-wave-valued B->F arrow, including rotated holdout.
                old=linear(D.fb[j],p)*S[:,u]
                rep=sum((D.fb[j][a]*S[:,u]*(T*U)[a] for a in range(5)),Z(88,1))
                assert old==rep and zero(kf*rep)
        b=reB[:,piv(reB)]; B=b*ns(kb*b)
        assert rank(read*B)==2
        receipts.append(dict(momentum=k,old_physical=[B.cols,Y.cols],
             changed_physical=[B.cols-2+2,Y.cols],scalar_wave_readout_rank=rank(read*B),
             local_reverse_arrow_equalities=16,scalar_forward_arrow_equalities=16))
    return receipts


def time_embedding(D, gb, gf, read, S):
    p=[1,0,0,0,0]
    rb,_=Fiber.time_section(D.B,gb[0],D.b0)
    rf,_=Fiber.time_section(D.F,gf[0],D.f0)
    B=rb[:,piv(rb)]; Y=rf[:,piv(rf)]
    U=B*ns(read*B)
    assert U.cols==42
    T=parent(p); ids=piv(T); Td=T[:,ids]
    assert Td.cols==4
    out=[]; L=Lift(Y)
    for f in D.fb:
        q=[L.coordinates(rf*f[0]*U)]
        for j in range(2):
            named=join([L.coordinates(rf*f[a]*S[:,j]) for a in range(5)])
            q.append(simp(named*Td))
        out.append(join(q))
    n,r,h,odd,even=evaluate_arrows(out)
    assert n==50
    return dict(ordinary_bosonic_inputs=n,old_fermion_quotient=Y.cols,generated_odd=r,
          exact_Hom_dimensions=h,stacked_odd_rank=odd,stacked_even_rank=even,
          forward_embedding_on_generated_space=(odd==r and even==n))


def main():
    D=Data(); gb,gf,g2=D.gauge_coefficients()
    read,S=scalar_data(D,gb)
    action=parent_certificate()
    waves=wave_arrows(D,gb,gf,g2,read,S)
    emb=time_embedding(D,gb,gf,read,S)
    pin=ROOT/'docs/11d-offshell-work/P05/six-nr-full-forward-20261202.json'
    print(json.dumps(dict(schema='p05-six-dual-old-scalar-parent-v1',source='https://arxiv.org/abs/hep-th/0306023',
          prior_scope_receipt_sha256=sha256(pin.read_bytes()).hexdigest(),
          changed_gauge='two original internal signed scalars replaced by external 3-form gauge chains',
          scalar_original_euler_coefficient_checks=[15,15],parent_action=action,
          unchanged_old_null_waves=waves,changed_section_pure_time=emb,
          scope='zero tilt; purely bosonic Gaussian dualization and local wave arrows; no off-shell closure asserted'),indent=2))


if __name__=='__main__':main()
