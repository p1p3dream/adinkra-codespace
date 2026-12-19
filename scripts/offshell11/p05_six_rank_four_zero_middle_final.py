"""Test every physical slot-support pattern on the final zero-middle full-visible chart."""
from itertools import combinations
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix
from p05_doublet_carrier_spin4_complement_extended16 import bind,mf
from p05_doublet_carrier_spin4_returns import da,read

def main():
    atl,ah=read('p05_doublet_carrier_rank3_low_mismatch_atlas-20261202.json',
                '5fc1aac3b3b4955a564d1d19f5376d439b73bed8ab7281f04026440a8c8ac59e')
    cross,ch=read('p05_doublet_carrier_rank3_cross_pencil_matrix-20261202.json',
                  '1fb67f5a2a54c82559d23c748ca9128818185865b7e38fe03ab13c9e687b563c')
    line,lh=read('p05_doublet_carrier_rank3_middle_zero_line_atlas-20261202.json')
    tn,th=read('p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.json')
    _,ph=read('six-rank-four-outer-two-mixed-probe-no-20261202.json',
              '157f455e3df1f401e3a046aada02063d49d2ccc383759f5487a33157daa567bb')
    Gi=mf(16,16,atl['coframe_inverse']); sf,T,N,_=bind(); inc=T*N
    mid=[]; probe=[]
    for side,d,mc in zip(sf,cross['individual'],line['mixed_mismatch_cases']):
        base=mf(16,6,d['base_cross_probes']).extract(range(14),[0,1])
        R=[(Gi*da(side['K'][j].extract(range(14),range(2,18)))*side['Si']*base).to_Matrix() for j in (0,2)]
        for M,start in zip(R,(0,12)): assert all(start<=i<start+4 for i,j in M.todok())
        mid.append([R[j][o:o+2,:] for j,o in [(0,0),(0,2),(1,12),(1,14)]])
        probe.append((Gi*mf(16,4,mc['middle_to_outer_probe_map'])).to_Matrix()[[0,1,2,3,12,13,14,15],:])
    A,B,C,D=mid[0];E,F,H,J=mid[1]
    def left(U):
        n=U.T.nullspace(); assert len(n)==1; return n[0].T
    def output(W): return (W*probe[0]).col_join(W*probe[1])
    # A singleton slot on one side prevents that side from also reading the other slot.
    for src,other,c1,c2 in [(A,C,E,D),(C,A,H,B),(F,J,B,H),(J,F,D,E)]:
        assert c2.rank()==1 and (left(c1)*(src-other)).col_join(c2).rank()==2
    assert any(left(B)*D) and any(left(D)*B)
    for W in (s.diag(left(E),left(B)).row_join(s.zeros(2,4)),
              s.zeros(2,4).row_join(s.diag(left(H),left(D)))):
        assert output(W).rank()==4
    k=s.Symbol('k'); field=s.QQ_I
    P=s.Poly(331822656*k*k-932277289*k+331822656,k,domain=field)
    assert P.is_irreducible and s.discriminant(P.as_expr(),k)>0
    mat=(A-C).row_join(k*E-H).col_join((B-k*D).row_join(k*(F-J)))
    const=s.cancel(mat.det(method='domain-ge')/(k*P.as_expr())); assert const and not const.free_symbols
    def rem(v):return s.Poly(v,k,domain=field).rem(P).as_expr()
    adj=mat.adjugate().applyfunc(rem); row=next(adj[j,:] for j in range(4) if any(adj[j,:]))
    assert not any((row*mat).applyfunc(rem))
    W=s.diag(row,row[:,:2].row_join(k*row[:,2:]))
    zero=s.zeros(1,2)
    trials=[('both_slots_both_sides',output(W).applyfunc(rem)),
            ('first_left_last_right',output(s.diag(left(E).row_join(zero),zero.row_join(left(D))))),
            ('first_right_last_left',output(s.diag(zero.row_join(left(B)),left(H).row_join(zero))))]
    # Prove the upper bound on the projected probe rank before reducing.
    for tag,Z in trials:
        for I in combinations(range(Z.rows),3):
            for Jj in combinations(range(Z.cols),3):
                assert rem(Z.extract(I,Jj).det())==0
    prime=1009; rt=685; ii=469
    assert s.isprime(prime) and ii**2%prime==prime-1 and P.eval(rt)%prime==0
    # Both roots are real: the adjoint fixes k and sends i to -i.
    def red(z):
        def rat(a):
            u,d=map(int,a.as_numer_denom());return u*pow(d,-1,prime)%prime
        a,b=s.sympify(z).subs(k,rt).as_real_imag();return (rat(a)+ii*rat(b))%prime
    def coeff(M,bar=False):
        return M.applyfunc(lambda z:red(s.conjugate(z.subs(k,rt))) if bar else red(z))
    def ker(M):
        rr,piv=DomainMatrix.from_Matrix(M.T).convert_to(s.GF(prime)).rref()
        rr=rr.to_Matrix(); free=[a for a in range(M.rows) if a not in piv]
        Y=s.zeros(len(free),M.rows)
        for i,f in enumerate(free):
            Y[i,f]=1
            for j,c in enumerate(piv):Y[i,c]=-rr[j,f]%prime
        return Y,free
    maps=[mf(6,4,v).to_Matrix() for v in tn['cases'][0]['outer_maps']]
    def bases(rho,bar):
        K,_=ker(coeff(rho,bar).T); assert K.shape==(2,4)
        a,b=[coeff(M,bar) for M in maps]
        Q,freeQ=ker((a*K.T).row_join(b*K.T)%prime)
        L,freeL=ker((Q*a).col_join(Q*b)%prime)
        assert Q.shape==(2,6) and L.shape==(2,4)
        return Q,L,freeQ,freeL
    S=sf[0]['Si'];K=[M*inc for M in sf[0]['K']]
    G=[[coeff((da(a)*S*b).to_Matrix()) for b in K] for a in K]
    ref=(G[1][1]/2-G[0][0]).row_join(-G[0][2]).col_join((-G[2][0]).row_join(G[1][1]/2-G[2][2]))
    checks=[]
    for tag,rho in trials:
        Q,L,i,j=bases(rho,False); Qbar,Lbar,ib,jb=bases(rho,True)
        assert (i,j)==(ib,jb)
        M=(L*s.diag(Q,Q)*ref*s.diag(Qbar,Qbar).T*Lbar.T).applyfunc(red)
        map4=s.Matrix.hstack(*[(L*s.diag(e,e)*Lbar.T).reshape(4,1)
                               for e in [s.eye(4)[:,j].reshape(2,2) for j in range(4)]])
        det_ref,det_transfer=[int(Z.det())%prime for Z in (M,map4)]
        assert det_ref and det_transfer
        corr=(map4.inv_mod(prime)*M.reshape(4,1)).reshape(2,2)
        det_corr=int(corr.det())%prime; assert det_corr
        checks.append(dict(pattern=tag,source_free=i,outer_free=j,
                           det_reference=det_ref,det_transfer=det_transfer,det_unique_correction=det_corr))
    print(json.dumps(dict(inputs=[ah,ch,lh,th,ph],pencil_factor=str(const),quadratic=str(P.as_expr()),
                          split_prime=prime,i_mod_prime=ii,k_mod_prime=rt,cases=checks),indent=2))

if __name__=='__main__':main()
