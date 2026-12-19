"""Close signed TN-present planes with pure physical middle transverse lifts."""
from itertools import combinations
import json
import subprocess

import numpy as np
import sympy as s
from sympy.polys.matrices import DomainMatrix
from sympy.polys.polyclasses import ANP

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import MB,Bmat,Hn,Dlt,A,B,mu,G,sf
from p05_doublet_carrier_spin4_returns import da,read

Q=s.QQ_I
OUTER=[0,1,2,3,12,13,14,15]
x,y,z,w,t,v=s.symbols('x y z w t v')
HVAR=(x,y,z,w)


def sing(fs,variables,affine):
    def ser(e):
        n=s.Poly(e,*variables,domain=Q).clear_denoms()[1].as_expr()
        return str(n).replace('**','^').replace('I','ii')
    code=('ring R=(0,ii),('+','.join(map(str,variables))+'),dp;\nminpoly=ii^2+1;\n'
          +'ideal J='+','.join(map(ser,fs))+';\noption(redSB); ideal A=std(J); dim(A); vdim(A);\n')
    if affine:
        code+='ring T=(0,ii),(v,y,z,w),lp; minpoly=ii^2+1; ideal L=fglm(R,A); L;\n'
    else:
        code+='A;\n'
    out=subprocess.run(['Singular','-q'],input=code+'quit;\n',text=True,capture_output=True,check=True)
    assert '?' not in out.stdout and not out.stderr.strip(), (out.stderr,out.stdout)
    return out.stdout.splitlines()


def geometry(sign,J,N):
    h=s.Matrix([HVAR])
    E=(h.row_join(sign*h)*J).applyfunc(s.expand)
    g=E[:,:2].col_join(E[:,4:6])
    d=s.expand(g.det())
    m=(E*MB[0][0][OUTER,:]).col_join(E*MB[0][1][OUTER,:])
    be=(g.adjugate()*m).applyfunc(s.expand)
    o0=(E*Hn[0][0][OUTER,:]).row_join(E*Hn[0][1][OUTER,:])
    o1=(d*Hn[0][0][4:6,:]+be*Dlt[0][0]).row_join(d*Hn[0][1][4:6,:]+be*Dlt[0][1])
    small=(h*N[:4,:]).col_join(h*N[4:,:]).col_join(o0*N).col_join(o1*N).applyfunc(s.expand)
    fs=[s.expand(small[list(i),:].det()) for i in combinations(range(5),2)]
    fs.append(v*d-1)
    for j in range(1,4):
        sub={a:0 for a in HVAR[:j]}
        sub[HVAR[j]]=1
        out=sing([f.subs(sub) for f in fs],(v,)+HVAR[j+1:],False)
        assert out==['-1','0','A[1]=1']
    out=sing([f.subs(x,1) for f in fs],(v,y,z,w),True)
    assert out[:2]==['0','4'] and len(out)==6
    pols=[s.sympify(q.split('=',1)[1].replace('ii','I').replace('^','**')) for q in out[2:]]
    P0=s.Poly(pols[0],w,domain=Q).monic()
    P=s.Poly(P0.as_expr().subs(w,s.I*t),t,domain=s.QQ).monic()
    assert P.degree()==4 and P0.is_irreducible and P.count_roots(-s.oo,s.oo)==4
    def sub(value):
        return s.Poly(s.expand(value.subs(w,s.I*t)),t,domain=Q).rem(P).as_expr()
    hh=[s.S.One]+[sub(q-f/f.coeff(q)) for q,f in [(y,pols[2]),(z,pols[1])]]+[s.I*t]
    inv=sub(v-pols[3]/pols[3].coeff(v))
    vals=dict(zip(HVAR,hh)); vals[v]=inv
    assert all(sub(f.subs(vals,simultaneous=True))==0 for f in fs)
    return P,hh


def exact_plane(sign,pol,hh,J):
    mod=pol.rep.convert(Q).to_list()
    def el(a):
        return ANP(s.Poly(a,t,domain=Q).rem(pol).rep.to_list(),mod,Q)
    def co(M):
        return np.array([[el(z) for z in line] for line in M.tolist()],dtype=object)
    zero,one=el(0),el(1)
    Z=lambda a,b:np.full((a,b),zero,dtype=object)
    def rr(M,stop=None):
        X=M.copy()
        piv=[]
        for j in range(X.shape[1] if stop is None else stop):
            r=len(piv)
            k=next((k for k in range(r,X.shape[0]) if not X[k,j].is_zero),None)
            if k is None:continue
            X[[r,k],:]=X[[k,r],:]
            X[r,j:]/=X[r,j]
            for i in range(X.shape[0]):
                if i!=r and not X[i,j].is_zero:X[i,j:]-=X[r,j:]*X[i,j]
            piv.append(j)
            if len(piv)==X.shape[0]:break
        return X,piv
    def leftker(M):
        X,piv=rr(M.T)
        f=[i for i in range(M.shape[0]) if i not in piv]
        N=Z(len(f),M.shape[0])
        for j,k in enumerate(f):
            N[j,k]=one
            for i,l in enumerate(piv):N[j,l]=-X[i,k]
        assert all(a.is_zero for a in (N@M).flat)
        return N
    h=co(s.Matrix([hh]))
    w0=np.hstack([h,h*el(sign)])@co(J)
    g=np.vstack([w0[:,:2],w0[:,4:6]])
    m=np.vstack([w0@co(MB[0][0][OUTER,:]),w0@co(MB[0][1][OUTER,:])])
    gt,piv=rr(np.column_stack([g,m]),2)
    assert piv==[0,1]
    beta=gt[:,2:]
    V=Z(4,16)
    V[0,OUTER]=w0[0]
    V[1,4]=V[2,5]=one
    H=np.vstack([co(A.row_join(B)),np.block([[h,Z(1,4)],[Z(1,4),h]])])
    target=-np.hstack([V@co(Hn[0][j])+np.vstack([Z(1,4),beta@co(Dlt[0][j]),Z(1,4)])
                       for j in (0,1)])
    S,piv=rr(np.column_stack([H.T,target.T]),8)
    assert len(piv)==7
    solution=Z(8,4)
    solution[piv,:]=S[:7,8:]
    assert all(z.is_zero for z in (H.T@solution-target.T).flat)
    V[:,6:12]=solution.T[:,:6]
    QTN=leftker(H)
    assert QTN.shape==(1,8)
    V[3,6:12]=QTN[0,:6]
    assert len(rr(V)[1])==4
    mism=[]
    for i in (0,1):
        blocks=[]
        for j in (0,1,2):
            if j==1:
                a=V[:,4:6] if i==0 else V[:,4:6]@co(mu)
                b=V@co(Bmat[i])
            else:
                k=j//2; off=12*k+2*i
                a=V[:,off:off+2]
                b=V@co(Hn[i][k])+np.vstack([Z(1,4),beta@co(Dlt[i][k]),Z(1,4)])
            assert all(z.is_zero for z in (b[:,:1]@h-b).flat)
            blocks.append(np.hstack([a,b[:,:1]]))
        C=np.vstack(blocks)
        assert len(rr(C)[1])==3
        mism.append(C)
    ker=leftker(np.hstack(mism))
    assert ker.shape==(7,12)
    return V,ker


def main():
    _,ph=read('p05_doublet_carrier_rank4_both_two_tn_present_signed_gate-20261202.json',
              '987c2825033a3c24dcd7fc38064b16f7ab065ec59e54218e1a99200c4d95e9a3')
    J=Bmat[0][OUTER,:].row_join(Bmat[1][OUTER,:]).inv()
    N=s.Matrix.hstack(*A.row_join(B).nullspace())
    p,ii=1433,542
    assert s.isprime(p) and ii*ii%p==p-1
    def scalar(a,sg):
        r,i=a.as_real_imag()
        def rat(q):
            n,d=map(int,q.as_numer_denom());return n*pow(d,-1,p)%p
        return (rat(r)+sg*ii*rat(i))%p
    def evalmat(M,r,sg):
        def f(v):
            z=0
            for c in v.to_list():z=(z*r+scalar(Q.to_sympy(c),sg))%p
            return z
        return s.Matrix(np.vectorize(f,otypes=[object])(M).tolist())
    def dm(M):return DomainMatrix.from_Matrix(M).convert_to(s.GF(p))
    old=[]
    g=G.to_Matrix()
    for side in sf:
        k=[u.extract(range(14),range(2,18)) for u in side['K']]
        old.append([[(g*(da(x)*side['Si']*y).to_Matrix()*g.conjugate().T).applyfunc(lambda a:scalar(a,1))
                     for y in k] for x in k])
    out=[]
    for sign in (1,-1):
        pol,hh=geometry(sign,J,N)
        V,ker=exact_plane(sign,pol,hh,J)
        polmod=s.Poly.from_list([scalar(a,1) for a in pol.all_coeffs()],t,modulus=p)
        roots=[r for r in range(p) if polmod.eval(r)%p==0]
        assert len(roots)==4
        checks=[]
        for r in roots:
            L=evalmat(V,r,1); R=evalmat(V,r,-1)
            K=evalmat(ker,r,1); Nb=evalmat(ker,r,-1)
            assert dm(K).rank()==dm(Nb).rank()==7
            gram=[s.BlockMatrix([[L*b*R.T for b in row] for row in side]).as_explicit()%p for side in old]
            D=K*(gram[0]-gram[1])*Nb.T%p
            _,cols=dm(D).rref()
            assert len(cols)>2
            _,rows=dm(D[:,list(cols[:3])].T).rref()
            det=int(dm(D.extract(rows,cols[:3])).det())%p
            assert det
            checks.append(dict(root=r,rank=dm(D).rank(),minor_rows=rows,minor_cols=cols[:3],minor_det=det))
        out.append(dict(sign=sign,quartic=str(pol.as_expr()),response=list(map(str,hh)),
                        kernel_dimension=7,specializations=checks))
    print(json.dumps(dict(signed_gate_sha256=ph,prime=p,i_image=ii,signs=out),indent=2))


if __name__=='__main__':
    main()
