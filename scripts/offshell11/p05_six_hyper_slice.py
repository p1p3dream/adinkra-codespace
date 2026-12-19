"""Project the archived h,A,psi laws onto the physical SU(3) six at p=(1,1,0,...)."""
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import numpy as np
import sympy as s
from sympy import I

ROOT=Path(__file__).resolve().parents[2]
formats=json.loads((ROOT/'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']
def bound(name):
    r=formats[name]; p=ROOT/r['path']
    with p.open('rb') as f:
        h=sha256()
        for b in iter(lambda:f.read(2**20),b''): h.update(b)
    assert h.hexdigest()==r['sha256']
    return p
def sparse(a):
    return s.SparseMatrix(*a.shape,{(int(i),int(j)):int(a[i,j]) for i,j in zip(*np.nonzero(a))})
def join(vs):return s.SparseMatrix.hstack(*vs)
def zero(m):return not any(s.expand(x) for x in m.todok().values())
def independent(b):
    return b[:,list(b.rref()[1])]
def coordinates(b,v):
    rr=list(b.T.rref()[1]); x=(b[rr,:].inv()*v[rr,:]).applyfunc(s.expand)
    assert zero(b*x-v)
    return x
def serial(m):return [[str(s.expand(x)) for x in row] for row in m.tolist()]
def nz(m):return [[int(i),str(s.expand(x))] for (i,_),x in sorted(m.todok().items()) if s.expand(x)]
def main():
    basis=bound('H1760MJ1').read_bytes(); p=bound('QGAUGEP1')
    g,c0=np.frombuffer(basis,dtype='i1',count=12*1024,offset=16392).reshape(12,32,32)[:11],np.frombuffer(basis,dtype='i1',count=1024,offset=16392+11*1024).reshape(32,32)
    g=list(map(sparse,g)); c=sparse(c0); assert c==-g[0]
    j=[g[i]*g[i+1] for i in (5,7,9)]
    E=join((j[0]-j[1]).col_join(j[1]-j[2]).nullspace())
    # The zero SU(3) torus weight in the Spin(6) Dirac spinor consists of its two singlets.
    assert E.shape==(32,8)
    q=formats['QGAUGEP1']['arrays']
    bf=np.memmap(p,mode='r',dtype='<i4',offset=q[0]['offset'],shape=(32,231,352))
    fb=np.memmap(p,mode='r',dtype='<i4',offset=q[1]['offset'],shape=(11,32,352,231))
    B=[]; F=[]; tilt=[]
    for u in range(8):
        e=E[:,u]; terms=[(i,int(x)) for (i,_),x in e.todok().items()]
        assert all(x==int(x) for x in e)
        B.append(sparse(sum(w*bf[i] for i,w in terms)))
        F.append(sparse(sum(w*(fb[0,i]+fb[1,i]) for i,w in terms))/6)
        tilt.append(sparse(sum(w*fb[7,i] for i,w in terms))/6)
    sym=list(combinations_with_replacement(range(11),2)); tri=list(combinations(range(11),3))
    def vector(i,phase):
        v=s.zeros(11,1);v[i]=1;v[i+1]=phase;return v
    u=vector(5,I); V=join([u,vector(7,-I),vector(9,-I)])
    h=s.SparseMatrix(231,1,{(k,0):u[i]*u[j] for k,(i,j) in enumerate(sym) if u[i]*u[j]})
    a=s.SparseMatrix(231,1,{(66+k,0):V[list(t),:].det() for k,t in enumerate(tri) if all(i>=5 for i in t)})
    H=join([h,a]); assert H.rank()==2
    # Use representatives with psi_0=0. At these weights BF and FB need no compensator.
    fs=join([op*H for op in F]); S=independent(fs)
    assert S.shape==(352,2) and zero(S[:64,:])
    slash=g[0]+g[1]
    assert zero(sum((g[i]*S[32*i:32*i+32,:] for i in range(11)),s.SparseMatrix.zeros(32,2)))
    assert all(zero(slash*S[32*i:32*i+32,:]) for i in range(11))
    par=s.diag(1,1,-1,-1); qs=[]
    for b,f in zip(B,F):
        z=s.SparseMatrix.zeros(2)
        qs.append(z.row_join(coordinates(H,b*S)).col_join(coordinates(S,f*H).row_join(z)))
    gram=E.T*c*slash*E
    assert gram.rank()==4 and all(zero(x*par+par*x) for x in qs)
    assert all(zero(x*y+y*x-2*gram[i,j]*s.eye(4)) for i,x in enumerate(qs) for j,y in enumerate(qs))
    assert all(zero(sum((v[i]*qs[i] for i in range(8)),s.zeros(4))) for v in gram.nullspace())
    # Independent five-dimensional off-shell polar realization using these actual
    # eight spinor labels. Odd first-order operators (a,b) = a*d_theta+b*theta
    # have bracket a.T*b'+b.T*a'. Check coefficients of each independent momentum.
    J=coordinates(E,j[0]*E); K=coordinates(E,g[5]*g[7]*g[9]*E)
    assert J**2==K**2==-s.eye(8) and J*K+K*J==s.zeros(8)
    L=join((J-I*s.eye(8)).nullspace()); KL=K*L
    assert L.shape==(8,4) and L.row_join(KL).rank()==8
    for axis in range(5):
        M=E.T*c*g[axis]*E
        assert M.T==M
        # Q=(Id,M), D=(Id,-M). Analytic D's use L+w*KL:
        # {Q,Q}=2M; {Q,D}=0; all three coefficients of {analytic D,analytic D}=0.
        Q=s.eye(8).col_join(M); An=L.col_join(-M*L); Bn=KL.col_join(-M*KL)
        def bracket(x,y):return (x[:8,:].T*y[8:,:]+x[8:,:].T*y[:8,:]).applyfunc(s.expand)
        assert zero(bracket(Q,Q)-2*M) and zero(bracket(Q,An)) and zero(bracket(Q,Bn))
        assert zero(bracket(An,An)) and zero(bracket(An,Bn)+bracket(Bn,An)) and zero(bracket(Bn,Bn))
    # Projective off-shell representation only; no pre-existing 11D auxiliary identification.
    # Cross-check real structure on the conjugate highest-weight line.
    assert all(zero(f*H.conjugate()-S.conjugate()*x[2:,:2].conjugate()) and
               zero(b*S.conjugate()-H.conjugate()*x[:2,2:].conjugate()) for b,f,x in zip(B,F,qs))
    # Canonical two-oscillator hypermultiplet. Vacuum=h. The top state fixes the
    # relative three-form coefficient in the archived component normalization.
    U=[(qs[0]+I*qs[3])/2,(qs[1]-I*qs[2])/2]
    D=[(qs[0]-I*qs[3])/16,(qs[1]+I*qs[2])/16]
    vac=s.eye(4)[:,0]
    assert all(zero(x*vac) for x in D)
    for i in range(2):
        for j2 in range(2):
            assert zero(U[i]*U[j2]+U[j2]*U[i]) and zero(D[i]*D[j2]+D[j2]*D[i])
            assert zero(D[i]*U[j2]+U[j2]*D[i]-int(i==j2)*s.eye(4))
    frame=join([vac,U[0]*U[1]*vac,U[0]*vac,U[1]*vac])
    assert frame.det()!=0 and frame[:,1]==-4*s.eye(4)[:,1]
    # Keeping p null exactly when the omitted momentum is switched on.
    t=s.symbols('t', real=True)
    moved=(1+t*t)*g[0]+(1-t*t)*g[1]+2*t*g[7]
    fullgram=(E.T*c*moved*E).applyfunc(s.expand)
    assert fullgram==s.diag(*([8]*4+[8*t**2]*4))
    # Independent sign mutation in flux FB only.
    flip=s.diag(1,-1,1,1)
    bad=[x*flip for x in qs]
    mutation=sum(not zero(x*y+y*x-2*gram[i,j]*s.eye(4)) for i,x in enumerate(bad) for j,y in enumerate(bad) if i<=j)
    assert mutation>0
    # A first transverse momentum derivative on the metric. h stays transverse and
    # traceless to first order; d(psi curvature)_0i is gauge invariant, even at tilted p.
    tangent=[t*h for t in tilt]
    assert all(zero(v[:32,:]) for v in tangent)
    idx=next(i for i,v in enumerate(tangent) if zero(F[i]*h) and not zero(v))
    leak=tangent[idx]
    assert S.row_join(leak).rank()==3
    # Choose a charge which annihilates h before the tilt. Its derivative is itself
    # an ordinary, nonzero physical gravitino at the reference momentum.
    assert gram[:,idx]==s.zeros(8,1) and zero(slash*leak[160:192,:])
    def joint_cartan(start):
        v=s.SparseMatrix.zeros(11);v[start,start+1]=1;v[start+1,start]=-1
        return s.kronecker_product(v,s.eye(32))+s.kronecker_product(s.eye(11),g[start]*g[start+1]/2)
    Jv=[joint_cartan(x) for x in (5,7,9)]
    assert zero((Jv[0]-Jv[1])*leak-I*leak) and zero((Jv[1]-Jv[2])*leak-I*leak)
    assert zero(sum((g[i]*leak[32*i:32*i+32,:] for i in range(11)),s.SparseMatrix.zeros(32,1)))
    # Identify the outgoing fermion against BOTH ordinary adjoint bosons, with
    # their unit-component conventions fixed first. Transverse psi is gauge invariant.
    w3=vector(9,-I); sig=u*w3.T+w3*u.T
    sigma=s.SparseMatrix(231,1,{(k,0):sig[a,b] for k,(a,b) in enumerate(sym)})
    ve=s.zeros(11,1);ve[2]=1
    wv=join([ve,u,w3])
    av=s.SparseMatrix(231,1,{(66+k,0):wv[list(t),:].det() for k,t in enumerate(tri) if 2 in t})
    def from_boson(col):return join([(f*col)[64:,:] for f in F])
    mSig,mVec=from_boson(sigma),from_boson(av); witness=leak[64:,:]
    def adapter(m):
        piv=list(m.rref()[1])
        return {'charge_indices':piv,'coefficients':serial(coordinates(m[:,piv],witness).T)[0]}
    adjoint={'metric':adapter(mSig),'threeform_vector_axis2':adapter(mVec)}
    assert zero(E.T*c*g[7]*E)
    # At the tilted momentum the curve changes the spinor kernel itself.
    assert all(zero(slash*v[32*k:32*k+32,:]+g[7]*(F[r]*h)[32*k:32*k+32,:])
               for r,v in enumerate(tangent) for k in range(11))
    print(json.dumps(dict(schema='p05-physical-six-hyper-v1',
        archived_array_hashes={k:formats[k]['sha256'] for k in ['QGAUGEP1','H1760MJ1']},
        charge_basis=[nz(E[:,i]) for i in range(8)],fermion_basis=[nz(S[:,i]) for i in range(2)],
        real_label_gram=serial(gram),supercharges=[serial(x) for x in qs],
        polar_off_shell={'independent_5d_momentum_coefficients':5,'odd_labels':8,'analytic_rank':4,
            'analytic_pencil_L':serial(L),'analytic_pencil_KL':serial(KL)},
        two_oscillator_frame=serial(frame),exact_tilt_gram_diagonal=[str(x) for x in fullgram.diagonal()],
        restricted_gram_rank=gram.rank(),boson_and_fermion_multiplicities=[2,2],
        checked_ordered_pairs=64,wrong_flux_unordered_failures=mutation,
        transverse_derivative=dict(axis=7,charge=idx,curvature_0i_flattened=nz(leak),
            augmented_spinor_rank=3,cartan_weight=[1,1],matched_adjoint_arrows=adjoint,su3_channel='adjoint 8; reference-radical charge',internal_translation_pairing='zero for the eight singlet labels')),indent=2))
if __name__=='__main__':main()
