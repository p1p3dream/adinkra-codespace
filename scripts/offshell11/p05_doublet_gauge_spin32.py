"""Literal signed +1 component gauge and transported external spin-3/2 witness."""
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
import sys


def stage(message):
    if "--progress" in sys.argv:
        print(message, file=sys.stderr, flush=True)
from sympy import QQ_I
from sympy.polys.matrices import DomainMatrix

from p05_six_hyper_slice import ROOT, bound, formats, join, zero, s, np, sparse, nz

I=s.I
AXES=(0,1,2,3,4,7)
MTR=tuple(combinations_with_replacement(range(11),2))
EXT={n:tuple(combinations(range(11),n)) for n in (1,2,3)}
CH=tuple(combinations_with_replacement(range(32),2))
Z=s.SparseMatrix.zeros
eye=s.SparseMatrix.eye
UNIT=eye(11)


def rank(M):
    return DomainMatrix.from_Matrix(s.SparseMatrix(M)).convert_to(QQ_I).rank()


def simp(M):
    return s.SparseMatrix(M.applyfunc(s.expand))


def tens(v):
    m=join(v)
    return s.SparseMatrix([m[list(x),:].det() for x in EXT[len(v)]])


def met(h):
    return s.SparseMatrix([h[a,b] for a,b in MTR])


def wedge(v,n):
    """v wedge from n-forms to (n+1)-forms, literal lexicographic coordinate order."""
    ii={t:k for k,t in enumerate(EXT[n])}
    return s.SparseMatrix(len(EXT[n+1]),len(EXT[n]),{
        (a,ii[t[:j]+t[j+1:]]):(-1)**j*v[i]
        for a,t in enumerate(EXT[n+1]) for j,i in enumerate(t) if v[i]})


def gauge(v):
    gh=s.SparseMatrix(66,11,lambda i,j:int(MTR[i][1]==j)*v[MTR[i][0]]+int(MTR[i][0]==j)*v[MTR[i][1]])
    return gh,wedge(v,2),s.kronecker_product(v,eye(32)),wedge(v,1)


def rows(U):
    return sorted({int(i) for i,j in U.todok()})


class Lift:
    def __init__(self,U):
        self.U=U
        self.rr=list(U.T.rref()[1])
        self.inv=U[self.rr,:].inv()
    def coordinates(self,y):
        v=simp(self.inv*y[self.rr,:])
        assert zero(self.U*v-y)
        return v


def lex_weight(t,V):
    return sum(V.weights[x] for x in t)


class Data:
    def __init__(self):
        a=np.frombuffer(bound('H1760MJ1').read_bytes(),dtype='i1',count=12*1024,offset=16392)
        *self.g,self.C=map(sparse,a.reshape(12,32,32))
        assert self.C==-self.g[0]
        J=[self.g[i]*self.g[i+1] for i in (5,7,9)]
        self.E=join((J[0]-J[1]).col_join(J[1]-J[2]).nullspace())
        assert self.E.shape==(32,8)
        h=(J[0]-J[2])/2
        sp={w:join((h-w*I*eye(32)).nullspace()) for w in range(-1,2)}
        assert [sp[w].cols for w in range(-1,2)]==[8,16,8]
        assert zero(h*self.E)
        e=lambda i:UNIT[:,i]
        vectors=[(e(j),0) for j in (0,1,2,3,4,7,8)]
        vectors += [(e(5)+I*e(6),1),(e(9)-I*e(10),1),
                    (e(5)-I*e(6),-1),(e(9)+I*e(10),-1)]
        self.v=[v for v,w in vectors]
        self.weights=[w for v,w in vectors]
        self.W=join(self.v[-4:-2])
        self.S=sp[1]
        self.L2=join([tens([self.v[i] for i in t]) for t in EXT[2] if lex_weight(t,self)==1])
        # The third reducibility domain is a scalar of weight zero, hence absent here.
        self.H=join([met(self.v[i]*self.v[j].T+self.v[j]*self.v[i].T)
                     for i,j in MTR if lex_weight((i,j),self)==1])
        self.A=join([tens([self.v[i] for i in t]) for t in EXT[3] if lex_weight(t,self)==1])
        self.B=s.SparseMatrix.diag(self.H,self.A)
        self.F=join([s.kronecker_product(v,sp[1-w]) for v,w in vectors if 1-w in sp])
        assert [U.cols for U in (self.W,self.L2,self.S,self.H,self.A,self.F)]==[2,14,8,14,44,88]
        self.basisB=Lift(self.B);self.basisF=Lift(self.F)
        self.basisG2=Lift(self.L2)
        self.b0=[i for i,t in enumerate(MTR+EXT[3]) if 0 in t]
        self.f0=list(range(32))
        x=bound('EQSUSYP1')
        K=np.memmap(x,dtype='<i2',offset=formats['EQSUSYP1']['arrays'][0]['offset'],mode='r',shape=(66,232,232))
        R=np.memmap(x,dtype='<i2',offset=formats['EQSUSYP1']['arrays'][1]['offset'],mode='r',shape=(11,352,352))
        br=rows(self.B); fr=rows(self.F)
        self.kb={t:sparse(K[MTR.index(t),:231,:231][:,br])*self.B[br,:]
                 for t in combinations_with_replacement(AXES,2)}
        self.kf={i:sparse(R[i][:,fr])*self.F[fr,:] for i in AXES}
        x=bound('QGAUGEP1')
        a=formats['QGAUGEP1']['arrays']
        fb=np.memmap(x,dtype='<i4',offset=a[1]['offset'],mode='r',shape=(11,32,352,231))
        bf=np.memmap(x,dtype='<i4',offset=a[0]['offset'],mode='r',shape=(32,231,352))
        self.fb=[];self.bf=[]
        for j in range(8):
            terms=[(i,int(c)) for (i,_),c in self.E[:,j].todok().items()]
            self.bf.append(self.basisB.coordinates(sparse(sum(c*bf[i][:,fr] for i,c in terms))*self.F[fr,:]))
            self.fb.append({k:self.basisF.coordinates(sparse(sum(c*fb[k,i][:,br] for i,c in terms))*self.B[br,:]/6)
                            for k in AXES})

    def gauge_coefficients(self):
        gb={};gf={};g2={};g3={}
        for k in AXES:
            h,a,f,d2=gauge(UNIT[:,k])
            gb[k]=self.basisB.coordinates(s.SparseMatrix.diag(h*self.W,a*self.L2))
            gf[k]=self.basisF.coordinates(f*self.S)
            g2[k]=d2*self.W
            self.basisG2.coordinates(g2[k])
            # The full scalar-to-one-form reducibility has neutral weight.
            g3[k]=UNIT[:,k]
        # All coefficients of the literal Euler annihilation and the signed exterior composition.
        for t in combinations_with_replacement(AXES,3):
            r=sum((self.kb[tuple(sorted(setlist(t,k)))]*gb[k] for k in sorted(set(t))),Z(231,16))
            assert zero(r)
        for a,b in combinations_with_replacement(AXES,2):
            directions=((a,b),) if a==b else ((a,b),(b,a))
            assert zero(sum((self.kf[i]*gf[j] for i,j in directions),Z(352,8)))
            assert zero(sum((wedge(UNIT[:,i],2)*g2[j] for i,j in directions),Z(165,2)))
            assert zero(sum((wedge(UNIT[:,i],1)*g3[j] for i,j in directions),Z(55,1)))
        return gb,gf,g2

    def bind_reducibility(self,g2):
        # GHSTHOM1 defines its vector-stage homotopy by
        # 11*(-4320 tr_a I - H2 d2_a) = e_a H3 for every coefficient.
        a=formats['GHSTHOM1']['arrays'];x=bound('GHSTHOM1')
        h2=np.memmap(x,dtype='<i4',offset=a[0]['offset'],mode='r',shape=(528,11,66))
        h3=np.memmap(x,dtype='<i8',offset=a[1]['offset'],mode='r',shape=(528,11))
        check=0; mutation=0
        for j,k in combinations_with_replacement(range(8),2):
            weights={}
            for (b,_),u in self.E[:,j].todok().items():
                for (c,_),v in self.E[:,k].todok().items():
                    idx=CH.index(tuple(sorted((b,c))))
                    weights[idx]=weights.get(idx,0)+int(u*v)
            u=sparse(sum(w*h2[n][:,11:] for n,w in weights.items()))
            z=sparse(sum(w*h3[n] for n,w in weights.items()).reshape(1,11))
            assert zero(z*self.W)
            for r in AXES:
                tr=(self.E[:,j].T*self.C*self.g[r]*self.E[:,k])[0]
                l=-4320*tr*self.W; d=u*g2[r]; h=UNIT[:,r]*z*self.W
                assert zero(11*(l-d)-h)
                mutation+=int(not zero(11*(l+d)-h));check+=1
        assert mutation
        return {'charge_pair_axis_checks':check,'wrong_reducibility_sign_detected':mutation}


def setlist(t,k):
    x=list(t);x.remove(k);return x


def moment(pairs,p):
    return sum((A*s.prod(p[i] for i in t) for t,A in pairs.items()), Z(*next(iter(pairs.values())).shape))


def linear(cs,p):
    return moment({(i,):A for i,A in cs.items()},p)


def transported_seed(D,p,key):
    z=UNIT[:,5]+I*UNIT[:,6]
    # Spatial rotation in (1,7), applied to the original z2 axis.
    y=(-p[7]*UNIT[:,1]+p[1]*UNIT[:,7])/p[0]+I*UNIT[:,8]
    w=UNIT[:,9]+I*UNIT[:,10]
    zz=[z,y,w]
    def form(i,j):
        return tens([zz[i],zz[(j+1)%3].conjugate(),zz[(j+2)%3].conjugate()])
    kind,i,j,conj=key
    if kind=='H':
        v=met(zz[i]*zz[j].T+zz[j]*zz[i].T).col_join(Z(165,1))
    else:
        v=Z(66,1).col_join(form(i,j)+form(j,i))
    if conj:v=v.conjugate()
    return D.basisB.coordinates(v)


class Fiber:
    def __init__(self,D,p,gb,gf,g2):
        self.D=D;self.p=p
        gB=linear(gb,p);gF=linear(gf,p);d2=linear(g2,p)
        rk=[rank(x) for x in (gB[:14,:2],gB[14:,2:],gF,d2)]
        assert rk==[2,12,8,2]
        assert zero(gB[14:,2:]*D.basisG2.coordinates(d2))
        assert rk[1]+rk[3]==D.L2.cols
        self.kb=moment(D.kb,p)
        self.kf=linear(D.kf,p)
        # Raw kernel dimensions and quotient dimensions are obtained from literal Euler arrays.
        kRanks=[rank(x) for x in (self.kb[:,:14],self.kb[:,14:],self.kf)]
        assert kRanks==[2,10,48]
        self.summary={'gauge_ranks_metric_form_spinor':rk[:3],'reducibility_ranks':[rk[3],0],
                      'literal_euler_ranks_metric_form_spinor':kRanks,'physical_dimensions_metric_form_spinor':[10,22,32]}
        self.redB,self.fullB=self.time_section(D.B,gB,D.b0)
        self.redF,self.fullF=self.time_section(D.F,gF,D.f0)
        self.fb=[self.redF*linear(v,p) for v in D.fb]
        self.bf=[self.redB*b for b in D.bf]
        assert all(zero(f*gB) for f in self.fb) and all(zero(b*gF) for b in self.bf)
        assert zero(self.kb*gB) and zero(self.kf*gF)
        slash=sum((D.g[i]*p[i] for i in AXES),Z(32,32))
        self.slash=slash
        assert zero(slash**2)
        vec=s.Matrix(p)
        i0=UNIT[:,0]
        vcur=s.SparseMatrix.vstack(*[s.kronecker_product((vec[0]*UNIT[:,i]-vec[i]*i0).T,eye(32))
                              for i in (2,3,4)])
        self.G=s.SparseMatrix.vstack(*D.g[2:5])
        assert self.G.T*self.G==3*eye(32)
        self.proj=3*eye(96)-self.G*self.G.T
        assert zero(self.G.T*self.proj) and self.proj**2==3*self.proj
        assert zero(vcur*D.F*gF) and self.proj*self.G==Z(96,32)
        self.cur=self.proj*vcur*self.fullF
        assert zero(self.G.T*self.cur)
        spin32_rank=rank(self.kf.col_join(self.cur))-rank(self.kf)
        assert spin32_rank==8
        self.summary['spin_3_2_projection_rank_on_waves']=spin32_rank

    @staticmethod
    def time_section(U,G,time):
        inds=list(G.rref()[1]); independent=G[:,inds]
        timeblock=(U*independent)[time,:]
        r=list(timeblock.T.rref()[1]); assert len(r)==len(inds)
        chosen=[time[i] for i in r]
        R=eye(U.cols)-independent*timeblock[r,:].inv()*U[chosen,:]
        assert zero((U*R)[time,:]) and zero(R*G) and R**2==R
        return simp(R),simp(U*R)

    def state(self,seed,chain):
        x=self.redB*seed
        assert zero(self.kb*x)
        for l,j in enumerate(chain):
            x=(self.fb if l%2==0 else self.bf)[j]*x
            assert zero((self.kf if l%2==0 else self.kb)*x)
        return simp(x)

    def normalized_seed(self,key):
        return transported_seed(self.D,self.p,key)

    def trace(self,x):
        y=self.fullF*x
        eta=[-1]+[1]*10
        assert zero(sum((eta[i]*self.D.g[i]*y[32*i:32*i+32,:] for i in range(11)),Z(32,1)))
        assert all(zero(self.slash*y[32*i:32*i+32,:]) for i in range(11))
        return nz(y)


def point(*entries):
    z=[0]*11
    for i,p in zip((0,1,7),entries):z[i]=s.Integer(p)
    return z


def symbolic_chain(D,key,chain,wrow):
    t=s.Symbol('t',real=True)
    p=[0]*11
    p[0],p[1],p[7]=1+t*t,1-t*t,2*t
    KB=moment(D.kb,p); KF=linear(D.kf,p)
    x=transported_seed(D,p,key)
    clear=lambda M:M.applyfunc(s.cancel)
    assert zero(clear(KB*x))
    for l,j in enumerate(chain):
        x=clear((D.bf[j] if l%2 else linear(D.fb[j],p))*x)
        assert zero(clear((KB if l%2 else KF)*x))
    # Use the raw chain, with no time projection. On screen 2,3,4
    # p_i=0, so p0 psi_i is the literal gauge-invariant curvature.
    G=s.SparseMatrix.vstack(*D.g[2:5])
    y=p[0]*(3*eye(96)-G*G.T)*(D.F*x)[64:160,:]
    assert zero(clear(G.T*y))
    exact=s.factor(y[wrow])
    assert s.cancel(exact-4*p[0]*p[7]*(p[0]-p[1]))==0
    return exact,t


def main():
    D=Data(); stage("literal sector loaded")
    gb,gf,g2=D.gauge_coefficients(); stage("gauge coefficients verified")
    ghost=D.bind_reducibility(g2); stage("reducibility verified")
    nonnull=[rank(x) for x in (D.kb[(0,0)][:,:14],D.kb[(0,0)][:,14:],D.kf[0])]
    assert nonnull==[12,32,80]
    seeds=[(k,i,j,c) for k in ('H','A') for i,j,c in ((0,1,False),(1,2,True))]
    primary=Fiber(D,point(5,3,4),gb,gf,g2)
    stage("primary sector verified")
    holdout=Fiber(D,point(13,5,-12),gb,gf,g2)
    stage("holdout sector verified")
    z={key:primary.normalized_seed(key) for key in seeds}
    assert rank(join(list(z.values())))==4
    test_first=[primary.cur*primary.state(x,(j,)) for x in z.values() for j in range(8)]
    assert all(zero(v) for v in test_first)
    # Freeze the first witness from the primary point before testing the holdout.
    def find_chain():
        for key,x in z.items():
            for chain in product(range(8),repeat=3):
                if len(set(chain))!=3:continue
                y=primary.state(x,chain)
                r=simp(primary.cur*y)
                if not zero(r):
                    return key,chain,next(i for (i,j),v in sorted(r.todok().items()) if v)
        assert False
    key,chain,wrow=find_chain(); stage("curvature detector locked")
    exact,t=symbolic_chain(D,key,chain,wrow)
    out=[]
    for label,F,at,scale in (('primary',primary,s.Rational(1,2),4),
                             ('holdout',holdout,-s.Rational(2,3),9)):
        seed=F.normalized_seed(key)
        x=F.state(seed,chain)
        y=simp(F.cur*x)
        assert y[wrow] and zero(F.G.T*y)
        assert y[wrow]==scale**3*exact.subs(t,at)
        # The same last charge gives back the nonzero even partner with
        # the literal charge-square factor, including the sign and scale.
        before=F.state(seed,chain[:-1])
        last=D.E[:,chain[-1]]
        scalar=(last.T*D.C*F.slash*last)[0]
        back=F.bf[chain[-1]]*x
        assert scalar and zero(back-scalar*before)
        prefixes=[]
        for k in range(len(chain)+1):
            state=F.state(seed,chain[:k])
            rep=(F.fullF if k%2 else F.fullB)*state
            prefixes.append(nz(rep))
        out.append({'name':label,'momentum_covector':list(map(int,F.p)),**F.summary,
                    'temporal_gauge_prefix_states_sparse':prefixes,
                    'literal_charge_square_return_coefficient':str(scalar),
                    'endpoint_gamma_trace_and_slash_zero':bool(F.trace(x)),
                    'three_times_projected_curl_nonzero_entries':nz(y),
                    'locked_detector_value':str(y[wrow])})
    print(json.dumps(dict(schema='p05-signed-doublet-spin32-gauge-witness-v1',
        inputs={k:formats[k]['sha256'] for k in ('H1760MJ1','EQSUSYP1','QGAUGEP1','GHSTHOM1')},
        momentum_axes=AXES,gauge_coefficients_bound_to_literal_Euler=[56,21],
        nonnull_e0_literal_Euler_ranks_metric_form_spinor=nonnull,
        raw_metric_form_spinor=[14,44,88],reducibility_homotopy=ghost,
        original_transport_seed=key,charge_chain_applied_left_to_right=list(chain),
        one_step_controls=len(test_first),screen_axes=[2,3,4],
        locked_detector={'axis':2+wrow//32,'spinor_row_zero_based':wrow%32,'full_screen_row':wrow},
        exact_null_curve_detector={'curve':'p0=1+t^2, p1=1-t^2, p7=2t',
                                   'detector':str(exact),'homogeneous':'4*p0*p7*(p0-p1)'},
        provenance='actual QGAUGEP1 BF and six_FB/6, unrescaled labels E[:,j]',
        cases=out),indent=2))

if __name__=='__main__':main()
