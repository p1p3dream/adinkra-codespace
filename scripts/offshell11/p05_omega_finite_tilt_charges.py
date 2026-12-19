"""Symbolic null-plane charge comparison on one complex highest-weight root."""
import json
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product

from p05_six_hyper_slice import ROOT, bound, formats, np, s, sparse, join, zero, coordinates, serial
from p05_omega_native_charge_anchor import Frame, add, derivative, flatten, theta_row
from p05_omega_first_fermion import form, moment, wedge

I=s.I
AXES=(0,1,2,3,4,7)
EYE=s.eye(8)
CUBIC=tuple(k for k in range(16) if k.bit_count()==3)


def one_rows(a):
    return s.Matrix([a.get(1<<i,0) for i in range(4)])


def half_project(terms):
    """Project u+u-u- onto the doublet, not by evaluation on one harmonic."""
    out=[{} for _ in range(2)]
    for k,i,j,l in product(range(2),repeat=4):
        m=moment((('+',k),('+',i),('-',j),('-',l)))
        # Invert <u_k^+ u_n^-> = eps_kn/2.
        add(out[1-k],terms(i,j,l),2*(1-2*k)*m)
    return out


class Native:
    def __init__(self):
        self.F=Frame()
        self.j=form(self.F.J)
        self.cubic=[wedge(self.j,{1<<i:4}) for i in range(4)]
        U=join([s.Matrix([x.get(k,0) for k in CUBIC]) for x in self.cubic])
        self.undo=s.diag(U.inv(),U.inv())
        self.degree2=join([s.Matrix([x.get(k,0) for k in range(16) if k.bit_count()==2])
                          for x in [form(-g) for g in self.F.B]+[form(I*self.F.J)]])
        assert self.degree2.shape==(6,6) and self.degree2.det()!=0
        self.undo2=self.degree2.inv()

    def coordinates_even(self,x):
        v2={}
        for j in range(5):add(v2,form(-self.F.B[j]),x[j])
        add(v2,self.j,I*I*x[6])  # varphi=i sigma, V_2=i theta^2 varphi
        t=s.Matrix([[x[8],I*x[9]],[I*x[9],x[7]]])
        return x[5],t,v2

    def native_bf(self,j,x,*,wz=True,auxiliary_sign=1):
        """Boson to fermion. q is derivative coefficient, not charge label."""
        c=EYE[:,j]
        r,v=self.F.rs(c)
        b,t,v2=self.coordinates_even(x)
        m=[theta_row(2*u.T*self.F.p) for u in r]
        # B_2=-T(t u-u-); T is -theta^T B(p) theta.
        b2=form(self.F.p)
        db2=[derivative(b2,u) for u in v]
        # Q B_0 includes u^- u^+ u^-; Q B_2 includes u^+ u^- u^-.
        def terms(i,k,l):
            out={}
            add(out,m[k],t[i,l])
            add(out,db2[i],t[k,l])
            return out
        lo=half_project(terms)
        for i in range(2):
            add(lo[i],m[i],b)
            # V_1 compensation is alpha_1=-d_v V_2 u^-.
            if wz:add(lo[i],derivative(v2,v[i]),-self.q)
        hi=self.F.response_from_V2(c,v2) if wz else [wedge(a,v2) for a in m]
        aux=self.F.auxiliary_response(c,t)
        for i in range(2):add(hi[i],aux[i],auxiliary_sign*self.q)
        return (one_rows(lo[0])/2).col_join(one_rows(lo[1])/2).col_join(self.undo*flatten(hi))

    def native_fb(self,j,y):
        """Fermion to boson. WZ restoration at V_2 is harmonic projection."""
        _,v=self.F.rs(EYE[:,j])
        x=s.Matrix(2,2,lambda i,k:2*(v[i].T*y[4*k:4*k+4,:])[0])
        b=(x[0,1]-x[1,0])/2
        t=(x+x.T)/2
        v2={}
        for i,k,l in product(range(2),range(2),range(4)):
            add(v2,derivative(self.cubic[l],v[i]),
                moment((('+',i),('-',k)))*y[8+4*k+l])
        c=self.undo2*s.Matrix([v2.get(k,0) for k in range(16) if k.bit_count()==2])
        # Removing the nonsinglet V_2 uses alpha_2, which cannot change B_0.
        return c[:5,:].col_join(s.Matrix([b,c[5]/I,t[1,1],t[0,0],t[0,1]/I]))


class Ordinary:
    def __init__(self,F):
        self.g=list(map(sparse,np.frombuffer(bound('H1760MJ1').read_bytes(),dtype='i1',count=12*1024,offset=16392).reshape(12,32,32)))
        e=s.eye(11); z=e[:,5]+I*e[:,6]; w=e[:,9]-I*e[:,10]
        spin=join(((self.g[5]*self.g[6]-self.g[9]*self.g[10])/2-I*s.eye(32)).nullspace())
        self.U=s.kronecker_product(z.row_join(w),spin)
        assert self.U.shape==(352,16)
        assert zero(sum((self.g[m]*self.U[32*m:32*m+32,:] for m in range(11)),s.zeros(32,16)))
        assert all(zero(self.U[32*m:32*m+32,:]) for m in AXES)
        pairs=list(combinations_with_replacement(range(11),2))
        triples=list(combinations(range(11),3))
        def met(h):return s.SparseMatrix([h[a,b] for a,b in pairs]+[0]*165)
        def vec(axis):
            m=join([e[:,axis],z,w])
            return s.SparseMatrix([0]*66+[m[list(t),:].det() for t in triples])
        self.S=join([vec(a) for a in AXES]+[met(z*w.T+w*z.T),met(z*z.T),met(w*w.T),vec(8)])
        assert self.S.rank()==10
        a=formats['QGAUGEP1']['arrays']; path=bound('QGAUGEP1')
        raw_f=np.memmap(path,dtype='<i4',mode='r',offset=a[1]['offset'],shape=(11,32,352,231))
        raw_b=np.memmap(path,dtype='<i4',mode='r',offset=a[0]['offset'],shape=(32,231,352))
        sr=sorted({i for i,j in self.S.todok()}); ur=sorted({i for i,j in self.U.todok()})
        ss=self.S[sr,:]; uu=self.U[ur,:]
        self.f=[]; self.b=[]
        for j in range(8):
            labs=[(i,int(x)) for (i,_),x in F.E[:,j].todok().items()]
            af=[]
            for m in AXES:
                y=sparse(sum(c*raw_f[m,i][:,sr] for i,c in labs))*ss/6
                af.append(coordinates(self.U,y))
            self.f.append(af)
            y=sparse(sum(c*raw_b[i][:,ur] for i,c in labs))*uu
            self.b.append(coordinates(self.S,y))

    def lock_fermions(self,N):
        """Exact same untilted inputs, pivot rule and holdout as the archived map."""
        def states(ax,sg,vector):
            N.F.p=N.F.B[0]+sg*N.F.B[ax]; N.q=0
            os=[]; ns=[]
            for i,j in product((5,vector),range(8)):
                os.append((self.f[j][0]+sg*self.f[j][ax])[:,i])
                # Literal coordinates used by the archived calibration.
                if i==5:
                    r,_=N.F.rs(EYE[:,j])
                    ell=s.Matrix.vstack(*[(a.T*N.F.p).T for a in r])
                    u=ell.col_join(s.zeros(8,1))
                else:
                    psi=N.undo*flatten(N.F.vector_response(EYE[:,j],vector))
                    u=s.zeros(8,1).col_join(psi)
                assert zero(u-N.native_bf(j,s.eye(10)[:,i]))
                ns.append(u)
            return join(ns),join(os)
        n1,o1=states(1,1,2); n2,o2=states(1,-1,2)
        x=n1.row_join(n2);y=o1.row_join(o2)
        cols=list(x.rref()[1]); assert len(cols)==16
        T=y[:,cols]*x[:,cols].inv()
        assert T.rank()==16 and zero(T*x-y)
        nh,oh=states(2,1,3)
        assert zero(T*nh-oh)
        return T


def main():
    N=Native(); O=Ordinary(N.F); T=O.lock_fermions(N)
    p=s.symbols('p0:5')+(s.Symbol('p7'),); N.q=p[-1]
    N.F.p=sum((b*x for b,x in zip(N.F.B,p)),s.zeros(4))
    P=s.Matrix(p)
    D=sum((g.T*x for g,x in zip(N.F.G,p)),s.zeros(4))
    D=s.diag(D,D)
    delta=-p[0]**2+sum(x*x for x in p[1:])
    reduce=lambda f:s.rem(s.expand(f),delta,p[0]).expand()
    Jp=s.diag(-1,1,1,1,1,1)
    G=P.col_join(s.zeros(4,1))
    L=(N.q*s.eye(5)).row_join(-P[:5,:]).row_join(s.zeros(5,4)).col_join(
        s.zeros(4,6).row_join(s.eye(4)))
    assert zero(L*G)
    B=join([p[0]*s.eye(10)[:,i]+p[i]*s.eye(10)[:,0] for i in range(1,5)]
           +[s.eye(10)[:,i] for i in range(6,10)])
    assert zero((Jp*P).T*B[:6,:])
    F=(N.q*s.eye(8)).col_join(I*D)
    D0=(-I*D).row_join(N.q*s.eye(8)).col_join((N.q*s.eye(8)).row_join(I*D))
    assert zero((D0*F).applyfunc(reduce))
    fact=lambda m:m.applyfunc(reduce)
    count=lambda m:sum(bool(s.expand(x)) for x in m.todok().values())
    detB=s.det(B[[1,2,3,4,6,7,8,9],:])
    assert detB==p[0]**4 and F[:8,:].det()==N.q**8
    # The axial b7=0 section sends an arbitrary even class to the
    # representative with a_m=(q a_m-p_m b7)/q.
    transverse=(Jp*P)[:5,:].T*L[:5,:]
    rep=[]; raw=[]; mutations=[]; fops=[]; bops=[]
    for j in range(8):
        proposed_f=join([N.native_bf(j,s.eye(10)[:,i]) for i in range(10)])
        proposed_b=join([N.native_fb(j,s.eye(16)[:,i]) for i in range(16)])
        target_f=sum((a*b for a,b in zip(O.f[j],p)),s.zeros(16,10))
        target_b=O.b[j]
        assert zero(proposed_f*G) and zero(target_f*G)
        assert zero(fact(D0*proposed_f*B))
        assert zero(fact(transverse*proposed_b*F))
        fops.append(proposed_f)
        bops.append(proposed_b)
        rr_f=fact((T*proposed_f-target_f)*B)
        rr_b=fact(L*(proposed_b-target_b*T)*F)
        assert zero(rr_f) and zero(rr_b), (j,list(rr_f.todok().items())[:1],list(rr_b.todok().items())[:1])
        rep.append([count(rr_f),count(rr_b)])
        raw.append([count(T*proposed_f-target_f),count(proposed_b-target_b*T),
                    count(L*(proposed_b-target_b*T))])
        assert raw[-1]==[0,0,0]
        dropped=join([N.native_bf(j,s.eye(10)[:,i],wz=False) for i in range(10)])
        wrong=join([N.native_bf(j,s.eye(10)[:,i],auxiliary_sign=-1) for i in range(10)])
        mutations.append([count(fact((T*dropped-target_f)*B)),
                          count(fact((T*wrong-target_f)*B))])
    assert any(a for a,b in mutations) and any(b for a,b in mutations)
    # Optional comparison to the physical algebra needs no additional
    # archive: take the current charge Gram in the fixed literal frame.
    gram=N.F.E.T*(-O.g[0])*sum((x*O.g[a] for a,x in zip(AXES,p)),s.zeros(32))*N.F.E
    for j,k in combinations_with_replacement(range(8),2):
        g=2*gram[j,k]
        assert zero(fact(L*(bops[j]*fops[k]+bops[k]*fops[j]-g*s.eye(10))*B))
        assert zero(fact((fops[j]*bops[k]+fops[k]*bops[j]-g*s.eye(16))*F))
    # Literal equality of individual reduced arrows does not turn
    # the reduced fields into an off-shell representation.
    test=dict(zip(p,map(s.Rational,[1,0,0,0,0,'1/2'])))
    assert delta.subs(test)==-s.Rational(3,4) and gram[0,0].subs(test)!=0
    off_shell_fermion_defect=(2*fops[0]*bops[0]-2*gram[0,0]*s.eye(16)).subs(test).rank()
    assert off_shell_fermion_defect>0
    base=ROOT/'docs/11d-offshell-work/P05'
    binds={
        'six-root-fermion-equations-20261202.json':'2adb1ae4b3f6ae00fbe7275f428d63fc1bb46e06c47ae550ad8aa5bb55442262',
        'p05_omega_quadratic_wave-20261202.json':'16d30813e89dd28f384082722b2bcffc4de055d97aac78fc141b088c86c808e4',
        'six-auxiliary-panel-20261202.json':'6b770d8b4ed1b8014c0ed1bf90be8601bd5ee7574a65d3430c898d3af2d782dc',
    }
    assert all(sha256((base/n).read_bytes()).hexdigest()==digest for n,digest in binds.items())
    print(json.dumps(dict(schema='p05-highest-root-finite-tilt-arrows-v1',axes=AXES,locked_inputs=binds,
        archive_input_sha256={k:formats[k]['sha256'] for k in ('QGAUGEP1','H1760MJ1')},
        locked_constant_fermion_map_rank=16,locked_constant_fermion_map=serial(T),
        null_relation=str(delta),source_minor_boson=str(detB),source_minor_fermion=str(F[:8,:].det()),
        residue_column_counts=[8,8],physical_residual_nonzero_entry_counts=rep,
        blocks_in_physical_residual=['B_to_F','F_to_B_mod_actual_gauge'],
        raw_polynomial_residual_nonzero_entry_counts=raw,
        blocks_in_raw_residual=['B_to_F','F_to_B','F_to_B_mod_actual_gauge_without_wave_restriction'],
        mutation_nonzero_polynomial_entries=mutations,mutations=['omit_WZ_degree_one_compensation','negate_X_qt'],
        preserves_both_wave_kernels=True,pure_gauge_boson_annihilated=True,no_fermion_gauge_on_weight=True,
        physical_clifford_anticommutators_checked_per_parity=36,
        nonnull_reduced_Q0_anticommutator_defect={'P':[1,0,0,0,0,'1/2'],'fermion_rank':off_shell_fermion_defect},
        scope='all eight charges and both literal reduced arrows on one complex highest-weight root; algebra tested on the real six-axis null cone with p7 nonzero'),
        indent=2))

if __name__=='__main__':main()
