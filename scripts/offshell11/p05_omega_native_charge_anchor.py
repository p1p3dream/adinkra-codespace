#!/usr/bin/env python3
"""Native omega descendant; fix the analytic frame without a mixed target."""
import argparse
import json
from itertools import combinations, product
from hashlib import sha256

from p05_six_hyper_slice import ROOT, bound, coordinates, formats, join, np, s, sparse, zero
from p05_omega_first_fermion import form, moment, wedge

I=s.I
eps=s.Matrix([[0,1],[-1,0]])


def add(dst, src, c=1):
    for a,b in src.items():
        x=s.expand(dst.get(a,0)+c*b)
        if x:dst[a]=x
        elif a in dst:del dst[a]


def derive(P,i):
    return {a^(1<<i):(-1)**(a&((1<<i)-1)).bit_count()*c
            for a,c in P.items() if a>>i&1}


def derivative(P, x):
    out={}
    for i,c in enumerate(x):add(out,derive(P,i),c)
    return out


def theta_row(x):
    return {1<<i:c for i,c in enumerate(x) if c}


class Frame:
    def __init__(self, change=None):
        raw=np.frombuffer(bound('H1760MJ1').read_bytes(),dtype='i1',count=12*1024,offset=16392).reshape(12,32,32)
        gm=list(map(sparse,raw[:11]));C=sparse(raw[11])
        assert C==-gm[0]
        T=[gm[i]*gm[i+1] for i in (5,7,9)]
        E=join((T[0]-T[1]).col_join(T[1]-T[2]).nullspace())
        self.E=E
        J=coordinates(E,T[0]*E);K=coordinates(E,gm[5]*gm[7]*gm[9]*E)
        L=join((J-I*s.eye(8)).nullspace())
        if change is not None:L=L*change
        F=L.row_join(K*L);self.F=F
        assert F.det()!=0
        G=[coordinates(E,m*E) for m in gm[:5]]
        M=[E.T*C*m*E for m in gm[:5]]
        self.B=[]
        self.G=[]
        for m,a in zip(M,G):
            z=F.T*m*F
            b=z[:4,4:]
            assert b.T==-b and z==s.kronecker_product(eps,b)
            self.B.append(b)
            aa=coordinates(F,J*a*F)
            assert aa==s.diag(aa[:4,:4],aa[:4,:4])
            self.G.append(aa[:4,:4])
        # 5D convention in Kuzenko-Linch A.1 (opposite sign to the old
        # eleven-dimensional gamma arrays), and A.2 volume orientation.
        for a,b in product(range(5),repeat=2):
            want=(2 if a==0 else -2)*s.eye(4) if a==b else s.zeros(4)
            assert self.G[a]*self.G[b]+self.G[b]*self.G[a]==want
        vol=s.prod(self.G,start=s.eye(4))
        assert vol in (s.eye(4),-s.eye(4))
        if vol==-s.eye(4):self.G=[-x for x in self.G]
        self.J=(self.B[0]*self.G[0].inv())/I
        assert self.J.T==-self.J and self.J.det()!=0
        assert all(I*self.J*m==b for m,b in zip(self.G,self.B))
        self.p=self.B[0]+self.B[1]
        assert self.p.rank()==2 and wedge(form(self.p),form(self.p))=={}
        self.theta4=wedge(form(self.J),form(self.J))
        assert set(self.theta4)=={15}

    def rs(self,c):
        x=self.F.inv()*c
        v,w=x[:4,:],x[4:,:]
        return [-w,v],[w,-v]

    def double_b(self,c,d):
        # Q_d Q_c b|_0 = 2 r_c^T B(k) s_d, times the harmonics.
        r,_=self.rs(c);_,v=self.rs(d)
        return s.Matrix(2,2,lambda a,b:s.expand(2*(r[b].T*self.p*v[a])[0]))

    def response_from_V2(self,c,V2):
        dharm=form(-self.p)
        r,v=self.rs(c)
        out=[]
        for b in range(2):
            # Q V has a theta^1 term. A unique minimal-harmonic
            # theta^1 gauge parameter cancels it under partial++.
            compens=derivative(V2,v[b])
            P=wedge(theta_row(2*r[b].T*self.p),V2)
            add(P,wedge(dharm,compens),-1)
            out.append(P)
        return out

    def vector_response(self,c,axis):
        # Delta V_2 under the residual real gauge is -theta^T B(k) theta.
        # This fixes the vector potential sign without any fermion fit.
        return self.response_from_V2(c,form(-self.B[axis]))

    def scalar_response(self,c):
        return self.response_from_V2(c,form(I*self.J))

    def auxiliary_response(self,c,t):
        # The 1/4 K_V X^2 term and +1/2 K_V t * partial7 X give
        # X / partial7 = t. Signed coefficient of V_4 is Eq. (2.34).
        _,v=self.rs(c)
        top={15:-s.Rational(3,2)*self.theta4[15]}
        # Q V_4 gives u_i^+ u_j^- u_k^- times a theta^3 polynomial.
        # Pair it with u_l^+, then invert <u_l^+ u_n^->=epsilon_ln/2.
        proj=[{} for _ in range(2)]
        for l,i,j,k in product(range(2),repeat=4):
            m=moment((('+',l),('+',i),('-',j),('-',k)))
            add(proj[l],derivative(top,v[i]),m*t[j,k])
        return [
            {a:-2*b for a,b in proj[1].items()},
            {a:2*b for a,b in proj[0].items()}]


def flatten(v):
    return s.Matrix([v[j].get(k,0) for j in range(2)
                     for k in range(16) if k.bit_count()==3])


def serial(A):
    return [[str(s.expand(x)) for x in row] for row in A.tolist()]


def native(change=None):
    F=Frame(change)
    q=[s.eye(8)[:,a] for a in range(8)]
    d1=(q[0]-I*q[3])/16;d2=(q[1]+I*q[2])/16
    t=8*F.double_b(d1,d2)
    assert t==t.T and t!=s.zeros(2) and t==-8*F.double_b(d2,d1)
    # The singlet b and the signed descendant fix the inserted triplet.
    # Read no mixed curvature receipt until the optional next stage.
    aux=flatten(F.auxiliary_response(q[4],t))
    assert not zero(aux)
    vec={}
    for a in (2,3):
        vec[a]=join([flatten(F.vector_response(c,a)) for c in q[:4]])
        assert vec[a].rank()==4
    coeff={a:coordinates(v,aux) for a,v in vec.items()}
    t_conj=eps*t.conjugate()*eps.T
    assert s.trace(t.T*eps*t_conj*eps.T)==1
    return F,t,aux,vec,coeff


def compare(F,aux,vec,cc):
    # Bind the outgoing fermion coordinates on four independent physical
    # columns of the unit gauge vector. This stage does not alter t(H).
    # First check the second vector and the scalar on the base slice,
    # before loading the literal mixed coefficient.
    path=bound('QGAUGEP1')
    fb=np.memmap(path,mode='r',dtype='<i4',offset=formats['QGAUGEP1']['arrays'][1]['offset'],
                 shape=(11,32,352,231))
    unit=lambda i:s.eye(11)[:,i]
    z=unit(5)+I*unit(6); w=unit(9)-I*unit(10)
    m=z*w.T+w*z.T
    h=z*z.T
    sym=[(i,j) for i in range(11) for j in range(i,11)]
    sig=s.Matrix([m[i,j] for i,j in sym]+[0]*165)
    H=s.Matrix([h[i,j] for i,j in sym]+[0]*165)

    def three(a):
        v=join([unit(a),z,w])
        return s.Matrix([0]*66+[v[list(i),:].det() for i in combinations(range(11),3)])

    def arrow(x,ps,q):
        out=s.zeros(352,1)
        for p in ps:
            for (j,_),v in (F.E*q).todok().items():
                A=np.asarray(fb[p,j])
                for (k,_),u in x.todok().items():
                    for i in np.flatnonzero(A[:,k]):
                        out[int(i)]+=v*int(A[i,k])*u/6
        return out.applyfunc(s.expand)

    q=[s.eye(8)[:,a] for a in range(8)]
    phys={a:join([arrow(three(a),(0,1),c)[64:,:] for c in q[:4]]) for a in (2,3)}
    assert phys[2].rank()==4
    native_basis_to_physical=lambda u:phys[2]*coordinates(vec[2],u)
    assert zero(native_basis_to_physical(vec[3])-phys[3])
    native_scalar=join([flatten(F.scalar_response(c)) for c in q[:4]])
    v=native_basis_to_physical(native_scalar)
    phys_s=join([arrow(sig,(0,1),c)[64:,:] for c in q[:4]])
    i,j=next(key for key,x in v.todok().items() if x and phys_s[key])
    scalar_scale=s.simplify(phys_s[i,j]/v[i,j])
    assert zero(phys_s-scalar_scale*v)
    assert s.expand(scalar_scale*s.conjugate(scalar_scale))==1
    for c in q[4:]:
        assert all(zero(flatten(F.vector_response(c,a))) for a in (2,3))
        assert zero(flatten(F.scalar_response(c)))
        assert all(zero(arrow(v,(0,1),c)[64:,:]) for v in (sig,three(2),three(3)))
    # Now read the mixed arrow, with scalar/fermion maps and all native
    # coefficients fixed. At p_0=1, p_i=0 (i>=2), the 0i curvature is psi_i.
    mixed=arrow(H,(7,),q[4])
    assert zero(mixed[:32,:])
    assert zero(arrow(H,(0,1),q[4]))
    v=mixed[64:,:]
    candidate=native_basis_to_physical(aux)
    assert not zero(v)
    assert zero(v-candidate)
    assert not zero(v+candidate)
    assert all(zero(v-phys[a]*cc[a]) for a in (2,3))
    return dict(scalar_scale_native_per_unit_ordinary=str(scalar_scale),
                side_normalization='native vector mapped by unit gauge polarization a2 on four active charges; a3 and scalar used before mixed column',
                candidate_curvature=serial(candidate),
                transverse_rows_checked=len(candidate),nonzero_curvature_cells=len(candidate.todok()),
                wrong_auxiliary_sign_detected=True,
                base_gauge_vector_checksum=formats['QGAUGEP1']['sha256'])


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--compare',action='store_true')
    args=p.parse_args()
    F,t,aux,vec,c=native()
    z=dict(schema='p05-omega-native-signed-charge-anchor-v1',
           native_triplet=serial(t),native_auxiliary_theta3=serial(aux),
           analytic_frame=serial(F.F),native_theta_spin_pairing=serial(F.J),
           native_charges_by_axis={a:serial(u) for a,u in c.items()})
    shift=s.eye(4);shift[0,2]=1
    _,other_t,_,_,other_c=native(shift)
    assert other_t==t and other_c==c
    z['common_spinor_basis_change_preserves_b_descendant_and_coefficients']=True
    if args.compare:
        p05=ROOT/'docs/11d-offshell-work/P05'
        bindings={
            'p05_omega_first_fermion-20261202.json':
                '46d31dfc2ae276ffcac354db305087dc9742d67c12eadd35ff0fec7b2dd638f6',
            'six-charge-anchor-20261202.json':
                '0288f825bf2f4cafabcbd03cb622db3ae19fa0bf4475fa542ad43e345e5fad85'}
        assert all(sha256((p05/name).read_bytes()).hexdigest()==h for name,h in bindings.items())
        z['bindings']=bindings
        z['ordinary_comparison']=compare(F,aux,vec,c)
    print(json.dumps(z,separators=(',',':')))


if __name__=='__main__':
    main()
