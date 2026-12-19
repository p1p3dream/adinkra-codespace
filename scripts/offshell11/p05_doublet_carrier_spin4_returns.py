"""Exact compact projection of returns on the actual compressed P05 carrier."""
import argparse
from hashlib import sha256
from itertools import combinations_with_replacement, product
import json

from p05_doublet_carrier_image_quotient import invleft
from p05_doublet_carrier_image_quotient_returns import array
from p05_doublet_carrier_spin4_invariant_gram import PAIRS, TYPES, progress, roots, rotations
from p05_doublet_dirac_quadratic_ward import form_euler
from p05_doublet_gauge_spin32 import Data, EXT, Lift, MTR, Z, eye, s, simp
from p05_doublet_uncontracted_carrier_boost import exterior
from p05_doublet_uncontracted_euler_first_bracket import adj, gram, old, root
from p05_six_silent_one_form_exact import dm

NQ=8
NB=44
NF=80
NA=260
NW=278
PAIR=tuple(combinations_with_replacement(range(8),2))


def da(x):
    from sympy.polys.matrices import DomainMatrix
    dom=x.domain
    return DomainMatrix.from_dok({(j,i):dom(z.x,-z.y) for (i,j),z in x.to_dok().items()},x.shape[::-1],dom)


def zeros(n,m):
    return dm(Z(n,m))


def read(name,expected=None):
    raw=(root()/name).read_bytes()
    h=sha256(raw).hexdigest()
    if expected is not None:assert h==expected
    return json.loads(raw),h


def metric_rotation(t):
    # Raw symmetric tensors use upper-triangular component coordinates.
    pos={ab:i for i,ab in enumerate(MTR)}
    co={}
    for r,(a,b) in enumerate(MTR):
        for k in range(11):
            for h,u in ((pos[tuple(sorted((k,b)))],t[a,k]),
                        (pos[tuple(sorted((a,k)))],t[b,k])):
                if u:co[r,h]=co.get((r,h),0)+u
    return s.SparseMatrix(66,66,co)


def source_rotations(d,B,f,q,ff,J,pi,Y,V,G):
    Lpi=dm(invleft(pi.T).T)
    pi=dm(pi)
    assert pi*Lpi==dm(eye(NA))
    rawB=d.B*B
    liftB=Lift(rawB);liftA=Lift(d.A)
    jA={}; checks=[0,0,0]
    for a,b in PAIRS:
        ab=a,b
        t=s.SparseMatrix(11,11,{(a,b):1,(b,a):-1})
        ex=exterior(t,EXT[3])
        jb=dm(liftB.coordinates(s.diag(metric_rotation(t),ex)*rawB))
        jf=dm(ff[ab]); jq=q[ab]
        k=-adj(liftA.coordinates(ex*d.A))
        raw=dm(s.kronecker_product(jq,eye(44))+s.kronecker_product(eye(8),k))
        ja=pi*raw*Lpi
        assert ja*pi==pi*raw
        jA[ab]=ja
        for i in range(8):
            for ir,ja0,ai,ao in [(jf,jb,f,NF),(ja,jb,Y,NA),(J[ab],jf,V,NW)]:
                x=zeros(ao,ai[i].shape[1])
                for k in range(8):
                    if jq[k,i]:x=x+ai[k].scalarmul(x.domain.from_sympy(jq[k,i]))
                assert ir*ai[i]-ai[i]*ja0==x,(ab,i,ao)
            checks=[z+1 for z in checks]
        assert (da(J[ab])*G+G*J[ab]).is_zero_matrix
    return jA,checks


def chart(H,E,F,r,dim,types):
    unit=dm(eye(dim))
    blocks=[];meta={};total=0
    for (m,n),num in sorted(types.items()):
        seed=(H[0]-unit.scalarmul(m)).vstack(H[1]-unit.scalarmul(n),*E).nullspace(divide_last=True).transpose()
        if num is not None:assert seed.shape[1]==num
        nc=seed.shape[1]
        if not nc:continue
        off=total;ns=[];x=seed;u=1
        for a in range(m+1):
            y=x;v=1
            for b in range(n+1):
                blocks.append(y);ns.append(u*v);total+=nc
                y=F[1]*y
                v*=r[1]*(b+1)*(n-b)
            assert y.is_zero_matrix
            x=F[0]*x
            u*=r[0]*(a+1)*(m-a)
        assert x.is_zero_matrix
        meta[m,n]=(off,nc,ns)
    L=blocks[0].hstack(*blocks[1:])
    assert L.shape==(dim,dim),(L.shape,dim,meta)
    Li=L.inv()
    assert L*Li==unit and Li*L==unit
    return L,Li,meta


def lie(m,n,r):
    def sl(m,r):
        h=s.diag(*[m-2*k for k in range(m+1)])
        e=s.SparseMatrix(m+1,m+1,{(k-1,k):r*k*(m-k+1) for k in range(1,m+1)})
        f=s.SparseMatrix(m+1,m+1,{(k,k-1):1 for k in range(1,m+1)})
        return h,e,f
    a=sl(m,r[0]);b=sl(n,r[1])
    return tuple([s.kronecker_product(j,eye(n+1)),s.kronecker_product(eye(m+1),k)]
                 for j,k in zip(a,b))


def tensor_chart(qmeta,ameta,r):
    data={};idata={};meta=[];off=0
    for (q1,q2),(oq,mq,hq) in qmeta.items():
        for (a1,a2),(oa,ma,ha) in ameta.items():
            dq,da0=len(hq),len(ha)
            qlie=lie(q1,q2,r);alie=lie(a1,a2,r)
            g=tuple([dm(s.kronecker_product(j,eye(da0))+s.kronecker_product(eye(dq),k))
                    for j,k in zip(qc,ac)] for qc,ac in zip(qlie,alie))
            tp={(w,z):1 for w in range(abs(q1-a1),q1+a1+1,2) for z in range(abs(q2-a2),q2+a2+1,2)}
            U,Ui,sm=chart(*g,r,dq*da0,tp)
            mult=mq*ma
            assert len(sm)==len(tp)
            def ix(i,j,u):
                x,y=divmod(u,ma)
                return (oq+i*mq+x)*NA+oa+j*ma+y
            def new(j,u):
                return off+j*mult+u
            for (i,j),value in U.to_dok().items():
                w,z=divmod(i,da0)
                for a in range(mult):data[ix(w,z,a),new(j,a)]=value
            for (i,j),value in Ui.to_dok().items():
                w,z=divmod(j,da0)
                for a in range(mult):idata[new(i,a),ix(w,z,a)]=value
            for t,(start,one,hn) in sm.items():
                assert one==1
                meta.append((t,new(start,0),mult,hn))
            off+=dq*da0*mult
    n=NQ*NA
    assert off==n
    from sympy.polys.matrices import DomainMatrix
    domain=dm(eye(1)).domain
    S=DomainMatrix.from_dok(data,(n,n),domain)
    Si=DomainMatrix.from_dok(idata,(n,n),domain)
    assert S*Si==dm(eye(n))
    return S,Si,meta


def block(M,start,m,w):
    return list(range(start+w*m,start+(w+1)*m))


def projection(Lq,Lqi,La,Lai,Lw,Lwi,qmeta,ameta,wmeta,r,G,L0):
    # Lower with G before averaging so the expensive inverse is confined to
    # the five multiplicity matrices. Chart for the domain is factored.
    S,Si,smeta=tensor_chart(qmeta,ameta,r)
    Gw0=da(Lw)*G*Lw
    As=[da(Lw)*p*La for p in L0]
    def charge_change(A,chart):
        out=[]
        for j in range(NQ):
            a=zeros(NW,NA)
            for i in range(NQ):
                if chart[i,j]:a=a+A[i].scalarmul(chart[i,j])
            out.append(a)
        return out
    allq=list(range(8))
    T=charge_change(As,_zero_dict(Lq))
    Td=T[0].hstack(*T[1:])*S
    data={}; pdat={}
    mi={}
    for t,(a,m,hs) in wmeta.items():
        b=block(Gw0,a,m,0)
        M=Gw0.extract(b,b)
        assert hs[0]==1
        mi[t]=M.inv()
    for t,src,n,hn in smeta:
        if t not in wmeta:continue
        a,m,hs=wmeta[t]
        assert hs==hn
        z=zeros(m,n)
        for u,h in enumerate(hs):
            z=z+Td.extract(block(Td,a,m,u),block(Td,src,n,u)).scalarmul(Td.domain.from_sympy(1/(s.Integer(len(hs))*h)))
        p=mi[t]*z
        for u,h in enumerate(hs):
            for (i,j),val in z.to_dok().items():
                data[a+u*m+i,src+u*n+j]=val*Td.domain.convert(h)
            for (i,j),val in p.to_dok().items():
                pdat[a+u*m+i,src+u*n+j]=val
    from sympy.polys.matrices import DomainMatrix
    def unpack(data,left):
        flat=DomainMatrix.from_dok(data,(NW,NA*NQ),Td.domain)*Si
        out=[]
        rows=list(range(NW))
        for i in allq:out.append(left*flat.extract(rows,list(range(i*NA,(i+1)*NA)))*Lai)
        return charge_change(out,_zero_dict(Lqi))
    P=unpack(pdat,Lw)
    L=unpack(data,da(Lwi))
    assert all(G*p==l for p,l in zip(P,L))
    return P,L


def _zero_dict(A):
    from collections import defaultdict
    return defaultdict(lambda:A.domain.zero,A.to_dok())


def verify(P,L,V,Y,f,compact=None):
    vd=[da(x) for x in L]
    for i,j in PAIR:
        assert (P[i]*Y[j]+P[j]*Y[i]+V[i]*f[j]+V[j]*f[i]).is_zero_matrix,(i,j,'mixed')
        a=vd[i]*V[j]
        if i!=j:a=a+vd[j]*V[i]
        assert a.shape==(NA,NF) and a.is_zero_matrix,(i,j,'dual')
    if compact:
        q,ja,J=compact
        for ab in PAIRS:
            for i in range(8):
                a=J[ab]*P[i]-P[i]*ja[ab]
                for k in range(8):
                    u=q[ab][k,i]
                    if u:a=a-P[k].scalarmul(a.domain.from_sympy(u))
                assert a.is_zero_matrix,(ab,i)


def baseline(P,L):
    checked=0
    all_rows=list(range(NW))
    for i,j in PAIR:
        x=(da(P[i].extract(all_rows,[0]))*L[j].extract(all_rows,[0]))
        if i!=j:x=x+da(P[j].extract(all_rows,[0]))*L[i].extract(all_rows,[0])
        if not x.is_zero_matrix:
            return dict(blocks_checked_before_first_failure=checked, square_charge_pair=[i,j],
                        quotient_cell=[0,0],value=str(x.domain.to_sympy(x.to_dok()[0,0])))
        v=da(P[i])*L[j]
        if i!=j:v=v+da(P[j])*L[i]
        checked+=1
        if v.is_zero_matrix:continue
        ij,x=min(v.to_dok().items())
        return dict(blocks_checked_before_first_failure=checked,square_charge_pair=[i,j],
                    quotient_cell=list(ij),value=str(v.domain.to_sympy(x)))
    return dict(all_active_to_dual_blocks_zero=True,blocks_checked=checked)


def main():
    a=argparse.ArgumentParser()
    a.add_argument('--out',required=True)
    a.add_argument('--matrix',required=True)
    args=a.parse_args()
    z,hq=read('p05_doublet_carrier_image_quotient-20261202.json',
              'b747c0b8f95634edb03715b73b7138f44a9506614831edcb35e8dddc1399d047')
    pi=array(z['shaped_arrays']['quotient_pi'])
    c,hc=read('p05_doublet_uncontracted_euler_dual_full-20261202.json',
              '8071cd4ba4cfba75c8f0ae0cc0710e98ebe80a79d2f51b4c298908305bdcdf48')
    g,hg=read('p05_doublet_carrier_spin4_invariant_gram-20261202.json',
              'be7a5fd3324795baf392d526438e8bfd64af3af5a01f049fcc2307db952a1695')
    gg,hm=read('p05_doublet_carrier_spin4_invariant_gram_matrix-20261202.json',g['matrix_sha256'])
    G=dm(array(dict(shape=[NW,NW],entries=gg)))
    cdata={(i,j):{} for i,j in product(range(8),repeat=2)}
    for i,j,r,u,x in c['result']['witness']['entries']:
        assert i<j
        cdata[i,j][r,u]=s.sympify(x)
        cdata[j,i][r,u]=-s.sympify(x)
    C={ij:dm(s.SparseMatrix(NW,32,entry)) for ij,entry in cdata.items()}
    d=Data();gb,gf,_=d.gauge_coefficients();B,F,fo,bo,K=old(d,gb,gf)
    vo,_,_=gram(fo)
    q,ff,J=rotations(d,F,fo,vo)
    _,kp,_,_=form_euler(d)
    A=simp(kp[0,0]*B[14:,12:])
    image=simp(pi*s.kronecker_product(eye(8),A))
    U=dm(invleft(image))
    assert U*dm(image)==dm(eye(256))
    assert dm(array(z['shaped_arrays']['time_section_J']))==dm(s.kronecker_product(eye(8),A))*U
    Y=[dm(pi*s.kronecker_product(eye(8)[:,k],Z(44,12).row_join(A))) for k in range(8)]
    V=list(map(dm,vo));f=list(map(dm,fo))
    ja,counts=source_rotations(d,B,f,q,ff,J,pi,Y,V,G)
    progress(f'checked compact covariance of all affine data: {counts}')
    X=[]; L0=[]; LC=[]
    for i in range(8):
        x=[-V[i]*dm(fo[k][:,12:]) for k in range(8)]
        X.append(x[0].hstack(*x[1:])*U)
        c=[C[i,k] for k in range(8)]
        LC.append(c[0].hstack(*c[1:])*U)
        L0.append(G*X[-1]+LC[-1])
    # The seed's mixed equations use only the antisymmetry of C and
    # injectivity of the chart on the actual Euler image. Check that
    # and every raw dual equation in lowered coordinates before averaging.
    L0d=list(map(da,L0))
    for i,j in PAIR:
        assert (X[i]*Y[j]+X[j]*Y[i]+V[i]*f[j]+V[j]*f[i]).is_zero_matrix
        v=L0d[i]*V[j]
        if i!=j:v=v+L0d[j]*V[i]
        assert v.is_zero_matrix,(i,j,'seed dual')
    for i,j in product(range(8),repeat=2):
        assert (LC[i]*Y[j]==zeros(NW,12).hstack(C[i,j]))
        assert (C[i,j]+C[j,i]).is_zero_matrix
    progress('verified seed with new Gram, before compact projection')
    h,e,l,r=roots(J);Lw,Lwi,wm=chart(h,e,l,r,NW,TYPES)
    h,e,l,r=roots({ab:dm(v) for ab,v in q.items()});Lq,Lqi,qm=chart(h,e,l,r,NQ,{(0,1):2,(1,0):2})
    h,e,l,r=roots(ja);La,Lai,am=chart(h,e,l,r,NA,{(m,n):None for m,n in product(range(4),repeat=2) if (m+n)%2})
    progress(f'constructed target, charge and actual quotient charts: {[(t,v[1]) for t,v in am.items()]}')
    P,L=projection(Lq,Lqi,La,Lai,Lw,Lwi,qm,am,wm,r,G,L0)
    progress('projected the entire 260-slot return family')
    verify(P,L,V,Y,f,(q,ja,J))
    progress('verified all projected return constraints')
    fail=baseline(P,L)
    enc=json.dumps([[[i,j,str(v.domain.to_sympy(x))] for (i,j),x in sorted(v.to_dok().items())] for v in P],separators=(',',':'))+'\n'
    with open(args.matrix,'w') as f:f.write(enc)
    rec=dict(schema='p05-six-spin4-equivariant-quotient-W-returns-v1',quotient_sha256=hq,C_sha256=hc,
             invariant_gram_receipt_sha256=hg,invariant_gram_matrix_sha256=hm,
             projection='exact compact average in factored SU(2) tensor-product charts',
             returns_shape=[8,NW,NA],return_matrix_sha256=sha256(enc.encode()).hexdigest(),
             quotient_spin4_types=[[a+1,b+1,k] for (a,b),(_,k,_) in am.items()],
             affine_covariance_checks=dict(zip(['old_forward','actual_Euler','generated_D'],counts)),
             generator_identities=6,charge_generator_blocks=48,seed_mixed=36,seed_old_F_to_dual=36,
             projected_mixed=36,projected_old_F_to_dual=36,raw_dual_shape=[NA,NF],
             raw_dual_scalar_cells=36*NA*NF,complement_return='zero',
             active_to_dual_baseline=fail,
             scope='pure time on frozen 260-slot quotient; no other W returns or complement repairs excluded, no tilt')
    with open(args.out,'w') as f:json.dump(rec,f,indent=2);f.write('\n')


if __name__=='__main__':main()
