"""Exact Spin(4) Haar projection of the common P05 old-odd Gram."""
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import argparse
import json
import sys

from p05_doublet_euler_dressed_ward import row_conditions
from p05_doublet_gauge_spin32 import Data, I, Lift, eye, join, s
from p05_doublet_uncontracted_euler_first_bracket import adj, gram, old
from p05_doublet_uncontracted_active_dual_star import inertia
from p05_six_silent_one_form_exact import dm


PAIRS=tuple(combinations(range(1,5),2))
TYPES={(0,0):40,(0,2):14,(1,1):34,(2,0):14,(2,2):2}


def progress(message):
    print(message,file=sys.stderr,flush=True)


def rotations(d,F,f,V):
    N=s.SparseMatrix.vstack(*(v.T for v in V))
    Nd=dm(N)
    R=dm(row_conditions([x[:,:12] for x in f]))
    assert (R*Nd).is_zero_matrix
    cols={}
    for r,items in Nd.to_dod().items():
        if len(items)==1:
            (c,e),=items.items()
            if e==Nd.domain.one:cols.setdefault(c,r)
    L=dm(s.SparseMatrix(278,640,{(j,r):1 for j,r in cols.items()}))
    assert L*Nd==dm(eye(278))
    qlift=Lift(d.E);rawf=d.F*F;flift=Lift(rawf)
    qrot={};frot={};J={}
    for a,b in PAIRS:
        j=d.g[a]*d.g[b]/2
        u=s.SparseMatrix(11,11,{(a,b):1,(b,a):-1})
        q=qlift.coordinates(j*d.E)
        ff=flift.coordinates((s.kronecker_product(u,eye(32))+s.kronecker_product(eye(11),j))*rawf)
        assert q==q.conjugate() and q.T==-q
        act=dm(s.kronecker_product(q,eye(80))+s.kronecker_product(eye(8),ff))
        x=act.transpose()*Nd
        y=(L*x).transpose()
        assert (R*x).is_zero_matrix and x==Nd*y.transpose()
        qrot[a,b]=q;frot[a,b]=ff;J[a,b]=y
    return qrot,frot,J


def covariance(qrot,frot,V,T,G):
    # Ordered indexing of the *symmetric* tensor; double the eight diagonals.
    U={k:dm(v*(2 if k[0]==k[1] else 1)) for k,v in T.items()}
    def u(i,j):
        return U[tuple(sorted((i,j)))]
    A=[dm(adj(v)) for v in V];B=list(map(dm,V))
    for (i,j),v in U.items():
        assert A[i]*G*B[j]+A[j]*G*B[i]==v,(i,j)
    checks=0
    for ab,q in qrot.items():
        F=dm(frot[ab]);Ft=dm(adj(frot[ab]))
        for (i,j),v in U.items():
            e=Ft*v+v*F
            for k in range(8):
                if q[k,i]:e=e+u(k,j).scalarmul(e.domain.from_sympy(q[k,i]))
                if q[k,j]:e=e+u(i,k).scalarmul(e.domain.from_sympy(q[k,j]))
            assert e.is_zero_matrix,(ab,i,j)
            checks+=1
    return A,B,U,checks


def br(a,b):
    return a*b-b*a


def roots(J):
    # Pin root coefficients in the defining vector representation first.
    u={ab:s.SparseMatrix(4,4,{(ab[0]-1,ab[1]-1):1,(ab[1]-1,ab[0]-1):-1})
       for ab in PAIRS}
    x=(1,2);y=(3,4); keys=[ab for ab in PAIRS if ab not in (x,y)]
    hx=-I*(u[x]+u[y]);hy=-I*(u[x]-u[y])
    kx=J[x].add(J[y]).scalarmul(J[x].domain.from_sympy(-I))
    ky=J[x].sub(J[y]).scalarmul(J[x].domain.from_sympy(-I))
    e=[];f=[];r=[]
    for d,(m,n) in enumerate(((2,0),(0,2))):
        cols=[(br(hx,u[k])-m*u[k]).reshape(16,1).col_join(
              (br(hy,u[k])-n*u[k]).reshape(16,1)) for k in keys]
        a,=join(cols).nullspace()
        E=sum((a[j]*u[k] for j,k in enumerate(keys)),s.zeros(4))
        C=sum((-s.conjugate(a[j])*u[k] for j,k in enumerate(keys)),s.zeros(4))
        z=hx if d==0 else hy
        ctr=br(E,C)
        i,j=next(iter(z.todok()))
        rho=s.simplify(ctr[i,j]/z[i,j])
        assert rho.is_positive and ctr==rho*z
        To=lambda fun:sum((J[k].scalarmul(J[k].domain.from_sympy(fun(a[j])))
                           for j,k in enumerate(keys)),J[x].sub(J[x]))
        e.append(To(lambda v:v));f.append(To(lambda v:-s.conjugate(v)));r.append(rho)
    for i,h in enumerate((kx,ky)):
        for j in range(2):
            assert br(h,e[j])==e[j].scalarmul(2*(i==j))
            assert br(h,f[j])==f[j].scalarmul(-2*(i==j))
            assert br(e[i],f[j])==h.scalarmul(h.domain.from_sympy(r[i]*(i==j)))
    assert all(a.is_zero_matrix for a in (br(kx,ky),br(e[0],e[1]),br(f[0],f[1])))
    return (kx,ky),e,f,r


def isotypic_chart(J):
    H,E,F,r=roots(J)
    unit=dm(eye(278))
    parts=[];metadata={};total=0
    for (m,n),expected in TYPES.items():
        # Nullspace rows are independent exact highest-weight vectors.
        seed=H[0].sub(unit.scalarmul(m)).vstack(H[1].sub(unit.scalarmul(n)),*E).nullspace(divide_last=True).transpose()
        assert seed.shape==(278,expected),((m,n),seed.shape)
        h=[]; start=total; x=seed; a=1
        for k in range(m+1):
            y=x;b=1
            for l in range(n+1):
                parts.append(y);h.append(a*b);total+=expected
                y=F[1]*y
                b*=r[1]*(l+1)*(n-l)
            assert y.is_zero_matrix
            x=F[0]*x
            a*=r[0]*(k+1)*(m-k)
        assert x.is_zero_matrix
        metadata[m,n]=start,expected,h
    L=parts[0].hstack(*parts[1:]);assert L.shape==(278,278)
    Li=L.inv()
    assert L*Li==unit and Li*L==unit
    return L,Li,metadata,r


def invariant_projection(g,L,Li,metadata):
    g0=dm(adj(L.to_Matrix()))*g*L
    out={};info=[]
    for (m,n),(start,ncopies,h) in metadata.items():
        M=dm(s.zeros(ncopies));irrepdim=len(h)
        for a,ha in enumerate(h):
            rows=list(range(start+a*ncopies,start+(a+1)*ncopies))
            M=M+g0.extract(rows,rows).scalarmul(g.domain.from_sympy(1/(s.Integer(irrepdim)*ha)))
        for a,ha in enumerate(h):
            off=start+a*ncopies
            out.update({(off+i,off+j):ha*v for (i,j),v in M.to_Matrix().todok().items()})
        sig=inertia(M)
        info.append(dict(type=[m+1,n+1],copies=ncopies,irrep_dimension=irrepdim,
                         rank=ncopies-sig['inertia'][2],inertia=sig['inertia'],
                         rank_on_isotype=(ncopies-sig['inertia'][2])*irrepdim,
                         inertia_on_isotype=[irrepdim*x for x in sig['inertia']],
                         pivot_chain_sha256=sig['pivot_chain_sha256'],
                         weight_basis_norms=[str(v) for v in h]))
    M0=dm(s.SparseMatrix(278,278,out))
    G=dm(adj(Li.to_Matrix()))*M0*Li
    return G,info


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--out')
    p.add_argument('--matrix')
    arg=p.parse_args()
    d=Data();gb,gf,_=d.gauge_coefficients();_,F,f,b,K=old(d,gb,gf)
    V,G0,source=gram(f);g0=dm(G0)
    T={(i,j):K*(f[i]*b[j]+f[j]*b[i]) if i!=j else K*(f[i]*b[i]-4*eye(80))
       for i,j in combinations_with_replacement(range(8),2)}
    progress('bound pure-time charge, quotient and saved Gram')
    q,ff,J=rotations(d,F,f,V)
    A,B,U,c=covariance(q,ff,V,T,g0)
    progress(f'checked the covariance of {c} Gram constraints under the actual rotations')
    L,Li,metadata,r=isotypic_chart(J)
    progress('constructed exact highest-weight chart for W')
    G,info=invariant_projection(g0,L,Li,metadata)
    progress(f'projected by isotype: {[x["inertia"] for x in info]}')
    W=s.SparseMatrix(G.to_Matrix());assert W==adj(W)
    for ab,j in J.items():
        assert (dm(adj(j.to_Matrix()))*G+G*j).is_zero_matrix,ab
    for (i,j),v in U.items():
        assert A[i]*G*B[j]+A[j]*G*B[i]==v,(i,j)
    encoded=json.dumps([[i,j,str(x)] for (i,j),x in sorted(W.todok().items())],separators=(',',':'))+'\n'
    result=dict(schema='p05-six-spin4-invariant-old-odd-gram-v1',saved_gram_sha256=source,
        method='exact compact average by weight-normalized partial trace on each isotype',
        input_equations=36,infinitesimal_affine_covariance_checks=c,
        compact_ward_generators_checked=len(J),output_equations=36,
        dimensions=[278,278],root_scales=list(map(str,r)),isotypes=info,
        rank=sum(x['rank_on_isotype'] for x in info),
        inertia=[sum(x['inertia_on_isotype'][j] for x in info) for j in range(3)],
        matrix_encoding='JSON list of nonzero (row,column,Q(i) entry) triples, zero-based',
        matrix_nonzero=W.nnz(),matrix_sha256=sha256(encoded.encode()).hexdigest(),
        scope='restriction pairing on actual D-generated W at pure time only; no P-return covariance, active squares or tilt')
    receipt=json.dumps(result,indent=2)+'\n'
    if arg.matrix:
        with open(arg.matrix,'w') as h:h.write(encoded)
    if arg.out:
        with open(arg.out,'w') as h:h.write(receipt)
    else:
        print(receipt,end='')


if __name__=='__main__':
    main()
