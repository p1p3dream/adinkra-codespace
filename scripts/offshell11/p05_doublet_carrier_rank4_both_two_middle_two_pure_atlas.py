"""Exact TN-free, both-pure atlas for original (2,2), middle rank two."""
from itertools import combinations, combinations_with_replacement, product
import json
import subprocess

import sympy as s
from sympy.polys.matrices import DomainMatrix

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import MB,Bmat,Hn,Dlt,A,B,mu,ch,rh,th
from p05_doublet_carrier_rank4_pure_outer_core_generic_no import P,I,scalar

L=s.symbols('a b c d')
R=s.symbols('x y z w')
VARS=L+R
OUTER=[0,1,2,3,12,13,14,15]
Q=s.QQ_I


def full_boundary(fs, omitted):
    aa=[e for e in L if e!=omitted]
    bb=[e for e in R if e!=omitted]
    var=aa+bb
    def mons(n,d):
        return [tuple(r.count(i) for i in range(n))
                for r in combinations_with_replacement(range(n),d)]
    polys=[]
    for f in fs:
        F=s.Poly(f.subs(omitted,0),*var,domain=Q)
        e=s.Poly.from_dict({k:scalar(c,I) for k,c in F.terms()},*var,modulus=P)
        if not e.is_zero:
            polys.append(e)
    basis=[a+b for a,b in product(mons(len(aa),2),mons(len(bb),2))]
    ix={v:k for k,v in enumerate(basis)}
    rows=[]
    for f in polys:
        d={sum(u[:len(aa)]) for u in f.monoms()}
        assert len(d)==1
        n=next(iter(d))
        for a,b in product(mons(len(aa),2-n),mons(len(bb),n-1)):
            row=[0]*len(basis)
            for u,c in f.terms():
                row[ix[tuple(x+y for x,y in zip(a+b,u))]]=int(c)%P
            rows.append(row)
    _,j=DomainMatrix.from_Matrix(s.Matrix(rows).T).convert_to(s.GF(P)).rref()
    assert len(j)==len(basis)==60
    det=int(DomainMatrix.from_Matrix(s.Matrix([rows[i] for i in j])).convert_to(s.GF(P)).det())%P
    assert det
    return dict(omitted=str(omitted),shape=[len(rows),60],minor_rows=j,determinant=det)


def singular(fs, variables, tail):
    ser=lambda p:str(p).replace('**','^').replace('I','ii')
    code=('ring S=(0,ii),('+','.join(map(str,variables))+'),dp;\nminpoly=ii^2+1;\n'
          +'ideal J='+','.join(ser(e) for e in fs)+';\n'+tail+'\nquit;\n')
    out=subprocess.run(['Singular','-q'],input=code,text=True,capture_output=True,check=True)
    assert not out.stderr.strip() and '?' not in out.stdout, (out.stderr,out.stdout)
    return out.stdout.splitlines()


def main():
    assert s.isprime(P) and I**2%P==P-1
    F=Bmat[0][OUTER,:].row_join(Bmat[1][OUTER,:])
    J=F.inv()
    src=s.diag(s.Matrix([L]),s.Matrix([R]))*J
    triples=list(combinations(range(4),3))
    fs=[]
    for side in (0,1):
        rows=[]
        for slot in (0,1):
            k=slot*4+side*2
            rows.append(src[:,k:k+2].row_join(src*MB[side][slot][OUTER,:]))
        m=rows[0].col_join(rows[1])
        for ri,ci in product(triples,repeat=2):
            f=s.Poly(m.extract(ri,ci).det(method='domain-ge'),*VARS,domain=Q)
            fs.append(f.primitive()[1].clear_denoms()[1].as_expr())
    boundary=[full_boundary(fs,v) for v in (L[0],R[0])]
    sub={L[0]:1,R[0]:1}
    out=singular([f.subs(sub) for f in fs],L[1:]+R[1:],
                 'ideal A=std(J); reduce(b-y,A); reduce(c-z,A); reduce(d-w,A);')
    assert out==['0','0','0']
    h0,h1,h2,h3=s.symbols('h0 h1 h2 h3')
    hv=(h0,h1,h2,h3)
    same={**dict(zip(L,hv)),**dict(zip(R,hv))}
    tail=('option(redSB); ideal A=std(J); dim(A); vdim(A); '
          'ring T=(0,ii),(h1,h2,h3),lp; minpoly=ii^2+1; ideal L=fglm(S,A); L;')
    out=singular([f.subs(same,simultaneous=True).subs(h0,1) for f in fs],hv[1:],tail)
    assert out[:2]==['0','4'] and len(out)==5
    vals=[s.sympify(line.split('=',1)[1].replace('ii','I').replace('^','**')) for line in out[2:]]
    poly=s.Poly(vals[0],h3,domain=Q).monic()
    assert poly.degree()==4 and poly.is_irreducible
    real=s.Symbol('t')
    real_poly=s.Poly(poly.as_expr().subs(h3,s.I*real),real,domain=s.QQ).monic()
    def rd(a):
        return s.Poly(s.expand(a),h3,domain=Q).rem(poly).as_expr()
    h=s.Matrix([[1,h1-vals[2]/vals[2].coeff(h1),h2-vals[1]/vals[1].coeff(h2),h3]]).applyfunc(rd)
    e=(s.diag(h,h)*J).applyfunc(rd)
    assert all(not rd(f.subs(same,simultaneous=True).subs(dict(zip(hv,h)),simultaneous=True)) for f in fs)
    def rank(m):
        for r in reversed(range(1,min(m.shape)+1)):
            if any(rd(m.extract(i,j).det(method='domain-ge'))
                   for i,j in product(combinations(range(m.rows),r),combinations(range(m.cols),r))):
                return r
        return 0
    g=[[],[]];m=[[],[]];beta=[]
    for i in (0,1):
        for j in (0,1):
            k=4*j+2*i
            g[i].append(e[:,k:k+2])
            m[i].append((e*MB[i][j][OUTER,:]).applyfunc(rd))
        gg=g[i][0].col_join(g[i][1]); mm=m[i][0].col_join(m[i][1])
        ix=next(k for k in combinations(range(4),2) if rd(gg[list(k),:].det()))
        small=gg[list(ix),:]
        v=s.Poly(rd(small.det()),h3,domain=Q).invert(poly).as_expr()
        beta.append(((small.adjugate()*v).applyfunc(rd)*mm[list(ix),:]).applyfunc(rd))
        assert (gg*beta[-1]-mm).applyfunc(rd).is_zero_matrix
    assert (beta[0]-mu*beta[1]).applyfunc(rd).is_zero_matrix
    dims=[]
    for j in (0,1):
        g0=s.eye(2).col_join(s.zeros(2));g1=s.zeros(2).col_join(s.eye(2))
        d=(MB[0][j][12*j:12*j+4,:]-g0*beta[0]).row_join(
            MB[1][j][12*j:12*j+4,:]-g1*beta[1]).applyfunc(rd)
        dims.append((rank(e[:,4*j:4*j+4]),4-rank(d)))
    assert dims==[(1,1),(1,1)]
    graph=g[0][0].row_join(g[1][1]).col_join(g[0][1].row_join(g[1][0]))
    assert rd(graph.det(method='domain-ge'))
    for j in (0,1):
        assert Hn[0][j]==Hn[1][1-j] and Dlt[0][j]==Dlt[1][1-j]
    jn=A.row_join(B).col_join(s.diag(h,h))
    # Nonzero determinant of the join: reduction modulo the quartic can be
    # performed before evaluating a characteristic-zero determinant.
    _,pv= A.row_join(B).rref()
    N=s.Matrix.hstack(*A.row_join(B).nullspace())
    assert len(pv)==6 and rd(((h*N[:4,:]).col_join(h*N[4:,:])).det())
    print(json.dumps(dict(inputs=[ch,rh,th],boundary_prime=P,i_image=I,boundary=boundary,
                          affine_response_equality=True,quotient_dimension=4,
                          quartic=str(poly.as_expr()),real_parameter_quartic=str(real_poly.as_expr()),
                          response=[str(v) for v in h],
                          graph_offsets=[[[str(v) for v in row] for row in z.tolist()] for z in beta],
                          slot_projection_and_allowed_dimensions=dims,
                          joined_graph_rank=4,tn_outer_join_invertible=True),indent=2))


if __name__=='__main__':
    main()
