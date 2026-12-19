"""Exact fixed-left pivot-change audit; all recovered affine support and right infinity."""
from itertools import permutations
import json,hashlib,sys,re
sys.set_int_max_str_digits(0)
import sympy as s
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.ddm import DDM
from sympy.polys.agca.extensions import MonogenicFiniteExtension
from p05_six_rank_four_tn_free_one_pure_curve import J,frames
from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Hn,Dlt
from p05_doublet_carrier_rank4_both_two_nonpure_rank1_slice_finite import (
    export_norm, fibre_source, PRIME, sing, run,
)
X,Y,W=s.symbols('y1 y2 y3')
LEFT=s.Matrix([1,2,6,10])
def constants(K):
    # Each component field gets the same literal inputs.
    dm=lambda a:DomainMatrix.from_rep(DDM([[K.convert(v) for v in row] for row in a.tolist()],a.shape,K))
    j=dm(J)
    return (j,[[dm(a) for a in b]for b in frames],[[dm(a)for a in b]for b in Dlt],
            [[dm(a)for a in b]for b in Hn])

def es(e):
    return s.sympify(re.sub(r'\bii\b','I',e).replace('^','**'), locals={'y1':X,'y2':Y,'y3':W})

def solve_tag(label,kind,f,left,right):
    if f is None:
        fields=[(s.QQ_I,None)]
    else:
        poly=s.Poly(f,W,domain=s.QQ_I)
        fac=poly.factor_list()[1]
        assert all(e==1 for _,e in fac)
        fields=[(MonogenicFiniteExtension(q),q) for q,e in fac]
    return [analyse(label,kind,q,K,left,right) for K,q in fields]

def analyse(label,kind,q,K,left,right):
    dm=lambda a:DomainMatrix.from_rep(DDM([[K.convert(v) for v in row] for row in a.tolist()],a.shape,K))
    j,p,corr,base=constants(K)
    n=[dm(s.Matrix(left)),dm(s.Matrix(right))]
    res=dict(block=label,kind=kind,projection_degree=q.degree() if q is not None else 1)
    if q is not None:
        res['modulus_sha256']=hashlib.sha256(str(q.as_expr()).encode()).hexdigest()
        if q.degree()==1:
            res['right_normal']=[str(K.to_sympy(K.convert(v))) for v in right]
    st=[0,1,2,3];u=[0,1]
    mm=[]
    for k in (0,1):
        cs=[j.extract(range(4*k,4*k+4),range(4*l,4*l+4))*p[i][l]*n[i]
            for i in (0,1)for l in (0,1)]
        mm.append(DomainMatrix.hstack(*cs))
    ranks=[a.rank() for a in mm]
    res['profile_ranks']=ranks
    assert max(ranks)<=3,ranks
    if min(ranks)<3:
        res['disposition']='true profile rank drop; response not uniquely reconstructed'
        return res
    h=[a.transpose().nullspace() for a in mm]
    res['response_first_coordinate_nonzero']=[bool(x[0,0].element) for x in h]
    right_kernels=[a.nullspace() for a in mm]
    res['chosen_adjugate_rows']=[1+next(k for k in st if u0[0,k].element) for u0 in right_kernels]
    res['old_adjugate_rows_zero']=[not bool(u0[0,0].element) for u0 in right_kernels]
    assert all(a.shape==(1,4) for a in h)
    zz=[]; piv=[]
    for a in n:
        w=[-a[3,0].element,a[2,0].element]
        k=next((i for i,v in enumerate(w)if v),None)
        piv.append(k)
        zz.append(None if k is None else [a0/w[k] for a0 in w])
    res['deviation_pivot_positions']=[None if k is None else k+1 for k in piv]
    if None in piv:
        res['disposition']='vanishing middle part'
        return res
    z0=DomainMatrix.zeros((1,4),K).to_dense()
    e=h[0].hstack(z0).vstack(z0.hstack(h[1]))*j
    halves=[e.extract(u,range(4*k,4*k+4))for k in (0,1)]
    ords=((0,1),(1,0))
    T=[DomainMatrix.vstack(*[halves[j0]*p[i][j0] for j0 in order]) for i,order in enumerate(ords)]
    G=[a.extract(st,(0,1)) for a in T]
    join=G[0].hstack(G[1])
    rk=join.rank()
    res['joined_graph_rank']=rk
    if rk!=4:
        res['disposition']='true joined graph rank drop'
        return res
    ji=join.inv()
    a=[T[i].extract(st,[2+piv[i]])*h[i] for i in (0,1)]
    C=[]
    for i,order in enumerate(ords):
        z=[[K.zero,K.zero],[K.zero,K.zero]]
        z[i]=zz[i]
        Z=DomainMatrix.from_list(z,K)
        C.append(DomainMatrix.vstack(*[Z*corr[i][k]for k in order]))
    tn=base[0][0].extract(range(6,12),st).hstack(base[0][1].extract(range(6,12),st))
    N=tn.nullspace().transpose()
    assert N.shape==(8,2)
    matrices=[]; gammas=[]
    for k,Y0 in enumerate((a[0],-C[0],a[1],-C[1])):
        Q=ji*(-Y0 if k<2 else Y0)
        gam=[Q.extract(u,st),-Q.extract((2,3),st)]
        gammas.append(gam)
        o=G[0]*gam[0]
        if k<2:o+=Y0
        o=o.extract(u,st).hstack(o.extract((2,3),st))*N
        ph=Q.extract(u,st).hstack(Q.extract((2,3),st))*j
        no=[ph.extract(u,range(4*k,4*k+4))*p[i][k]*n[i] for i in (0,1)for k in (0,1)]
        matrices.append(DomainMatrix.from_list([[z] for z in (
                 [o[ii,jj].element for ii in u for jj in u]+[z[ii,0].element for z in no for ii in u])],K))
    M=DomainMatrix.hstack(*matrices)
    rk=M.rank()
    res['literal_pretarget_rank']=rk
    B=[]
    for i in (0,1):
        row=z0.hstack(h[0]) if i==0 else h[1].hstack(z0)
        v=row*j
        ns=[(v.extract((0,),range(4*k,4*k+4))*p[l][k]*n[l])[0,0].element
            for l in (0,1)for k in (0,1)]
        for idx in u:
            o=G[1-i].extract(st,[idx])*h[i]
            top=o.extract(u,st).hstack(o.extract((2,3),st))*N
            sign=-K.one if i==0 else K.one
            entry=[top[a0,b0].element for a0 in u for b0 in u]
            entry += [sign*x if a0==idx else K.zero for x in ns for a0 in u]
            B.append(DomainMatrix.from_rep(DDM([[x]for x in entry],(12,1),K)))
    B=DomainMatrix.hstack(*B)
    for i in (0,1):
        hs=h[i].to_list()[0]; cidx=next(t for t,v in enumerate(hs)if v)
        gc=gammas[2*i][1-i].extract(u,[cidx]).scalarmul(hs[cidx].inverse())
        assert (B.extract(range(12),(2*i,2*i+1))*gc-matrices[2*i]).is_zero_matrix
    res['relaxed_B_rank']=B.rank()
    res['old_B_pivot_rank']=B.extract((4,5,8,9),range(4)).rank()
    res['relaxed_augmented_rank']=B.hstack(matrices[1]).hstack(matrices[3]).rank()
    if rk==4:
        _, pivrows=M.transpose().rref()
        minor=K.zero
        sq=M.extract(pivrows,range(4)).to_list()
        for pp in permutations(range(4)):
            sign=(-1)**sum(pp[i]>pp[j] for i in range(4)for j in range(i+1,4))
            prod=K.one
            for j in range(4): prod*=sq[j][pp[j]]
            minor+=sign*prod
        assert minor
        res['literal_unit_minor_rows']=[x+1 for x in pivrows]
        res['literal_unit_minor_sha256']=hashlib.sha256(str(K.to_sympy(minor)).encode()).hexdigest()

    if rk==4:
        res['disposition']='no nonzero scale line'
        return res
    if rk!=3:
        res['disposition']='expanded literal scale fibre; not decided'
        return res
    wv=M.nullspace().to_list()[0]
    commonL=wv[0]*wv[1];commonR=wv[2]*wv[3]
    res['common_products_equal']=commonL==commonR
    res['both_products_nonzero']=bool(commonL) and bool(commonR)
    if commonL!=commonR or not commonL:
        res['disposition']='unique line fails nonzero reciprocity'
        return res
    # Same signed target evaluation after recovering the literal line.
    Wg=[sum((gammas[k][i].scalarmul(wv[k]) for k in range(4)),DomainMatrix.zeros((2,4),K).to_dense()) for i in (0,1)]
    uu=Wg[0].hstack(-Wg[1])*j
    tables=[]
    for i,order in enumerate(ords):
        d=[[K.zero,K.zero],[K.zero,K.zero]]
        for m in u:
            d[m][1-piv[i]]=(-1 if i==0 else 1)*n[i][m,0].element/n[i][3-piv[i],0].element
        dd=DomainMatrix.from_list(d,K)
        seq=[]
        for k in order:
            z=uu.extract(u,range(4*k,4*k+4))*p[i][k]
            seq.append(z.extract(u,u)*Wg[i]+(z.extract(u,[2+piv[i]])*h[i]).scalarmul(wv[2*i])
                       -(base[i][k].extract((4,5),st)+dd*corr[i][k]).scalarmul(commonL))
        tables.append(seq[0].hstack(seq[1]))
    paired=tables[0]-tables[1]
    tn_res=tables[0]*N
    res['target_nonzero_entries']=[sum(bool(x)for row in a.to_list()for x in row)for a in [paired,tn_res]]
    res['disposition']='paired target obstruction' if any(res['target_nonzero_entries']) else 'verified premetric survivor'
    return res

def chart_zero_or_infinity(kind):
    if kind=='affine_y3_zero':
        right=s.Matrix([1,X,Y,0])
    elif kind=='infinity_y3_one':
        right=s.Matrix([0,X,Y,1])
    else:
        raise ValueError(kind)
    mats=[s.Matrix.hstack(*[J[4*k:4*k+4,4*j:4*j+4]*frames[i][j]*[LEFT,right][i]
                           for i in (0,1)for j in (0,1)]) for k in (0,1)]
    return right,[m.det(method='domain-ge') for m in mats]

def reconstruct_plane(kind):
    right, eq=chart_zero_or_infinity(kind)
    basis=s.groebner(eq,X,Y,order='lex',domain=s.QQ_I)
    # Expect a triangular linear-over-univariate shape here, verify.
    assert len(basis.polys)==2
    expr=[p.as_expr() for p in basis.polys]
    assert s.Poly(expr[0],X).degree()==1 and s.expand(expr[0]).coeff(X)==1 and not expr[1].has(X)
    xx=-expr[0].subs(X,0).subs(Y,W)
    parts=s.factor_list(s.Poly(expr[1].subs(Y,W),W,domain=s.QQ_I))[1]
    out=[]
    for i,(f,mult) in enumerate(parts):
        out+=solve_tag(f'{kind}_{i}',kind,f.as_expr(),LEFT,[x.subs({X:xx,Y:W})for x in right])
    return out, sum(f.degree()*m for f,m in parts)
def determinant_identity():
    a,b,c,d=s.symbols("a b c d")
    U=s.Matrix([[a,0,b,0],[0,a,0,b],[c,0,d,0],[0,c,0,d]])
    delta=a*d-b*c
    V=s.Matrix(4,2,s.symbols("v0:8"))
    Wm=s.Matrix(2,4,s.symbols("w0:8"))
    Z=s.Matrix(2,2,s.symbols("z0:4"))
    A=-s.Matrix([[d,0,-b,0],[0,d,0,-b],[-c,0,a,0],[0,-c,0,a]])*V
    assert s.expand(U.det()-delta**2)==0
    assert (U*A+delta*V).applyfunc(s.expand).is_zero_matrix
    R=delta*Z+Wm*A
    E=U.row_join(V).col_join(Wm.row_join(Z))
    assert s.expand(E.det(method="domain-ge")-R.det())==0


def large_block(prof,f):
    code=fibre_source(f,mod=PRIME,prof=prof)+"""
poly rr2=reduce(R[2,1]*py+R[2,2]*px,q0);
poly rr3=reduce(R[3,1]*py+R[3,2]*px,q0);
ideal namedUnits=h0[1,1],h1[1,1],zp0,zp1,dt,du;
setring r;
ideal J2=j1,imap(q,rr2);ideal J3=j1,imap(q,rr3);
print("row2 length");print(vdim(std(J2)));
print("row3 unit");print(vdim(std(J3)));
ideal localUnits=imap(q,namedUnits);
int j;print("pivot quotients");
for(j=1;j<=6;j++){print(vdim(std(J2+ideal(localUnits[j]))));}
quit;
"""
    out=run(code)
    assert out==["profile transfer","1","1","cut degree","34","ambient length","136",
                 "row2 length","34","row3 unit","0","pivot quotients"]+["0"]*6,out
    return dict(degree=34, ambient_finite_free_length=136, split_prime=1009,
                pretarget_exclusion="row 3 is a unit even before row 2 and localization",
                pivot_quotient_lengths=[0]*6,
                named_units=["hL_first_cofactor","hR_first_cofactor","zpL","zpR","detT","detM"])


def old_factors():
    prof,norm,factors=export_norm()
    digest=hashlib.sha256(sing(norm).encode()).hexdigest()
    assert digest=="a7da7036b1706df0e5582f21a43a35d56586c8a444617b45819ee9dc58acb471"
    out=[]
    large=None
    for k,f in enumerate(factors):
        if f.degree()==34:
            large=large_block(prof,f)
            continue
        if f.degree()==1 and not f[0]:
            continue
        code=fibre_source(f)+"""
poly fr=reduce(R[2,1]*py+R[2,2]*px,q0);
setring r;ideal target=j1,imap(q,fr);
ideal basis=std(target);
print(vdim(basis));
poly nx=reduce(y1,basis);poly ny=reduce(y2,basis);
print(string(nx));print(string(ny));
ideal rec=cut,y1-nx,y2-ny;ideal gg=std(rec);
print(size(reduce(target,gg))==0);print(size(reduce(rec,basis))==0);
quit;
"""
        rows=run(code)
        assert rows[-2:]==["1","1"] and int(rows[4])==f.degree(),[x[:60] for x in rows]
        rx,ry=map(es,rows[5:7]); assert not(rx.has(X,Y) or ry.has(X,Y))
        out+=solve_tag(f"affine_factor_{k}","affine recovered support",es(sing(f)),LEFT,[1,rx,ry,W])
    assert large and sum(x["projection_degree"] for x in out)==10
    return out,large,digest


def main():
    determinant_identity()
    affine,large,digest=old_factors()
    zero,zero_length=reconstruct_plane("affine_y3_zero")
    inf,inf_length=reconstruct_plane("infinity_y3_one")
    # Separate projective patch: right infinity with y3=0.
    right=s.Matrix([0,X,Y,0])
    mats=[s.Matrix.hstack(*[J[4*k:4*k+4,4*j:4*j+4]*frames[i][j]*[LEFT,right][i]
                             for i in (0,1)for j in (0,1)]) for k in (0,1)]
    f=[a.det(method="domain-ge") for a in mats]
    gcd=s.gcd(s.Poly(f[0].subs(X,1),Y,domain=s.QQ_I),s.Poly(f[1].subs(X,1),Y,domain=s.QQ_I))
    axis=any(v.subs({X:0,Y:1}) for v in f)
    assert gcd.degree()==0 and axis and zero_length==inf_length==4
    for x in affine+zero+inf:
        assert x["profile_ranks"]==[3,3] and x["joined_graph_rank"]==4
        assert x["literal_pretarget_rank"]==4 and x["relaxed_B_rank"]==4
    print(json.dumps(dict(
        fixed_left_normal=[1,2,6,10], field="Q(i)", row_minor_identity_verified=True,
        finite_support_norm_sha256=digest, regular_large_affine_factor=large,
        reconstructed_affine_factors=affine, affine_y3_zero=zero,
        right_infinity_y3_one=inf, right_infinity_y3_zero_excluded=True,
        surviving_lifts=0,
        scope="Entire fixed-left projective right-normal search in the literal H/pinned-profile problem; not the variable-left chart.",
    ),indent=2))


if __name__=="__main__":
    main()
