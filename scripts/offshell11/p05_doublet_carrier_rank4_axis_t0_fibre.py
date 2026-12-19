"""Single t=0 specialization of the five-equation H/R chart."""
import argparse
from hashlib import sha256
import json

from p05_doublet_carrier_rank4_axis_curve_support import short_circuit
from p05_doublet_carrier_rank4_projection_axis_sharpness import X_LEFT, Y_H
from p05_doublet_carrier_rank4_left_projection import ROOT, J, frames, convert

BRANCH = ("p05_doublet_carrier_rank4_axis_curve_branch-20261202.json",
          "724244e5a0090e15464a3bd10ebcff3fc8de8458c89af836ff7b7445f8d009a2")
AXIS = r'''
proc axisVal(int q,int a,int b){
  matrix u[4][1]=a,b,0,0;
  matrix C=concat(submat(J,q,1,4,4)*P00*n0,submat(J,q,5,4,4)*P01*n0,
     submat(J,q,1,4,4)*P10*u,submat(J,q,5,4,4)*P11*u);
  return(dc(C));
}
poly a=axisVal(1,0,1);poly c=axisVal(1,1,0);poly b=axisVal(1,1,1)-a-c;
poly d=axisVal(5,0,1);poly f=axisVal(5,1,0);poly e=axisVal(5,1,1)-d-f;
poly R=(a*f-d*c)^2-(a*e-d*b)*(b*f-e*c);
ideal base=F[1],F[2],R;
print("base-terms");
print(size(F[1]));print(size(F[2]));print(size(R));
ideal basegb=std(base);print("base-dimension");print(dim(basegb));print(size(basegb));print(timer);
'''
TRANSPORT = r'''
qring qp=basegb;
ideal q0=std(ideal(0));
'''
H = r'''
matrix Z=m12(4,4,3);
print("H-column-terms");
int ii0,jj0,kk0;
for(jj0=1;jj0<=4;jj0++){
  int total;total=0;
  for(ii0=1;ii0<=4;ii0++){total=total+size(Z[ii0,jj0]);}
  print(total);
}
print(timer);
ideal w;
matrix cof[3][3];
for(jj0=1;jj0<=4;jj0++){
 for(ii0=1;ii0<=3;ii0++){int wcol;wcol=0;for(kk0=1;kk0<=4;kk0++){if(kk0!=jj0){wcol++;cof[ii0,wcol]=Z[ii0,kk0];}}}
 w[jj0]=(-1)^(jj0+4)*dc(cof);
}
print("scale-cofactor-terms");for(jj0=1;jj0<=4;jj0++){print(size(w[jj0]));}
print(timer);
poly DH;
for(jj0=1;jj0<=4;jj0++){DH=reduce(DH+Z[4,jj0]*w[jj0],q0);}
poly QH=reduce(-x3*w[1]*w[2]+4*w[3]*w[4],q0);
print("H-equation-terms");print(size(DH));print(size(QH));print(timer);
'''
BASIS = r'''
setring r;
ideal complete=base,imap(qp,DH),imap(qp,QH);
print("pre-jacobian-basis-start");
option(prot);
ideal fullbasis=slimgb(complete);
option(noprot);
print("pre-jacobian-basis-returned");
print(dim(fullbasis));print(size(fullbasis));print(timer);
matrix Jac=jacob(complete);
qring qf=fullbasis;
ideal q0=std(ideal(0));
matrix Jf=imap(r,Jac);
poly Jacdet=dc(Jf);
setring r;
poly Jacdet=imap(qf,Jacdet);
LIB "elim.lib";
list L=sat(fullbasis,ideal(Jacdet));
ideal eta=std(L[1]);
print("jacobian-inverted-fibre");print(dim(eta));print(vdim(eta));print(timer);
'''
SHAPE = r'''
if(dim(eta)==0 && vdim(eta)>0){
  // Adjoin an exact linear form, then eliminate to the single-coordinate algebra.
  ring shapedp=CHAR,(y1,y2,x1,x2,x3,ell),dp;
  MINPOLY
  ideal psi=std(imap(r,eta)+ideal(ell-(x1+2*x2+3*x3+4*y1+5*y2)));
  int shapelen=vdim(psi);
  ring lexr=CHAR,(y1,y2,x1,x2,x3,ell),lp;
  MINPOLY
  ideal lexPsi=fglm(shapedp,psi);
  ideal elimEll=eliminate(lexPsi,y1*y2*x1*x2*x3);
  poly charge=elimEll[1];
  print("linear-form");print(deg(charge));print(deg(gcd(charge,diff(charge,ell))));
  print(string(charge));print(deg(charge)==shapelen && gcd(charge,diff(charge,ell))==1);
}
'''


PROJECT_PROFILE = r"""
// ell is a retained projection variable; y2 is the eliminated variable.
poly y1=(ell-x1-2*x2-3*x3-5*y2)/4;
"""
PROJECT_END = r"""
poly ap=subst(diff(diff(F[1],y2),y2),y2,0)/2;
poly bp=subst(diff(F[1],y2),y2,0);
poly cp=subst(F[1],y2,0);
poly dp0=subst(diff(diff(F[2],y2),y2),y2,0)/2;
poly ep=subst(diff(F[2],y2),y2,0);
poly fp=subst(F[2],y2,0);
poly lambda1=ap*ep-dp0*bp;
poly lambda0=ap*fp-dp0*cp;
poly profile_resultant=lambda0^2-lambda1*(bp*fp-ep*cp);
ideal left_profile_projection=R,profile_resultant;
// Invert lambda1 to recover y2=-lambda0/lambda1 and y1 from ell.
"""


def projection():
    code=short_circuit(False).split("matrix jM0=",1)[0]
    code=code.replace("(y1,y2,y3,y0,x0,x1,x2,x3),(dp(2),dp(2),dp(4));",
                      "(y2,ell,x1,x2,x3),dp;")
    code=code.replace("ideal q0=std(ideal(0));",
                      "ideal q0=std(ideal(0));poly x0=1;poly y0=1;poly y3=4;"+PROJECT_PROFILE)
    left=AXIS.split('ideal base=')[0]
    return code+left+PROJECT_END+"quit;\n"



def generate(mod13=False,stage="search"):
    code=short_circuit(mod13)
    char,mp=("13","") if mod13 else ("(0,ii)","minpoly=ii^2+1;")
    code=code.replace(f"ring r={char},(y1,y2,y3,y0,x0,x1,x2,x3),(dp(2),dp(2),dp(4));",
                      f"ring r={char},(y1,y2,x1,x2,x3),(dp(2),dp(3));")
    code=code.replace("ideal q0=std(ideal(0));",
                      "ideal q0=std(ideal(0));poly x0=1;poly y0=1;poly y3=4;timer=1;")
    head,core=code.split("matrix jM0=",1)
    # m12's last eight rows are transverse pins, not part of this fibre.
    core=core.split("   for(i=1;i<=2;i++){for(j=1;j<=4;j++){qq")[0]+" }\n return(Z);\n}\n"
    names=("J","N","n0","n1","C0","C1","P00","P01","P10","P11","M0","M1")
    mid=TRANSPORT+"".join(f"matrix {v}=imap(r,{v});\n" for v in names)
    mid+="poly x0=1;poly y0=1;poly y3=4;\n"
    result=head+AXIS
    if stage in ("coefficients","search","shape"):
        result+=mid+"matrix jM0="+core+H
    if stage in ("search","shape"):
        result+=BASIS
    if stage=="shape":
        result+=SHAPE.replace("CHAR",char).replace("MINPOLY",mp)
    return result+"quit;\n"


def marker_profile(branch):
    """Completely solve the rank-four profile subfibre over the *marked* left lift."""
    from itertools import product
    import sympy as s
    from flint import nmod_mat,nmod_poly
    from p05_doublet_carrier_rank4_axis_curve_branch import const,eval_system,inverse,mm
    P=13
    u,v,L=s.symbols("y1 y2 ell")
    j=J.applyfunc(convert)
    pf=[[M.applyfunc(convert)for M in side]for side in frames]
    ns=[s.Matrix(X_LEFT),s.Matrix([1,u,v,4])]
    f=[s.Poly(s.Matrix.hstack(*[j[4*k:4*k+4,4*q:4*q+4]*pf[i][q]*ns[i]
            for i in range(2)for q in range(2)]).det(method="domain-ge"),u,v,modulus=P)
       for k in range(2)]
    top=[[int(a.coeff_monomial(m))%P for m in (u*u,u*v,v*v)]for a in f]
    (a,b,c),(d,e,f0)=top
    da=(a*e-b*d)%P
    db=(da*(e*c-b*f0)+(a*f0-d*c)**2)%P
    assert da and db
    gb=s.groebner([p.as_expr()for p in f],u,v,modulus=P,order="grevlex")
    assert {tuple(g.LM(order=gb.order).exponents) for g in gb.polys}=={(2,0),(1,1),(0,3)}
    base=[1,u,v,v*v]
    ell=sum((i+1)*e for i,e in enumerate(X_LEFT[1:]))+4*u+5*v
    cols=[s.Poly(gb.reduce(ell*w)[1],u,v,modulus=P)for w in base]
    mat=s.Matrix([[int(g.coeff_monomial(m))%P for g in cols]for m in base])
    pol=s.Poly(mat.charpoly(L).as_expr(),L,modulus=P)
    assert pol.degree()==4 and pol.gcd(pol.diff()).degree()==0
    # Exhausting this tiny auxiliary rope is safe: the four distinct roots
    # and the rank-four basis certify full geometric support of this subfibre.
    pts=[]
    cst=const(1)
    for y1,y2 in product(range(P),repeat=2):
        ev={u:y1,v:y2}
        if any(p.eval(ev)%P for p in f):
            continue
        data=[*X_LEFT[1:],y1,y2]
        e0,j0=eval_system(cst,[nmod_poly([v0],P)for v0 in data],nmod_poly([],P),True)
        ee=[int(q[0])for q in e0]
        jac=int(nmod_mat([[int(q[0])for q in row]for row in j0],P).det())
        pts.append(dict(right_normal=[1,y1,y2,4],ell=int(ell.subs(ev))%P,
                        H_residuals=ee[2:4],five_square_jacobian=jac))
    assert len(pts)==4 and len({pt["ell"] for pt in pts})==4
    assert all(pol.eval(pt["ell"])==0 for pt in pts)
    assert all(pt["H_residuals"]==[0,0] if tuple(pt["right_normal"])==Y_H
               else pt["H_residuals"][0] and pt["H_residuals"][1] for pt in pts)
    mark=next(pt for pt in pts if tuple(pt["right_normal"])==Y_H)
    assert mark["five_square_jacobian"] and mark["ell"]==0

    def interpolation(which):
        q=s.Poly(0,L,modulus=P)
        for pt in pts:
            ei=pt["ell"]
            other=[v0["ell"]for v0 in pts if v0["ell"]!=ei]
            denom=int(s.prod(ei-ej for ej in other))%P
            q+=s.Poly(pt["right_normal"][which]*pow(denom,-1,P)*s.prod(L-ej for ej in other),L,modulus=P)
        assert all((q.eval(p["ell"])-p["right_normal"][which])%P==0 for p in pts)
        return str(q.as_expr())

    # The same four simple profile factors at the exact marked left point.
    left=branch["base_lift_mod_p_power"][:3]
    kmax=branch["p_precision"]
    mod=P**kmax
    def port(point):
        out=point["right_normal"][1:3]
        k=1
        while k<kmax:
            k=min(k*2,kmax)
            m=P**k
            vals=[nmod_poly([a],m)for a in [*left,*out]]
            F=const(k)
            v,j=eval_system(F,vals,nmod_poly([],m),True)
            q=mm(inverse([row[3:]for row in j[:2]],m,1), [[u0]for u0 in v[:2]])
            out=[(a-int(b0[0][0]))%m for a,b0 in zip(out,q)]
            v=eval_system(F,[nmod_poly([a],m)for a in [*left,*out]],nmod_poly([],m))
            assert not any(v[:2])
        return out
    for pt in pts:
        pt["right_y1_y2_mod_p_power"]=port(pt)
        pt["ell_mod_p_power"]=(sum((k+1)*w for k,w in enumerate(left))+
                             4*pt["right_y1_y2_mod_p_power"][0]+5*pt["right_y1_y2_mod_p_power"][1])%mod
    assert mark["right_y1_y2_mod_p_power"]==branch["base_lift_mod_p_power"][3:]
    shape=nmod_poly([1],mod)
    for pt in pts:
        shape*=nmod_poly([-pt["ell_mod_p_power"],1],mod)
    assert [int(a)%P for a in shape]==[0,6,8,11,1]
    leftform=sum((k+1)*v for k,v in enumerate(X_LEFT[1:]))
    (a0,b0,c0),(a1,b1,c1)=[s.Poly(q.as_expr().subs(u,(-leftform-5*v)*10),
                                            v,modulus=P).all_coeffs()for q in f]
    p1,p0=int(a0*b1-a1*b0)%P,int(a0*c1-a1*c0)%P
    assert p1 and -p0*pow(p1,-1,P)%P==Y_H[2]
    return dict(
        left=X_LEFT,left_profile_pivots=[da,db],
        profile_equations=[str(v.as_expr())for v in f],
        right_profile_rank=4, multiplication_basis=["1","y1","y2","y2^2"],
        ell_multiplication_mod_13=[[int(a) for a in row] for row in mat.tolist()],ell_squarefree_eliminant_mod_13=str(pol.as_expr()),
        y1_shape_mod_13=interpolation(1),y2_shape_mod_13=interpolation(2),
        all_geometric_right_profile_residues=pts,
        exact_lift_right_profile_length=4, exact_lift_H_length=1,
        projected_right_recovery_lambda1_lambda0_mod_13=[p1,p0],
        p_precision=kmax, ell_characteristic_polynomial_mod_p_power_low_to_high=[int(a)for a in shape],
        scope="Fixed y3=4 y0 over the exact marked left point only, not the five-variable chart fibre.",
    )



def main():
    p=argparse.ArgumentParser()
    p.add_argument("--mod13",action="store_true")
    p.add_argument("--stage",choices=("base","coefficients","search","shape"),default="search")
    p.add_argument("--bound",action="store_true")
    p.add_argument("--marker-profile",action="store_true")
    p.add_argument("--project-profile",action="store_true")
    a=p.parse_args()
    name,sha=BRANCH
    data=(ROOT/"docs/11d-offshell-work/P05"/name).read_bytes()
    assert sha256(data).hexdigest()==sha
    if a.project_profile:
        print(projection(),end="")
    elif a.bound or a.marker_profile:
        b=json.loads(data)
        assert b["raw_five_square_determinant_mod_13"]==8
        parent=(ROOT/"docs/11d-offshell-work/P05"/"p05_doublet_carrier_rank4_axis_curve_support-20261202.json").read_bytes()
        assert sha256(parent).hexdigest()==b["source_sha256"]
        e=json.loads(parent)
        print(json.dumps(dict(
            input_branch_sha256=sha, fibre="x0=y0=1, y3=4, invert five-square Jacobian",
            residue_at_marked_point=b["residue_point"],marked_local_length=1,
            marked_raw_jacobian_mod_13=b["raw_five_square_determinant_mod_13"],
            geometric_fibre_dimension=0, geometric_fibre_reduced=True,
            projective_bezout_bound_for_isolated_fibre_points=e["right_projection_degree_upper_bound"],
            exact_fibre_length="not computed",separator_ell_residue=b["coordinate_leading_jets_mod_13"]["ell"][0],
            scope="Entire affine Jacobian-inverted five-equation fibre is finite reduced. The marked residue alone does not certify global or fibre separation.",
            **({"marked_left_subfibre":marker_profile(b)} if a.marker_profile else {}),
        ),indent=2))
    else:
        print(generate(a.mod13,a.stage),end="")


if __name__=="__main__":
    main()
