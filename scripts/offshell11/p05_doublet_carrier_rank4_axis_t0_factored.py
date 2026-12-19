"""Four-coordinate t=0 profile chart with only the needed graph dual rows."""
import argparse
from hashlib import sha256
import json

import numpy as np
import sympy as sym
import subprocess

from p05_doublet_carrier_rank4_axis_t0_fibre import projection
from p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness import constants,inverse,rr,value
from p05_doublet_carrier_rank4_both_two_nonpure_transverse_residue import null
from p05_doublet_carrier_rank4_left_projection import ROOT
from p05_doublet_carrier_rank4_projection_axis_sharpness import X_LEFT,Y_H

INPUT = ("p05_doublet_carrier_rank4_axis_t0_fibre-20261202.json",
         "cc8737da159d9b585f29039ef5e90c8415e873a214936235f05920980d6cdef6")
VARS = ("x1,x2,x3,ell,y2,h0,h1,h2,k0,k1,k2,bL,bR,"
        "g00,g01,g02,g03,g10,g11,g12,g13,sL,tL,sR,ilam,iT,iM,iP,iz")

FACTORED = r'''
proc stack(matrix a,matrix b){
 return(concatrows(a,b));
}
proc concatrows(matrix a,matrix b){
 matrix c[4][ncols(a)];int i,j;
 for(i=1;i<=2;i++){for(j=1;j<=ncols(a);j++){c[i,j]=a[i,j];c[i+2,j]=b[i,j];}}
 return(c);
}
matrix H0[1][4]=h0,h1,h2,1;
matrix H1[1][4]=k0,k1,k2,1;
matrix HH[2][8]=h0,h1,h2,1,0,0,0,0,0,0,0,0,k0,k1,k2,1;
matrix E=HH*J;
matrix E0=submat(E,1,1,2,4);matrix E1=submat(E,1,5,2,4);
matrix L=stack(E0*P00,E1*P01);
matrix U=stack(E1*P11,E0*P10);
matrix GL=submat(L,1,1,4,2);matrix GR=submat(U,1,1,4,2);
matrix T[4][4];int i,j;
for(i=1;i<=4;i++){for(j=1;j<=2;j++){T[i,j]=GL[i,j];T[i,j+2]=GR[i,j];}}
matrix D[2][4]=g00,g01,g02,g03,g10,g11,g12,g13;
matrix want[2][4]=1,0,0,0,0,1,0,0;
matrix graph_eq=D*T-want;
matrix Z0[2][2]=1,bL,0,0;
matrix Z1[2][2]=0,0,1,bR;
matrix CL=stack(Z0*C00,Z0*C01);matrix CR=stack(Z1*C11,Z1*C10);
matrix AL=submat(L,1,3,4,1)*H0;matrix AR=submat(U,1,3,4,1)*H1;
matrix orbit=GL*D;
proc tn(matrix O){
 return(submat(O,1,1,2,4)*submat(N,1,1,4,2)+submat(O,3,1,2,4)*submat(N,5,1,4,2));
}
matrix Hs0=tn(AL-orbit*AL);matrix Hs1=tn(orbit*AR);
matrix Ht0=tn(orbit*CL-CL);matrix Ht1=tn(-orbit*CR);
matrix Hrows=sL*Hs0+tL*Ht0+sR*Hs1+Ht1;
matrix Pr0=H0*M0;matrix Pr1=H1*M1;
ideal I=R,profile_resultant,lambda1*y2+lambda0,
   bL*x3+x2,4*bR+y2,sR-sL*tL,ilam*lambda1-1,iT*det(T)-1,
   iM*det(submat(M0,1,1,3,3))*det(submat(M1,1,1,3,3))-1,
   iP*sL*tL-1,iz*x3-1;
for(i=1;i<=2;i++){for(j=1;j<=4;j++){I[size(I)+1]=graph_eq[i,j];}}
for(i=1;i<=2;i++){for(j=1;j<=2;j++){I[size(I)+1]=Hrows[i,j];}}
for(i=1;i<=3;i++){I[size(I)+1]=Pr0[1,i];I[size(I)+1]=Pr1[1,i];}
// Higher-dimensional, rank-drop/ramified or scale-pivot-boundary factors in this
// solve must be trimmed by the selected three-square scale pivot and Jacobian.
matrix sPivot[3][3]=Hs0[1,1],Ht0[1,1],Hs1[1,1],
                     Hs0[1,2],Ht0[1,2],Hs1[1,2],
                     Hs0[2,1],Ht0[2,1],Hs1[2,1];
'''


def circuit(mod13=False, solve=False, verify=False, gates=False):
    pro=projection().rsplit("quit;",1)[0]
    # The base profile circuit did not require the four deviation tables.
    from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Dlt
    from re import sub
    def emit(a):
        return ",".join(sub(r"\*\*(\d+)",r"^(\1)",str(w)).replace("I","ii").replace(" ","") for w in a)
    extra="".join(f"matrix C{i}{j}[2][4]={emit(Dlt[i][j])};"for i in range(2)for j in range(2))
    variables=VARS if not gates else VARS+",rA,rB,rC,lGate,iMr,aL0,aL1,aR0,aR1"
    pro=pro.replace("(y2,ell,x1,x2,x3),dp;",f"({variables}),dp;")
    pro+=extra+FACTORED
    if gates:
        pro=pro.replace("ideal I=R,profile_resultant,lambda1*y2+lambda0,","""
ideal I=rA-(a*f-d*c),rB-(a*e-d*b),rC-(b*f-e*c),rA^2-rB*rC,F[1],F[2],lGate-lambda1,
""").replace("ilam*lambda1-1","ilam*lGate-1").replace(
            "iM*det(submat(M0,1,1,3,3))*det(submat(M1,1,1,3,3))-1",
            "iM*det(submat(M0,1,1,3,3))-1,iMr*det(submat(M1,1,1,3,3))-1")
        pro=pro.replace("matrix Hs0=tn(AL-orbit*AL);matrix Hs1=tn(orbit*AR);","""
matrix alphaL[2][1]=aL0,aL1;matrix alphaR[2][1]=aR0,aR1;
matrix aeL=alphaL-D*submat(L,1,3,4,1);
matrix aeR=alphaR-D*submat(U,1,3,4,1);
matrix Hs0=tn(AL-GL*alphaL*H0);matrix Hs1=tn(GL*alphaR*H1);
""").replace("for(i=1;i<=2;i++){for(j=1;j<=4;j++){I[size(I)+1]=graph_eq[i,j];}}",
"""for(i=1;i<=2;i++){I[size(I)+1]=aeL[i,1];I[size(I)+1]=aeR[i,1];}
for(i=1;i<=2;i++){for(j=1;j<=4;j++){I[size(I)+1]=graph_eq[i,j];}}""")
    if mod13:
        pro=pro.replace("ring r=(0,ii)","ring r=13").replace("minpoly=ii^2+1;","number ii=5;")
    if verify:
        x=marker(gates)
        # Evaluate values and the rectangular Jacobian at the already marked point.
        pro+=r'''
proc at(poly v){
'''
        pro+="\n".join(f"v=subst(v,{k},{int(a)});"for k,a in x.items())
        pro+=r'''
return(v);}
matrix jTest=jacob(I);matrix jAt[nrows(jTest)][ncols(jTest)];
for(i=1;i<=size(I);i++){print(number(at(I[i])));}
for(i=1;i<=nrows(jTest);i++){for(j=1;j<=ncols(jTest);j++){jAt[i,j]=at(jTest[i,j]);}}
print("jacobian");print(rank(jAt));print(number(at(det(sPivot))));
'''
    else:
        pro+=r'''
print("input");print(nvars(basering));print(size(I));int dd,nn;
for(i=1;i<=size(I);i++){if(deg(I[i])>dd){dd=deg(I[i]);}nn=nn+size(I[i]);}
print(dd);print(nn);
'''
        if solve:
            pro+=r'''
timer=1;option(prot);
print("basis-start");ideal gb=slimgb(I);print("basis-returned");print(dim(gb));print(vdim(gb));
print(size(gb));print(timer);
'''
    return pro+"\nquit;\n"


def marker(gates=False):
    p=13
    c=constants(p)
    J,pf=c["join"],c["profiles"]
    n=[X_LEFT,Y_H]
    M=[np.column_stack([J[4*k:4*k+4,4*j:4*j+4] @ pf[i][j] @ n[i]
                        for i in range(2)for j in range(2)])%p for k in range(2)]
    h=[null(v.T)[0]for v in M]
    assert all(int(v[-1])==1 for v in h)
    E=np.array([list(h[0])+[0]*4,[0]*4+list(h[1])])@J%p
    V=[np.concatenate([E[:,4*j:4*j+4]@pf[i][j]for j in order])%p
       for i,order in enumerate(((0,1),(1,0)))]
    T,td=inverse(np.column_stack([B[:,:2] for B in V]))
    g=value(T[:2]).flatten().tolist()
    d0,d1=[rr(a[:3,:3])[1][2]for a in M]
    x,y=X_LEFT,Y_H
    out=dict(zip(VARS.split(","), [*x[1:],0,y[2],*h[0][:3],*h[1][:3],
            -x[2]*pow(x[3],-1,p)%p,-y[2]*pow(y[3],-1,p)%p,
            *g,1,11,11,pow(6,-1,p),pow(td.a,-1,p),pow(d0*d1,-1,p),
            pow(11,-1,p),pow(x[3],-1,p)]))
    if gates:
        out["iM"]=pow(d0,-1,p)
        out.update(rA=10,rB=8,rC=6,lGate=6,iMr=pow(d1,-1,p))
        aa=[[int(a)%p for a in value(T[:2])@B[:,2]] for B in V]
        out.update(zip(("aL0","aL1","aR0","aR1"),aa[0]+aa[1]))
    return out


def audit(data):
    def execute(src):
        run=subprocess.run(["Singular","-q"],input=src,text=True,capture_output=True,check=True)
        assert not run.stderr and "?" not in run.stdout,run.stderr or run.stdout
        return run.stdout.splitlines()
    meta={}
    for name,mod,g in (("direct_split",True,False),("gated_Qi",False,True)):
        out=execute(circuit(mod,gates=g))
        assert out[0]=="input"
        meta[name]=dict(zip(("variables","generators","max_degree","terms"),map(int,out[1:])))
    marks={}
    for n,g in (("direct",False),("gated",True)):
        out=execute(circuit(True,verify=True,gates=g))
        assert out[:-3]==["0"]*(38 if g else 29) and out[-3]=="jacobian"
        assert out[-2:]==[str(38 if g else 29),"5"]
        marks[n]=dict(residuals=0,jacobian_rank=int(out[-2]),selected_H_scale_pivot=int(out[-1]))

    L,v=sym.symbols("ell y2")
    y1=sym.Symbol("y1")
    left=L-sum((j+1)*a for j,a in enumerate(X_LEFT[1:]))
    g=[]
    for f in data["marked_left_subfibre"]["profile_equations"]:
        # 10 is the inverse of 4 in F13.
        expr=sym.sympify(f).subs(y1,10*(left-5*v))
        g.append(sym.Poly(expr,v,L,modulus=13).as_expr())
    (a,b,c),(d,e,f)=[sym.Poly(q,v).all_coeffs()for q in g]
    lam=sym.Poly(a*e-d*b,L,modulus=13)
    mu=sym.Poly(a*f-d*c,L,modulus=13)
    q=mu**2-lam*sym.Poly(b*f-e*c,L,modulus=13)
    assert q.degree()==4 and q.gcd(lam).degree()==q.gcd(q.diff()).degree()==0
    assert q.monic().as_expr()==sym.sympify(data["marked_left_subfibre"]["ell_squarefree_eliminant_mod_13"])
    return dict(
        input_t0_fibre_sha256=INPUT[1], split_prime=13,
        left_residue=X_LEFT,right_residue=Y_H,
        coefficient_circuit_size=meta,marked_chart_checks=marks,
        profile_projection=dict(
            resultant_at_marker=str(q.as_expr()),lambda1_at_marker=str(lam.as_expr()),
            lambda0_at_marker=str(mu.as_expr()),
            resultant_square_free=True,resultant_coprime_to_lambda1=True,
            generic_profile_sheets=4,
            scope="Right profile separation over the left-normal R divisor, not H fibre separation across left points.",
        ),
        solver_result="No returned basis or finite length in the direct F13 or gated Q(i) probes.",
        unresolved_open_boundaries=["lambda1=0","selected H-scale pivot zero","normal Jacobian zero"],
    )



def main():
    p=argparse.ArgumentParser()
    p.add_argument("--mod13",action="store_true")
    p.add_argument("--solve",action="store_true")
    p.add_argument("--gates",action="store_true")
    p.add_argument("--audit",action="store_true")
    p.add_argument("--verify",action="store_true")
    args=p.parse_args()
    file,digest=INPUT
    raw=(ROOT/"docs/11d-offshell-work/P05"/file).read_bytes()
    assert sha256(raw).hexdigest()==digest
    if args.audit:
        print(json.dumps(audit(json.loads(raw)),indent=2))
        return
    if args.verify:
        assert args.mod13 and not args.solve
    print(circuit(args.mod13,args.solve,args.verify,args.gates),end="")


if __name__=="__main__":
    main()
