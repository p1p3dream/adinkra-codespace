"""Small literal pinned-profile system on the certified H/R curve chart."""
import argparse
from hashlib import sha256
from pathlib import Path

import sympy as s

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Dlt, Hn
from p05_doublet_carrier_rank4_left_projection import J, ROOT, convert, frames

CURVE = ("p05_doublet_carrier_rank4_axis_curve_support-20261202.json",
         "141847bc81b11d265e82862bdcf720937de55e068e8a02c0438b44834d867816")
VARS = ("u,h0,h1,h2,k0,k1,k2,bL,bR,sL,sR,tL,"
        "x1,x2,x3,y1,y2,y3,v00,v01,v02,v03,v10,v11,v12,v13,iT,iz,it,is0")


def generate(mod13=False, solve=None, linear_pins=False):
    j=J
    pf=frames
    tn=Hn[0][0][6:12,:].row_join(Hn[0][1][6:12,:])
    N=s.Matrix.hstack(*tn.nullspace())

    def emit(a):
        if mod13:
            a=a.applyfunc(convert)
        from re import sub
        return ",".join(sub(r"\*\*(\d+)", r"^(\1)", str(t)).replace("I","ii").replace(" ","") for t in a)

    def matrix(name,a):
        return f"matrix {name}[{a.rows}][{a.cols}]={emit(a)};"

    xvars=VARS
    if linear_pins:
        more=",".join(f"w{k}" for k in range(8))
        xvars=VARS.replace("iT,iz,it,is0",more+",iT,iz,it,is0")
    ring=f"ring r={13 if mod13 else '(0,ii)'},({xvars}),dp;"
    lines=[ring]
    if not mod13:
        lines+=["minpoly=ii^2+1;"]
    lines+=["short=0;",matrix("J",j),matrix("Jinv",j.inv()),matrix("N",N)]
    lines+=[matrix(f"P{i}{k}",pf[i][k]) for i in range(2) for k in range(2)]
    lines+=[matrix(f"C{i}{k}",Dlt[i][k]) for i in range(2) for k in range(2)]
    lines+=["matrix n0[4][1]=1,x1,x2,x3;matrix n1[4][1]=1,y1,y2,y3;"
            "matrix na[4][1]=1,u,0,0;"]
    lines += [r'''
proc block(matrix x,int a,int b,int c,int d){
 matrix w[c][d];int i,j;for(i=1;i<=c;i++){for(j=1;j<=d;j++){w[i,j]=x[a+i-1,b+j-1];}}return(w);}
proc stack(matrix x,matrix y){matrix z[4][ncols(x)];int i,j;
for(i=1;i<=2;i++){for(j=1;j<=ncols(x);j++){z[i,j]=x[i,j];z[i+2,j]=y[i,j];}}return(z);}
proc stackcol(matrix a,matrix b,matrix c,matrix d){matrix z[4][4];int k;
for(k=1;k<=4;k++){z[k,1]=a[k,1];z[k,2]=b[k,1];z[k,3]=c[k,1];z[k,4]=d[k,1];}return(z);}
proc xy(matrix a,matrix b){matrix z[4][2];int k;
for(k=1;k<=4;k++){z[k,1]=a[k,1];z[k,2]=b[k,1];}return(z);}
proc topnull(matrix M){
 // If M=[A;B], this is [-B adj(A) | det(A) I].
 matrix A=block(M,1,1,2,2);matrix B=block(M,3,1,2,2);
 matrix C[2][2]=A[2,2],-A[1,2],-A[2,1],A[1,1];
 C=-B*C;poly d=det(A);
 matrix V[2][4]=C[1,1],C[1,2],d,0,C[2,1],C[2,2],0,d;
 return(V);
}
matrix H0[1][4]=h0,h1,h2,1;matrix H1[1][4]=k0,k1,k2,1;
matrix HH[2][8]=h0,h1,h2,1,0,0,0,0,0,0,0,0,k0,k1,k2,1;
matrix E=HH*J;
matrix E0=block(E,1,1,2,4);matrix E1=block(E,1,5,2,4);
matrix U00=P00*n0;matrix U10=P10*n1;matrix U01=P01*n0;matrix U11=P11*n1;
matrix W0=xy(U00,U10);matrix W1=xy(U01,U11);
matrix HL0=block(J,1,1,4,4);matrix HL1=block(J,1,5,4,4);
matrix HR0=block(J,5,1,4,4);matrix HR1=block(J,5,5,4,4);
matrix MA0=stackcol(HL0*U00,HL1*U01,HL0*P10*na,HL1*P11*na);
matrix MA1=stackcol(HR0*U00,HR1*U01,HR0*P10*na,HR1*P11*na);
matrix M0=stackcol(HL0*U00,HL1*U01,HL0*U10,HL1*U11);
matrix M1=stackcol(HR0*U00,HR1*U01,HR0*U10,HR1*U11);
matrix L=stack(E0*P00,E1*P01);matrix R=stack(E1*P11,E0*P10);
matrix GL=block(L,1,1,4,2);matrix GR=block(R,1,1,4,2);
matrix T[4][4];int i,j;
for(i=1;i<=4;i++){for(j=1;j<=2;j++){T[i,j]=GL[i,j];T[i,j+2]=GR[i,j];}}
matrix z0[2][2]=1,bL,0,0;matrix z1[2][2]=0,0,1,bR;
matrix YL=sL*block(L,1,3,4,1)*H0-tL*stack(z0*C00,z0*C01);
matrix YR=sR*block(R,1,3,4,1)*H1-stack(z1*C11,z1*C10);
matrix V0[2][2]=v00,v01,v02,v03;matrix V1[2][2]=v10,v11,v12,v13;
matrix N0=topnull(W0);matrix N1=topnull(W1);
matrix Z0=V0*N0;matrix Z1=V1*N1;
matrix U[2][8];for(i=1;i<=2;i++){for(j=1;j<=4;j++){U[i,j]=Z0[i,j];U[i,j+4]=Z1[i,j];}}
matrix Q=U*Jinv;
matrix QL=block(Q,1,1,2,4);matrix QR=block(Q,1,5,2,4);
matrix Eqs=GL*QL+GR*QR+YL-YR;
matrix O=GL*QL+YL;
matrix K=block(O,1,1,2,4)*block(N,1,1,4,2)+block(O,3,1,2,4)*block(N,5,1,4,2);
matrix PH0=E0*W0;matrix PH1=E1*W1;
ideal I=bL*x3+x2,bR*y3+y2,sR-sL*tL,det(MA0),det(MA1);
for(i=1;i<=2;i++){for(j=1;j<=2;j++){I[size(I)+1]=PH0[i,j];I[size(I)+1]=PH1[i,j];I[size(I)+1]=K[i,j];}}
for(i=1;i<=4;i++){for(j=1;j<=4;j++){I[size(I)+1]=Eqs[i,j];}}
poly chartT=det(T);
poly chartZ=x3*y3;
poly chartW0=det(block(W0,1,1,2,2));poly chartW1=det(block(W1,1,1,2,2));
poly chartH0=det(block(M0,1,1,3,3));poly chartH1=det(block(M1,1,1,3,3));
I=I,iT*chartT-1,iz*chartZ-1,it*tL-1,is0*sL-1;
''']
    if linear_pins:
        lines[-1]=lines[-1].replace(
            "matrix Z0=V0*N0;matrix Z1=V1*N1;",
            "matrix Z0[2][4]=w0,w1,v00,v01,w2,w3,v02,v03;"
            "matrix Z1[2][4]=w4,w5,v10,v11,w6,w7,v12,v13;"
            "matrix pins0=Z0*W0;matrix pins1=Z1*W1;"
        ).replace("I=I,iT*chartT-1", "for(i=1;i<=2;i++){for(j=1;j<=2;j++){I[size(I)+1]=pins0[i,j];I[size(I)+1]=pins1[i,j];}}\nI=I,iT*chartT-1")
    lines+=["// Solver envelope omits further profile, slot and axis units; this only enlarges it."]
    lines+=[r'''
print("input");print(nvars(basering));print(size(I));
int n,d;int f;for(i=1;i<=size(I);i++){n=n+size(I[i]);if(deg(I[i])>d){d=deg(I[i]);}}
print(d);print(n);
''']
    if solve:
        lines+=["timer=1;option(prot);","print(\"basis-start\");",f"ideal basis={solve}(I);",
                "print(\"basis-returned\");print(size(basis));print(dim(basis));print(vdim(basis));"
                "print(reduce(1,basis)==0);print(timer);"]
    lines+=["quit;"]
    return "\n".join(lines)+"\n"


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--mod13",action="store_true")
    p.add_argument("--linear-pins",action="store_true")
    p.add_argument("--solver",choices=["std","slimgb","sba"])
    p.add_argument("--out",type=Path)
    a=p.parse_args()
    name,dig=CURVE
    assert sha256((ROOT/"docs/11d-offshell-work/P05"/name).read_bytes()).hexdigest()==dig
    data=generate(a.mod13,a.solver,a.linear_pins)
    if a.out:
        a.out.write_text(data)
    else:
        print(data,end="")


if __name__=="__main__":
    main()
