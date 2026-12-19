"""Replay the sparse full rank-one chart over Q(i), without expanding adj(T).

Default: check input size. --emit prints the exact Singular input.
--solve adds the Gröbner call and prints its trace.
"""
import argparse
import json
import re
import subprocess
import sys

from p05_doublet_carrier_rank4_both_two_nonpure_rank1_locus import code_for


NORMALS = "x1,x2,x3,y1,y2,y3"
RESPONSES = [*(f"hl{i}" for i in range(1, 5)), *(f"hr{i}" for i in range(1, 5))]
INVERSE = [f"g{i}" for i in range(1, 17)]
SCALES = ["rho", "om"]
VALUES = [f"u{i}" for i in range(1, 5)]
RIGHT = [f"vr{i}" for i in range(1, 5)]
UNITS = [f"z{i}" for i in range(1, 10)]
AUX = RESPONSES + INVERSE + SCALES + VALUES + RIGHT + UNITS


def replace_one(text, source, target):
    assert text.count(source) == 1, source
    return text.replace(source, target)


def generator(solve=False):
    base = code_for("full")
    base = replace_one(base, f"({NORMALS}),dp;", f"({NORMALS},{','.join(AUX)}),dp;")
    base = replace_one(base, "qring q=std(F);", "")
    base = replace_one(base, "M[i,j]=reduce(M[i,j],q0);", "M[i,j]=M[i,j];")
    base = replace_one(base, "return(reduce(det(M),q0));", "return(det(M));")
    for j, (h, g) in enumerate((("h0", "hl"), ("h1", "hr"))):
        base, count = re.subn(rf"^matrix {h}\[([^\n]+)$", rf"matrix saved{h}[\1", base, flags=re.M)
        assert count == 1
        var = ",".join(f"{g}{k}" for k in range(1, 5))
        base = replace_one(base, f"poly zp{j}=", f"matrix {h}[1][4]={var};poly zp{j}=")
    base, count = re.subn(r"^matrix Eseed.*$",
                          "matrix Eseed[2][8]=hl1,hl2,hl3,hl4,0,0,0,0,0,0,0,0,hr1,hr2,hr3,hr4;",
                          base, flags=re.M)
    assert count == 1
    base = replace_one(base, "poly dt=dc(T);matrix adjT=adj4(T);",
                       "matrix adjT[4][4]="+",".join(INVERSE)+";")
    base = replace_one(base, "-dt*C0*zp1", "-C0*zp1")
    # In this presentation adjT denotes the unknown inverse itself. The
    # common correction/amplitude scale is zp0*zp1, not det(T)*zp0*zp1.
    assert base.count("matrix adjM") == 1
    base = base[:base.index("matrix adjM")] + '''
matrix identity[4][4]=1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1;
matrix inv_error=T*adjT-identity;
matrix value[4][1]=u1,u2,u3,u4;
matrix ratio[2][1]=1,rho;
matrix direction[4][1]=rho*La[1,1],rho*La[2,1],Ra[1,1],Ra[2,1];
matrix incidence=B*value+D*ratio;
matrix absorption=value-om*direction;
matrix rightPivot[4][4]=B[5,1],B[5,2],B[5,3],B[5,4],
                          B[6,1],B[6,2],B[6,3],B[6,4],
                          B[9,1],B[9,2],B[9,3],B[9,4],
                          B[10,1],B[10,2],B[10,3],B[10,4];
matrix vRight[4][1]=vr1,vr2,vr3,vr4;
matrix dRight[4][1]=D[5,2],D[6,2],D[9,2],D[10,2];
matrix rightError=rightPivot*vRight+dRight;
poly pivotY=D[1,2]+B[1,1]*vr1+B[1,2]*vr2+B[1,3]*vr3+B[1,4]*vr4;
int j;
ideal links;
for(j=1;j<=4;j++){
  links[j]=h0[1,j]-savedh0[1,j];
  links[4+j]=h1[1,j]-savedh1[1,j];
}
ideal loc=hl1*z1-1,hr1*z2-1,zp0*z3-1,zp1*z4-1,du*z5-1,
          pivotY*z6-1,La[1,1]*z7-1,rho*z8-1,om*z9-1;
ideal eq=ideal(inv_error),ideal(incidence),ideal(absorption),ideal(rightError);
ideal all=F,links,eq,loc;
print("sparse full ideal ready");print(size(all));print(nvars(basering));
int maxd=0;int maxs=0;int sum=0;
for(j=1;j<=size(all);j++){
 if(deg(all[j])>maxd){maxd=deg(all[j]);}
 if(size(all[j])>maxs){maxs=size(all[j]);}
 sum=sum+size(all[j]);
}
print(maxd);print(maxs);print(sum);
'''
    if solve:
        base += '''
option(prot);
ideal g=slimgb(all); print("basis ready"); print(dim(g));print(g[1]==1);
'''
    return base + "quit;\n"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    parser.add_argument("--solve", action="store_true")
    args = parser.parse_args()
    code = generator(args.solve)
    if args.emit:
        print(code, end="")
        return
    if args.solve:
        completed = subprocess.run(["Singular", "-q"], input=code, text=True)
        sys.exit(completed.returncode)
    p = subprocess.run(["Singular", "-q"], input=code, text=True, capture_output=True, check=True)
    assert not p.stderr.strip(), p.stderr
    heading, *counts = p.stdout.splitlines()
    assert heading == "sparse full ideal ready", p.stdout
    assert list(map(int, counts)) == [55, 49, 5, 257, 2679], p.stdout
    print(json.dumps(dict(
        field="Q(i)", normal_variables=NORMALS.split(","),
        lifted_variables=49, generators=55,
        maximum_degree=5, maximum_terms_per_generator=257, total_terms=2679,
        generator_blocks=dict(profile=2, response=8, graph_inverse=16,
                              incidence=12, amplitude=4, right_pivot=4, units=9),
        ratio_and_amplitude_pivots="row 1 right projected correction and left amplitude coordinate 1",
        scope="Full six-normal chart on the selected units. Input certificate, not a dimension or unit ideal.",
    ), indent=2))


if __name__ == "__main__":
    main()
