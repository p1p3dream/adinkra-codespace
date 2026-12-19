"""Projective left-normal elimination using the archived second H witness.

Default: build and verify the finite-degree coefficient certificate over F13.
--emit: emit the raw variable-left circuit over Q(i), without running it.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json
import re
import subprocess
from pathlib import Path

import numpy as np
import sympy as s

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Dlt, Hn
from p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness import SEEDS
from p05_six_rank_four_tn_free_one_pure_curve import J, frames

P, I_IMAGE, DEG = 13, 5, 38
COFACTORS = ((1, 1), (4, 4), (2, 1), (1, 2), (3, 3))
ROWS = tuple(combinations(range(1, 7), 4))[:6]
LEFT = (1, *SEEDS[1]["param"][:3])
WITNESS = "dce315a14a695d4ab2506be65cb2fc574cae1ee463208cd3725093e35b66ec9d"
WITNESS_NAME = "p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness-20261202.json"
Y = s.symbols("y1 y2 y3 y0")
X = s.symbols("x1 x2 x3")
ROOT = Path(__file__).resolve().parents[2]
PROFILE_WORDS = ((0, 0), (1, 0), (0, 1), (0, 2))


CORE = """
proc nf(matrix M) {int i,j;for(i=1;i<=nrows(M);i++){for(j=1;j<=ncols(M);j++){M[i,j]=reduce(M[i,j],q0);}}return(M);}
// No division or pivot in the polynomial determinant.
proc dc(matrix M){
 int ii,jj,k;poly p;
 if(nrows(M)==1){return(M[1,1]);}
 matrix C[nrows(M)-1][ncols(M)-1];
 for(ii=1;ii<=ncols(M);ii++){
   for(jj=2;jj<=nrows(M);jj++){for(k=1;k<ncols(M);k++){
     if(k<ii){C[jj-1,k]=M[jj,k];}else{C[jj-1,k]=M[jj,k+1];}
   }}
   p=reduce(p+(-1)^(ii+1)*M[1,ii]*dc(C),q0);
 }
 return(p);
}
proc adj4(matrix M){matrix A[4][4];int i,j,a,b,u,v;matrix C[3][3];for(i=1;i<=4;i++){for(j=1;j<=4;j++){u=0;for(a=1;a<=4;a++){if(a!=j){u++;v=0;for(b=1;b<=4;b++){if(b!=i){v++;C[u,v]=M[a,b];}}}}A[i,j]=(-1)^(i+j)*dc(C);}}return(A);}

proc submat(matrix AA,int a,int b,int c,int d){matrix H[c][d];int i,j;for(i=1;i<=c;i++){for(j=1;j<=d;j++){H[i,j]=AA[a+i-1,b+j-1];}}return(H);}
proc concat(matrix aa,matrix bb,matrix cc,matrix dd){int k;matrix MM[4][4];for(k=1;k<=4;k++){MM[k,1]=aa[k,1];MM[k,2]=bb[k,1];MM[k,3]=cc[k,1];MM[k,4]=dd[k,1];}return(MM);}
matrix uN=submat(N,1,1,4,2);matrix dN=submat(N,5,1,4,2);
proc m12(int hi,int hj,int ar){
 matrix H0=submat(jM0,hi,1,1,4);matrix H1=submat(jM1,hj,1,1,4);
 matrix Es[2][8]=H0[1,1],H0[1,2],H0[1,3],H0[1,4],0,0,0,0,0,0,0,0,H1[1,1],H1[1,2],H1[1,3],H1[1,4];
 matrix ee=nf(Es*J);
 matrix v00=nf(submat(ee,1,1,2,4)*P00);matrix v01=nf(submat(ee,1,5,2,4)*P01);
 matrix v10=nf(submat(ee,1,1,2,4)*P10);matrix v11=nf(submat(ee,1,5,2,4)*P11);
 matrix ga[4][2]=v00[1,1],v00[1,2],v00[2,1],v00[2,2],v01[1,1],v01[1,2],v01[2,1],v01[2,2];
 matrix gb[4][2]=v11[1,1],v11[1,2],v11[2,1],v11[2,2],v10[1,1],v10[1,2],v10[2,1],v10[2,2];
 matrix tj[4][4];int i,j,k;
 for(i=1;i<=4;i++){for(j=1;j<=2;j++){tj[i,j]=ga[i,j];tj[i,j+2]=gb[i,j];}}
 matrix ta=adj4(tj);poly td=dc(tj);
 matrix va[4][1]=v00[1,3],v00[2,3],v01[1,3],v01[2,3];
 matrix vb[4][1]=v11[1,ar],v11[2,ar],v10[1,ar],v10[2,ar];
 list W=nf(va*H0),-C0,nf(vb*H1),-C1;
 matrix Q;matrix OO;matrix HH;matrix zz;matrix Z[12][4];
 matrix WW;matrix qq[2][8];matrix hh;list cols;
 for(k=1;k<=4;k++){
   WW=W[k];Q=nf(ta*WW);if(k<=2){Q=-Q;}
   OO=nf(ga*submat(Q,1,1,2,4));if(k<=2){OO=nf(OO+WW*td);}
   HH=nf(submat(OO,1,1,2,4)*uN+submat(OO,3,1,2,4)*dN);
   for(i=1;i<=2;i++){for(j=1;j<=2;j++){Z[(i-1)*2+j,k]=HH[i,j];}}
   for(i=1;i<=2;i++){for(j=1;j<=4;j++){qq[i,j]=Q[i,j];qq[i,j+4]=Q[i+2,j];}}
   hh=nf(qq*J);
   cols=nf(submat(hh,1,1,2,4)*P00*n0),nf(submat(hh,1,5,2,4)*P01*n0),
             nf(submat(hh,1,1,2,4)*P10*n1),nf(submat(hh,1,5,2,4)*P11*n1);
   for(i=1;i<=4;i++){zz=cols[i];Z[3+2*i,k]=zz[1,1];Z[4+2*i,k]=zz[2,1];}
 }
 return(Z);
}
proc take(matrix A,intvec rows){matrix M[4][4];int i,j;for(i=1;i<=4;i++){for(j=1;j<=4;j++){M[i,j]=A[rows[i],j];}}return(dc(M));}
"""


def word(exponents):
    return "*".join(f"{v}^{k}" for v, k in zip(Y, exponents) if k) or "1"


def basis_of_degree(total):
    return [(a, b, z, total-a-b-z) for a, b in PROFILE_WORDS
            for z in range(total-a-b+1)]


def labels(rows=ROWS):
    for hi, hj in COFACTORS:
        for a in (3, 4):
            for r in rows:
                yield (hi, hj, a, r)


def degree(label):
    hi, hj, _, rows = label
    d0, d1 = (2 if u <= 2 else 1 for u in (hi, hj))
    weights = (d0, d0, d1, d1, 0, 0, 0, 0, 1, 1, 1, 1)
    return 8*(d0+d1)+1+sum(weights[r-1] for r in rows)


def convert(term):
    re_part, im_part = term.as_real_imag()
    vals = []
    for part in (re_part, im_part):
        u, v = map(int, part.as_numer_denom())
        vals.append(u*pow(v, -1, P))
    return (vals[0]+I_IMAGE*vals[1]) % P

def circuit(modular, left=LEFT, rows=ROWS):
    n = [s.Matrix(left if modular else (1, *X)), s.Matrix([Y[3], *Y[:3]])]

    def reduced(m):
        return m.applyfunc(convert) if modular else m

    def emit(v):
        return re.sub(r"\*\*(\d+)", r"^(\1)", str(v)).replace(" ", "").replace("I", "ii")

    def matrix(name, a):
        return f"matrix {name}[{a.rows}][{a.cols}]="+",".join(map(emit, a))+";"

    ring = ("13,(y1,y2,y3,y0),(dp(2),dp(2))" if modular else
            "(0,ii),(y1,y2,y3,y0,x1,x2,x3),(dp(2),dp(2),dp(3))")
    code = [f"ring r={ring};"]
    if not modular:
        code.append("minpoly=ii^2+1;")
    code.append("short=0;option(redSB);ideal q0=std(ideal(0));")
    joint = reduced(J)
    pf = [[reduced(v) for v in q] for q in frames]
    tn = Hn[0][0][6:12, :].row_join(Hn[0][1][6:12, :])
    N = s.Matrix.hstack(*tn.nullspace())
    assert N.shape == (8, 2) and tn*N == s.zeros(6, 2)
    code.extend([matrix("J", joint), matrix("N", reduced(N))])
    for i in range(2):
        code.append(matrix(f"n{i}", n[i]))
        for j in range(2):
            code.append(matrix(f"P{i}{j}", pf[i][j]))
        z = s.zeros(2)
        z[i, 0], z[i, 1] = -n[i][3], n[i][2]
        code.append(matrix(f"C{i}", s.Matrix.vstack(*(z*reduced(Dlt[i][j]) for j in
                                                    ((1, 0) if i else (0, 1))))))
    sub_and_det, mn = CORE.split("matrix uN=", 1)
    proc, sub = sub_and_det.split("proc submat(", 1)
    code.extend([proc, "proc submat("+sub])
    for i in range(2):
        q = [f"submat(J,{4*i+1},{4*j+1},4,4)*P{k}{j}*n{k}"
             for k in range(2) for j in range(2)]
        code.append(f"matrix M{i}=concat({','.join(q)});")
    code.extend(["ideal F=dc(M0),dc(M1);"])
    if modular:
        code.extend(["ideal base=std(F); print(string(lead(base)[1]));"
                     "print(string(lead(base)[2]));print(string(lead(base)[3]));",
                     "qring q=base; ideal q0=std(ideal(0));"])
        code += [f"matrix {v}=imap(r,{v});" for v in
                 ("J", "N", "n0", "n1", "C0", "C1", "P00", "P01", "P10", "P11", "M0", "M1")]
    code.extend(["matrix jM0=adj4(M0);matrix jM1=adj4(M1);", "matrix uN="+mn])
    code.extend(["matrix Z;ideal G;"])
    for k, (hi, hj, a, r) in enumerate(labels(rows), 1):
        if r == rows[0]:
            code.append(f"Z=m12({hi},{hj},{a});")
        code.append(f"G[{k}]=take(Z,intvec({','.join(map(str, r))}));")
    return "\n".join(code)+"\n"


def run_module(left=LEFT, rows=ROWS):
    data_labels = []
    lines = [circuit(True, left, rows)]
    for j, tag in enumerate(labels(rows), 1):
        d = degree(tag)
        lines += [f'if(G[{j}]!=0 && (deg(G[{j}])!={d}||homog(G[{j}],y0)!=G[{j}]))'
                  f'{{print("bad homogeneity {j}");quit;}}']
        for e in basis_of_degree(DEG-d):
            data_labels.append((j, e))
            lines += [f"print(string(reduce(G[{j}]*({word(e)}),q0)));"]
    lines.append("quit;")
    result = subprocess.run(["Singular", "-q"], input="\n".join(lines), text=True,
                            capture_output=True, check=True)
    assert not result.stderr and not re.search(r"^\s*\?", result.stdout, re.M), result.stdout[:2000]
    out = result.stdout.splitlines()
    assert out[:3] == ["y1*y2", "y1^2", "y2^3"], out[:3]
    assert len(out) == len(data_labels)+3, out[-5:]
    base = basis_of_degree(DEG)
    lookup = {tuple(t): k for k,t in enumerate(base)}
    coeff = np.zeros((len(base), len(data_labels)), dtype=np.int64)
    for j, polynomial in enumerate(out[3:]):
        if polynomial == "0":
            continue
        for monomial in re.findall(r"[+-]?[^+-]+", polynomial):
            c, ex = 1, [0]*4
            if monomial[0] in "+-":
                if monomial[0] == "-":
                    c = -1
                monomial = monomial[1:]
            for atom in monomial.split("*"):
                if atom.isdigit():
                    c *= int(atom)
                else:
                    var, _, power = atom.partition("^")
                    ex[Y.index(s.Symbol(var))] = int(power or 1)
            coeff[lookup[tuple(ex)], j] += c
    return base, data_labels, coeff % P


def pivot_minor(coeff):
    mat = coeff.copy()
    ix = 0
    pivot_cols = []
    det = 1
    for j in range(mat.shape[1]):
        nonzero = np.flatnonzero(mat[ix:,j])
        if len(nonzero) == 0:
            continue
        k = int(nonzero[0]+ix)
        if k != ix:
            mat[[ix,k]] = mat[[k,ix]]
            det = -det
        v = int(mat[ix,j])
        det = det*v % P
        mat[ix] = mat[ix]*pow(v,-1,P) % P
        mat[ix+1:] = (mat[ix+1:]-np.outer(mat[ix+1:,j],mat[ix])) % P
        pivot_cols.append(j)
        ix += 1
        if ix == len(mat):
            break
    return pivot_cols, det


def profile_pivot_units(left=LEFT):
    y = s.Matrix(Y)
    normal = [s.Matrix(left), s.Matrix([y[3],y[0],y[1],y[2]])]
    j = J.applyfunc(convert)
    pf = [[p.applyfunc(convert) for p in a] for a in frames]
    b = []
    for k in range(2):
        M = s.Matrix.hstack(*[j[4*k:4*k+4,4*t:4*t+4]*pf[i][t]*normal[i]
                              for i in range(2) for t in range(2)])
        f = s.Poly(M.det(method="domain-ge"), *Y, modulus=P)
        b.append([int(f.coeff_monomial(z))%P for z in (Y[0]**2,Y[0]*Y[1],Y[1]**2)])
    (a,b0,c),(d,e,f) = b
    unit_a = (a*e-b0*d)%P
    lead_p, lead_q = (e*c-b0*f)%P,(a*f-d*c)%P
    unit_b = (unit_a*lead_p+lead_q**2)%P
    assert unit_a and unit_b
    return dict(binary_coefficients=b, pivot_a=unit_a, pivot_b=unit_b,
                product=unit_a*unit_b%P)


def check():
    assert P == 13 and I_IMAGE**2%P == P-1
    witness_path = ROOT/"docs/11d-offshell-work/P05"/WITNESS_NAME
    witness_bytes = witness_path.read_bytes()
    assert sha256(witness_bytes).hexdigest() == WITNESS
    witness = json.loads(witness_bytes)["witnesses"][1]
    assert tuple(witness["scale_branches"][0]["normal"][0]) == LEFT
    assert witness["jacobian_det"] and witness["joined_graph_det"]
    pivots = profile_pivot_units()
    base, cols, m = run_module()
    cho, det = pivot_minor(m)
    assert len(cho) == len(base) == 4*DEG and det
    infinity = [j for j,e in enumerate(base) if e[3] == 0]
    y3_zero = [j for j,e in enumerate(base) if e[2] == 0]
    only_first = [j for j,(k,_) in enumerate(cols) if tuple(labels())[k-1][2] == 3]
    assert len(pivot_minor(m[infinity])[0]) == len(infinity) == 4
    assert len(pivot_minor(m[y3_zero])[0]) == len(y3_zero) == 4
    assert not pivot_minor(m[y3_zero][:,only_first])[0]
    out = dict(
        field="Q(i)", split_prime=P, i_image=I_IMAGE, witness_receipt_sha256=WITNESS,
        profile_pivot_reduction=pivots,
        left_witness_residue=LEFT, right_normal="whole P^3",
        degree=DEG, profile_leading_monomials=["y1*y2", "y1^2", "y2^3"],
        cofactor_pairs=COFACTORS, minor_rows=ROWS, right_amplitude_columns=[3, 4],
        coefficient_shape=list(m.shape), determinant_mod_13=det,
        degree_slice_restrictions=dict(
            right_infinity_rank=4, right_y3_zero_rank=4, right_y3_zero_old_amplitude_only_rank=0),
        uniform_column_clearing_power=10660,
        selected_columns=[[cols[j][0], *cols[j][1]] for j in cho],
        selected_coefficient_sha256=sha256(m[:,cho].astype("<i8").tobytes()).hexdigest(),
        scope="Left-normal necessary equation cuts the H-feasible component through witness 2. No claim about its whole zero locus or other components."
    )
    return out


def main():
    p = ArgumentParser()
    p.add_argument("--emit", action="store_true")
    a = p.parse_args()
    if a.emit:
        print(circuit(False), end="")
    else:
        print(json.dumps(check(), indent=2))


if __name__ == "__main__":
    main()
