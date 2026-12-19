"""Certified characteristic-zero finite enclosure for the sharpness H-axis curve."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from math import comb
import subprocess

import numpy as np
import sympy as s

from p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness import rr
from p05_doublet_carrier_rank4_left_projection import ROOT, P, DEG, circuit
from p05_doublet_carrier_rank4_projection_axis_divisor import axis_circuit
from p05_doublet_carrier_rank4_projection_axis_sharpness import X_LEFT, Y_H

SHARP = ("p05_doublet_carrier_rank4_projection_axis_sharpness-20261202.json",
         "6e65a4d7fc15da2bab7f36a55458d07f5fc1330b57c93bc99163f0dbb126e721")
RAW_H = r'''
matrix Z=m12(4,4,3);
matrix B[4][4];int ii0,jj0;
for(ii0=1;ii0<=4;ii0++){for(jj0=1;jj0<=4;jj0++){B[ii0,jj0]=Z[ii0,jj0];}}
poly DH=dc(B);
matrix BB=adj4(B);
poly qH=reduce(-n0[4,1]*BB[1,4]*BB[2,4]+n1[4,1]*BB[3,4]*BB[4,4],q0);
'''


def homogeneous(code):
    return code.replace("(dp(2),dp(2),dp(3))","(dp(2),dp(2),dp(4))").replace(
        "y0,x1,x2,x3","y0,x0,x1,x2,x3").replace("matrix n0[4][1]=1,","matrix n0[4][1]=x0,")


def short_circuit(mod13=False):
    code = homogeneous(circuit(False).split("matrix Z;ideal G;")[0])
    if mod13:
        code = code.replace("ring r=(0,ii)","ring r=13").replace("minpoly=ii^2+1;","number ii=5;")
    return code


def emit_curve():
    prefix = homogeneous(axis_circuit(False))
    core = short_circuit().split("matrix jM0=",1)[1]
    return prefix+"matrix jM0="+core+RAW_H+"ideal curve=F[1],F[2],DH,qH,R;\n"


def run_singular(code):
    p=subprocess.run(["Singular","-q"],input=code,text=True,capture_output=True,check=True)
    assert not p.stderr and "?" not in p.stdout, p.stderr or p.stdout
    return p.stdout.splitlines()


def profile_gcd():
    prefix=homogeneous(axis_circuit(False)).replace("ring r=(0,ii)","ring r=13").replace(
        "minpoly=ii^2+1;","number ii=5;")
    code=prefix+r'''
print(deg(a));print(deg(d));print(deg(gcd(a,d)));
print(string(a));print(string(d));quit;
'''
    nums=run_singular(code)
    assert nums[:3]==["2","2","0"],nums
    return nums[3:]


def verify_raw_curve(rec):
    """Linearize the *homogeneous cleared* H equations at the known split point."""
    ts=[f"t{i}" for i in range(1,7)]
    quadratic=[a+"*"+b for a,b in combinations_with_replacement(ts,2)]
    declarations=["x0","x1","x2","x3","y0","y1","y2","y3"]
    values=["1"]+[f"{v}+{t}" for v,t in zip(X_LEFT[1:],ts[:3])]
    values+=["1"]+[f"{v}+{t}" for v,t in zip(Y_H[1:],ts[3:])]
    code=short_circuit(True)
    code=code.replace("ring r=13,(y1,y2,y3,y0,x0,x1,x2,x3),(dp(2),dp(2),dp(4));",
                      "ring r=13,("+",".join(ts)+"),dp;")
    code=code.replace("ideal q0=std(ideal(0));",
                      "ideal q0=std(ideal("+",".join(quadratic)+"));"
                      +"".join(f"poly {a}={b};" for a,b in zip(declarations,values)))
    code+=RAW_H+"print(string(F[1]));print(string(F[2]));print(string(DH));print(string(qH));"
    code+="print(number(subst(subst(subst(subst(subst(subst(BB[4,4],t1,0),t2,0),t3,0),t4,0),t5,0),t6,0)));quit;"
    nums=run_singular(code)
    assert len(nums)==5
    syms=s.symbols(" ".join(ts))
    eq=[s.Poly(s.sympify(f.replace("^","**")),*syms,modulus=P) for f in nums[:4]]
    assert all(f.degree()==1 and f.coeff_monomial(1)==0 for f in eq)
    A=np.array([[int(f.coeff_monomial(v))%P for v in syms] for f in eq],dtype=np.int64)
    a=rec["pure_axis"]["left_R_gradient"]
    new=np.vstack((A,[*a,0,0,0]))
    old=np.array(rec["H_curve"]["joint_H_plus_R_jacobian"],dtype=np.int64)
    _,m=rr(new)
    assert len(m[0])==5 and len(rr(np.vstack((new,old)))[1][0])==5
    assert int(nums[4])%P
    return dict(raw_H_differential=A.tolist(), common_R_differential=a,
                unit_raw_pivot=m, normalized_and_raw_tangent_spaces_equal=True,
                raw_scale_cofactor_value=int(nums[4])%P)


def degree_bookkeeping(rec):
    # Both response cofactors remove a right column from the 2-L, 2-R profile.
    h=(2,1)
    add=lambda a,b:tuple(u+v for u,v in zip(a,b))
    minus=lambda a,b:tuple(u-v for u,v in zip(a,b))
    tj=tuple(4*u for u in h)
    H=[add(tj,b) for b in (add(h,h),(1,0),add(h,h),(0,1))]
    DH=tuple(map(sum,zip(*H)))
    g=[minus(DH,b) for b in H]
    qL=add(add(g[0],g[1]),(1,0))
    qR=add(add(g[2],g[3]),(0,1))
    assert qL==qR
    degrees=[(2,2),(2,2),DH,qL,(8,0)]
    A,B=s.symbols("L R")
    class_poly=s.Poly(s.prod(a*A+b*B for a,b in degrees),A,B)
    dx=int(class_poly.coeff_monomial(A**2*B**3))
    dy=int(class_poly.coeff_monomial(A**3*B**2))
    h0,h1,h2=[comb(k+3,3) for k in (DEG,DEG-2,DEG-4)]
    profile_rank=2*h1-h2
    assert h0-profile_rank==152
    col_degree=[]
    for spec in rec["enlarged_rank_minor"]["columns"]:
        r0,r1,_,rows=spec["generator"]
        z,w=[1 if j<=2 else 2 for j in (r0,r1)]
        weights=[z,z,w,w,1,1,1,1,0,0,0,0]
        col_degree.append(8*(z+w)+1+sum(weights[i-1] for i in rows))
    assert len(col_degree)==149
    # Two coordinate frames for the same Koszul presentation cancel c0^h2.
    big=2*profile_rank+sum(col_degree)
    cleared=big-2*h2
    # x0, old left a,b, axis l1 and cleared right Jacobian.
    boundary=[1,4,8,4,12]
    return dict(
        envelope_bidegrees=degrees,H_scale_column_bidegrees=H,
        reciprocal_cofactor_bidegrees=g,
        left_projection_degree_upper_bound=dx,right_projection_degree_upper_bound=dy,
        degree_slice_full_dimension=h0,degree_slice_profile_rank=profile_rank,
        old_profile_multiples_per_block=h1,Koszul_syzygy_count=h2,
        projected_column_degree_sum=sum(col_degree),augmented_det_degree=big,
        leading_coefficient_power_removed=h2,residual_test_degree=cleared,
        residual_support_length_upper_bound=dx*cleared,
        left_boundary_factor_degrees=boundary,left_boundary_support_length_upper_bound=dx*sum(boundary),
    )


def main():
    p=ArgumentParser()
    p.add_argument("--emit-curve",action="store_true",help="print the exact projective enclosing circuit")
    a=p.parse_args()
    if a.emit_curve:
        print(emit_curve(),end="")
        return
    data=(ROOT/"docs/11d-offshell-work/P05"/SHARP[0]).read_bytes()
    assert sha256(data).hexdigest()==SHARP[1]
    rec=json.loads(data)
    assert rec["enlarged_rank_minor"]["determinant_mod_13"]==5
    assert rec["left_profile_pivots"]["pivot_a"] and rec["left_profile_pivots"]["pivot_b"]
    axis=rec["pure_axis"]
    assert axis["axis_linear_eliminant"] and axis["right_profile_jacobian_mod_13"]
    print(json.dumps(dict(
        sharpness_sha256=SHARP[1], split_prime=P,
        independent_profile_leading_coefficients_mod_13=profile_gcd(),
        **verify_raw_curve(rec),
        **degree_bookkeeping(rec),
        scope="Finite upper bounds on support of the isolated H/R curve through [2134,1024]. No enumeration or component claim for witness two.",
    ),indent=2))


if __name__=="__main__":
    main()
