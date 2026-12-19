"""Literal fixed-U, row-5/left-coordinate-1 saturation with both scales eliminated."""
import argparse
import json
import subprocess

import sympy as s

from p05_doublet_carrier_rank4_both_two_nonpure_rank1_fixed_u import fixed_u, stats
from p05_doublet_carrier_rank4_both_two_nonpure_rank1_sparse import replace_one


def scale_free():
    text = fixed_u(inverse_u=True, block=True)
    text = replace_one(text, ",rho,om,", ",xx,yy,al,kl,lm1,lm2,lm3,lm4,")
    text = replace_one(text, "matrix ratio[2][1]=1,rho;", "")
    text = replace_one(text, "matrix direction[4][1]=rho*La[1,1],rho*La[2,1],Ra[1,1],Ra[2,1];", "")
    start = text.index("matrix left=B*value;")
    end = text.index("matrix pm0[4]", start)
    text = text[:start]+'''
matrix left=B*value;matrix right=B*vRight;
matrix incidence[11][1];
int j;
for(j=1;j<=4;j++){incidence[j,1]=left[j,1]+D[j,1];}
for(j=6;j<=12;j++){incidence[j-1,1]=yy*(left[j,1]+D[j,1])+xx*(right[j,1]+D[j,2]);}
ideal response_scalars=xx+left[5,1]+D[5,1],yy-right[5,1]-D[5,2];
matrix signed_dir[4][1]=xx*lm1,xx*lm2,yy*lm3,yy*lm4;
matrix projected_u=yy*value+xx*vRight;
ideal amplitude_profile=lm1-La[1,1],lm2-La[2,1],lm3-Ra[1,1],lm4-Ra[2,1],
                        al-projected_u[1,1],kl-signed_dir[1,1];
matrix absorption[3][1]=kl*projected_u[2,1]-al*signed_dir[2,1],
                         kl*projected_u[3,1]-al*signed_dir[3,1],
                         kl*projected_u[4,1]-al*signed_dir[4,1];
'''+text[end:]
    text = replace_one(text, "pivotY*z6-1,La[1,1]*z7-1,rho*z8-1,om*z9-1",
                       "yy*z6-1,kl*z7-1,xx*z8-1,al*z9-1")
    return replace_one(text, "ideal all=links,eq,loc;",
                       "ideal all=links,eq,response_scalars,amplitude_profile,loc;")


def identities():
    x, y, alpha, kappa = s.symbols("x y alpha kappa", nonzero=True)
    el, er = s.symbols("eL eR")
    r, k = s.symbols("R K")
    assert s.cancel((el+x/y*er)*y-(y*el+x*er)) == 0
    assert s.cancel((r/y-alpha/kappa*k/y)*y*kappa-(kappa*r-alpha*k)) == 0
    l = s.Symbol("lambda_L_1", nonzero=True)
    # After the ratio solve t_L=1, t_R=X/Y and s_R=alpha/kappa.
    # With kappa=X lambda_L, the common product has this simplified form.
    assert s.cancel((x/y * alpha/(x*l))-alpha/(y*l)) == 0


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--emit", action="store_true")
    p.add_argument("--split-prime", action="store_true")
    p.add_argument("--solve", action="store_true")
    args = p.parse_args()
    text = scale_free()
    if args.emit:
        if args.split_prime:
            text = replace_one(text, "ring r=(0,ii),", "ring r=1009,")
            text = replace_one(text, "minpoly=ii^2+1;", "number ii=469;")
        if args.solve:
            text = replace_one(text, "quit;", """
option(prot);
ideal g=slimgb(all);print("basis ready");print(dim(g));print(g[1]==1);quit;
""")
        print(text, end="")
        return
    assert not args.split_prime and not args.solve
    identities()
    det, profile = stats(text)
    assert det is None and profile == [76, 70, 5, 124, 3074], profile
    print(json.dumps(dict(
        field="Q(i)", fixed_U_rows=[1, 2, 3, 4], ratio_row=5,
        amplitude_pivot="first literal left coordinate",
        eliminated_scale_variables=["rho","omega"],
        projection_equations=7, amplitude_cross_equations=3,
        unit_numerators=["X","Y","alpha","kappa"],
        exact_localized_scale_recovery=True,
        generators=profile[0], variables=profile[1], max_degree=profile[2],
        largest_term_count=profile[3], total_terms=profile[4],
        scope="All six normal coordinates free on specified fixed-U pivot. Input and scale elimination, not computed dimension.",
    ), indent=2))


if __name__ == "__main__":
    main()
