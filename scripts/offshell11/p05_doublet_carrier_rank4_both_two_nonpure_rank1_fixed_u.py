"""Literal first-four H-TN pivot for the regular rank-one correction locus."""
import argparse
import json
import subprocess

from p05_doublet_carrier_rank4_both_two_nonpure_rank1_schur import bilinear
from p05_doublet_carrier_rank4_both_two_nonpure_rank1_sparse import replace_one


def fixed_u(ratio_row=5, amplitude=1, inverse_u=False, block=False):
    # ratio_row=0 uses a selector for the union of all eight nonzero
    # projected-right entries. amplitude=0 keeps the expanded omega fibre.
    text = bilinear()
    start, end = text.index("matrix M[2]"), text.index("matrix identity")
    text = text[:start] + "matrix U[4][4]=" + ",".join(
        f"B[{i},{j}]" for i in range(1, 5) for j in range(1, 5)) + ";\n" + text[end:]
    start, end = text.index("matrix rightPivot"), text.index("int j;")
    new = """
matrix vRight[4][1]=vr1,vr2,vr3,vr4;
matrix dRight[4][1]=D[1,2],D[2,2],D[3,2],D[4,2];
matrix rightError=U*vRight+dRight;
"""
    terms = [f"(D[{i},2]+" + "+".join(f"B[{i},{j}]*vr{j}" for j in range(1, 5)) + ")"
             for i in range(5, 13)]
    if ratio_row:
        new += f"poly pivotY={terms[ratio_row-5]};\n"
    else:
        new += "poly pivotY=" + "+".join(f"eta{i}*{f}" for i, f in enumerate(terms, 1)) + ";\n"
    text = text[:start] + new + text[end:]
    if block:
        text = replace_one(text, "matrix incidence=B*value+D*ratio;", "")
        text = replace_one(text, "matrix absorption=value-om*direction;", "")
        text = replace_one(text, "int j;\n", """
matrix left=B*value;matrix right=B*vRight;
matrix incidence[12][1];
int j;
for(j=1;j<=12;j++){
 incidence[j,1]=left[j,1]+D[j,1];
 if(j>4){incidence[j,1]=incidence[j,1]+rho*(right[j,1]+D[j,2]);}
}
matrix absorption=value+rho*vRight-om*direction;
""")
    head = text.splitlines()[0]
    replacement = head
    if amplitude:
        coord = ("La[1,1]", "La[2,1]", "Ra[1,1]", "Ra[2,1]")[amplitude-1]
        text = replace_one(text, "La[1,1]*z7-1", f"{coord}*z7-1")
    else:
        text = replace_one(text, "La[1,1]*z7-1,", "")
        replacement = replace_one(replacement, "z7,", "")
    if ratio_row == 0:
        replacement = replace_one(replacement, "z6,", ",".join(f"eta{i}" for i in range(1, 9))+",")
        text = replace_one(text, "pivotY*z6-1", "pivotY-1")
    if inverse_u:
        replacement = replace_one(replacement, "z5,", "")
        names = ",".join(f"ui{i}" for i in range(1, 17))
        replacement = replace_one(replacement, "),dp;", f",{names}),dp;")
        text = replace_one(text, "matrix inv_error=T*adjT-identity;",
                           f"matrix inv_error=T*adjT-identity;matrix Ui[4][4]={names};"
                           "matrix u_error=U*Ui-identity;")
        text = replace_one(text, "du*z5-1,", "")
        text = replace_one(text, "ideal eq=ideal(inv_error),",
                           "ideal eq=ideal(inv_error),ideal(u_error),")
    else:
        text = replace_one(text, "matrix identity[4]", "poly du=det(U);\n"
                           'print("fixed U determinant");print(deg(du));print(size(du));\n'
                           "matrix identity[4]")
    if replacement != head:
        text = replace_one(text, head, replacement)
    return text


def stats(code):
    p = subprocess.run(["Singular", "-q"], input=code, capture_output=True, text=True, check=True)
    assert not p.stderr.strip(), p.stderr
    lines = p.stdout.splitlines()
    det = None
    if lines[0] == "fixed U determinant":
        det = list(map(int, lines[1:3]))
        lines = lines[3:]
    assert lines[0] == "sparse full ideal ready", p.stdout
    return det, list(map(int, lines[1:]))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--emit", action="store_true")
    p.add_argument("--solve", action="store_true")
    p.add_argument("--split-prime", action="store_true")
    p.add_argument("--ratio-row", type=int, choices=[0,*range(5,13)], default=5)
    p.add_argument("--amplitude", type=int, choices=range(5), default=1)
    p.add_argument("--inverse-u", action="store_true")
    p.add_argument("--block", action="store_true")
    args = p.parse_args()
    if args.emit:
        code = fixed_u(args.ratio_row, args.amplitude, args.inverse_u, args.block)
        if args.split_prime:
            code = replace_one(code, "ring r=(0,ii),", "ring r=1009,")
            code = replace_one(code, "minpoly=ii^2+1;", "number ii=469;")
        if args.solve:
            code = replace_one(code, "quit;", """
option(prot);
ideal g=slimgb(all);print("basis ready");print(dim(g));print(g[1]==1);quit;
""")
        print(code, end="")
        return
    assert not args.solve and not args.split_prime
    data = {
        "determinant": stats(fixed_u()),
        "inverse": stats(fixed_u(inverse_u=True)),
        "separate_deviations": stats(fixed_u(block=True)),
        "full_nonzero_right_cover": stats(fixed_u(0, 0, inverse_u=True)),
    }
    assert data["determinant"][0] == [8, 1225], data
    assert data["inverse"][1] == [70, 64, 5, 118, 3008], data
    keys = ("generators", "variables", "max_degree", "largest_term_count", "total_terms")
    print(json.dumps(dict(
        field="Q(i)", amplitude_pivot_rows=[1,2,3,4], ratio_example_row=5,
        determinant_degree=8, determinant_terms=1225,
        full_cover_selector_affine_fibre_dimension=7,
        presentations={k:dict(zip(keys,v[1])) for k,v in data.items()},
        scope="Exact full fixed U input; individual covers and all nonzero right correction selector. No saturated dimension computed.",
    ), indent=2))


if __name__ == "__main__":
    main()
