"""Two exact presentations of the full regular rank-one normal chart."""
import argparse
import json
import re
import subprocess

import sympy as s

from p05_doublet_carrier_rank4_both_two_nonpure_rank1_sparse import generator, replace_one
from p05_six_rank_four_tn_free_one_pure_curve import J, frames


def bilinear():
    text = generator(False)
    normal = [s.Matrix((1, *s.symbols("x1 x2 x3"))), s.Matrix((1, *s.symbols("y1 y2 y3")))]
    profile = [s.Matrix.hstack(*[
        J[4*k:4*k+4, 4*j:4*j+4] * frames[i][j] * normal[i]
        for i in (0, 1) for j in (0, 1)
    ]) for k in (0, 1)]

    def emit(e):
        return re.sub(r"\*\*(\d+)", r"^(\1)", str(s.expand(e))).replace(" ", "").replace("I", "ii")

    text = re.sub(r"^ideal F=[^\n]+\n", "", text, count=1, flags=re.M)
    out = []
    for k, mat in enumerate(profile):
        out += [
            f"matrix pm{k}[4][4]="+",".join(map(emit, mat))+";",
            f"matrix link{k}=h{k}*pm{k};",
        ]
    out.append("ideal links=ideal(link0),ideal(link1),h0[1,1]-savedh0[1,1],h1[1,1]-savedh1[1,1];")
    text = text[:text.index("ideal links;")]+"\n".join(out)+"\n"+text[text.index("ideal loc="):]
    return replace_one(text, "ideal all=F,links,eq,loc;", "ideal all=links,eq,loc;")


def schur():
    text = generator(False)
    head = text.splitlines()[0]
    newhead = head.replace("(x1,x2,x3,y1,y2,y3,", "(x3,y2,y3,mLeft,").replace(",z3,", ",")
    text = replace_one(text, head, newhead)

    def pull(pattern):
        nonlocal text
        m = re.search(pattern, text, re.M)
        assert m, pattern
        text = text[:m.start()]+text[m.end():]
        return m[0]

    anchors = []
    for k in range(2):
        source = pull(rf"^matrix savedh{k}\[1\]\[4\]=[^\n]+")
        anchors.append(f"poly anchor{k}="+source.split("=", 1)[1].split(",", 1)[0]+";")
    corrections = [pull(rf"^matrix C{k}\[4\]\[4\][^\n]+") for k in range(2)]
    for k in range(2):
        pull(rf"^matrix n{k}\[4\]\[1\][^\n]+")
        text = replace_one(text, f";poly zp{k}=-n{k}[4,1];", ";")
    pull(r"^ideal F=[^\n]+")
    reconstruct = '''
matrix PL[4][2]=T0[1,3],T0[1,4],T0[2,3],T0[2,4],T0[3,3],T0[3,4],T0[4,3],T0[4,4];
matrix PR[4][2]=T1[1,3],T1[1,4],T1[2,3],T1[2,4],T1[3,3],T1[3,4],T1[4,3],T1[4,4];
matrix TL=adjT*PL;
matrix TR=adjT*PR;
poly x1=-x3*(TL[2,1]*mLeft+TL[2,2]);
poly x2=x3*mLeft;
poly y1=-TR[4,1]*y2-TR[4,2]*y3;
matrix n0[4][1]=1,x1,x2,x3;
matrix n1[4][1]=1,y1,y2,y3;
poly zp0=-x3;
poly zp1=-y3;
ideal profiles=1+x3*(TL[1,1]*mLeft+TL[1,2]),TL[3,1]*mLeft+TL[3,2],TL[4,1]*mLeft+TL[4,2],
               TR[1,1]*y2+TR[1,2]*y3,TR[2,1]*y2+TR[2,2]*y3,1+TR[3,1]*y2+TR[3,2]*y3;
'''
    j = text.index("matrix HL")
    text = text[:j]+reconstruct+"\n".join(corrections+anchors)+"\n"+text[j:]
    j = text.index("ideal links;")
    text = text[:j]+"ideal links=profiles,h0[1,1]-anchor0,h1[1,1]-anchor1;\n"+text[text.index("ideal loc=", j):]
    text = replace_one(text, "zp0*z3-1,", "")
    return replace_one(text, "ideal all=F,links,eq,loc;", "ideal all=links,eq,loc;")


def identities():
    # First cofactor pinned and nonzero: h M=0 forces the full adjugate row.
    a = s.Symbol("a")
    A = s.Matrix(3, 3, s.symbols("a0:9"))
    row = s.Matrix(1, 3, s.symbols("r0:3"))
    col = s.Matrix(3, 1, s.symbols("c0:3"))
    M = s.Matrix([[a]]).row_join(row).col_join(col.row_join(A))
    d = A.det()
    h = s.Matrix([[d]]).row_join(-row*A.adjugate())
    assert (h*M-s.Matrix([[M.det(), 0, 0, 0]])).applyfunc(s.expand).is_zero_matrix
    assert (h-M.adjugate()[:1, :]).applyfunc(s.expand).is_zero_matrix

    C = s.Matrix(4, 2, s.symbols("l0:8"))
    D = s.Matrix(4, 2, s.symbols("r0:8"))
    m, x, y, z = s.symbols("m x3 y2 y3")
    L = s.Matrix([1, -x*(C[1, 0]*m+C[1, 1]), 0, 0]) + C*s.Matrix([m*x, x])
    R = s.Matrix([0, 0, 1, -D[3, 0]*y-D[3, 1]*z]) + D*s.Matrix([y, z])
    assert (L - s.Matrix([1+x*(C[0, 0]*m+C[0, 1]), 0,
                          x*(C[2, 0]*m+C[2, 1]), x*(C[3, 0]*m+C[3, 1])])).applyfunc(s.expand).is_zero_matrix
    assert (R - s.Matrix([D[0, 0]*y+D[0, 1]*z, D[1, 0]*y+D[1, 1]*z,
                          1+D[2, 0]*y+D[2, 1]*z, 0])).applyfunc(s.expand).is_zero_matrix


def counts(code):
    out = subprocess.run(["Singular", "-q"], input=code, text=True, capture_output=True, check=True)
    heading, *values = out.stdout.splitlines()
    assert heading == "sparse full ideal ready" and not out.stderr.strip(), (out.stdout, out.stderr)
    return list(map(int, values))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--emit", choices=("bilinear", "schur"))
    p.add_argument("--split-prime", action="store_true")
    p.add_argument("--solve", action="store_true")
    args = p.parse_args()
    functions = {"bilinear": bilinear, "schur": schur}
    if args.emit:
        code = functions[args.emit]()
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
    identities()
    keys = ("generators", "variables", "max_degree", "largest_polynomial_terms", "total_terms")
    got = [counts(f()) for f in functions.values()]
    assert got == [[55, 49, 5, 257, 2361], [52, 46, 10, 11807, 40105]], got
    print(json.dumps(dict(
        field="Q(i)", pivot_scope="same full six-normal regular rank-one chart as f962ec93",
        cofactor_and_schur_identities_verified=True,
        presentations={k: dict(zip(keys, v)) for k, v in zip(functions, got)},
        right_amplitude_zero_retained=True,
        scope="Local scheme presentations and measured input size, not a saturated dimension or exclusion.",
    ), indent=2))


if __name__ == "__main__":
    main()
