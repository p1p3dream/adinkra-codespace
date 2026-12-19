"""Whole fixed-left rank-one slice: finite-algebra exclusion, no point samples.

Requires python-flint 0.9.0 and Singular. All proofs start from the literal
curve emitter. Residue arithmetic is used only for an unlocalized unit in a
certified finite free algebra, not to infer an empty open saturation.
"""
import hashlib
import itertools
import json
import re
import subprocess

from flint import fmpq, fmpq_poly

from p05_doublet_carrier_rank4_both_two_nonpure_rank1_locus import code_for


PRIME, I_IMAGE = 1009, 469
LEFT = [1, 2, 6, 10]
BASE = ("1", "y1", "y2", "y2^2")


def literal_prefix():
    t = code_for("curve").replace("(y1,y2,y3),dp;", "(y1,y2,y3),(dp(2),dp(1));")
    # The true common deviation scale must also multiply both amplitudes.
    t = t.replace("HR*a0*zp1", "HR*a0*zp0*zp1").replace("HL*a1*zp0", "HL*a1*zp0*zp1")
    return t[:t.index("matrix uv")]


def run(code):
    p = subprocess.run(["Singular", "-q"], input=code, text=True, capture_output=True, check=True)
    assert not p.stderr.strip() and not re.search(r"^\s*\?", p.stdout, re.M), (p.stdout, p.stderr)
    return p.stdout.splitlines()


def decode(poly):
    assert "ii" not in poly
    values = {}
    for token in re.findall(r"[+-]?[^+-]+", poly.strip()):
        if token == "0":
            continue
        match = re.fullmatch(r"([+-]?(?:[0-9]+(?:/[0-9]+)?)?)(?:\*?y3(?:\^([0-9]+))?)?", token)
        assert match, (token[:24], token[-24:])
        coeff, exponent = match.groups()
        exponent = int(exponent or ("1" if "y3" in token else "0"))
        coeff = coeff+"1" if coeff in ("", "+", "-") else coeff
        values[exponent] = fmpq(coeff.lstrip("+"))
    return fmpq_poly([values.get(j, fmpq(0)) for j in range(max(values, default=0)+1)])


def monic(f):
    return f/f[f.degree()]


def sing(f):
    return "+".join(f"({a})*y3^({j})" for j,a in enumerate(f.coeffs()) if a) or "0"


def det4(mat):
    result = fmpq_poly()
    for perm in itertools.permutations(range(4)):
        sign = (-1)**sum(perm[i]>perm[j] for i in range(4) for j in range(i+1,4))
        term = fmpq_poly([sign])
        for i in range(4):
            term *= mat[4*i+perm[i]]
        result += term
    return result


def export_norm():
    pre = literal_prefix().replace("qring q=std(F);", """
ideal profBasis=std(F);
int ix;for(ix=1;ix<=size(profBasis);ix++){
  print(string(profBasis[ix]/leadcoef(profBasis[ix])));
}
qring q=profBasis;
""")
    out = run(pre+"""
poly f2=reduce(R[2,1]*py+R[2,2]*px,q0);
print("row2");print(deg(f2));print(size(f2));
matrix basis[1][4]=1,y1,y2,y2^2;
matrix MF[4][4];
int i,j;
intvec ex;
poly v;
for(i=1;i<=4;i++){
  v=reduce(f2*basis[1,i],q0);
  while(v!=0){
    ex=leadexp(v);
    j=0;
    if(ex[1]==0 && ex[2]==0){j=1;}
    if(ex[1]==1 && ex[2]==0){j=2;}
    if(ex[1]==0 && ex[2]==1){j=3;}
    if(ex[1]==0 && ex[2]==2){j=4;}
    if(j==0){print("bad module monomial");quit;}
    MF[j,i]=MF[j,i]+leadcoef(v)*y3^(ex[3]);
    v=v-lead(v);
  }
}
matrix residual=nf(basis*MF-f2*basis);
for(i=1;i<=4;i++){if(residual[1,i]!=0){print("bad multiplication");quit;}}
print("matrix checked");
for(i=1;i<=4;i++){for(j=1;j<=4;j++){print(string(MF[i,j]));}}
quit;
""")
    assert out[3:7]==["row2","28","108","matrix checked"] and len(out)==23, [line[:72] for line in out]
    mat=[decode(x) for x in out[7:]]
    assert len(mat)==16
    norm=monic(det4(mat))
    sf=monic(norm//norm.gcd(norm.derivative()))
    factors=[monic(fmpq_poly(f)) for f,e in sf.numer().factor()[1] for _ in range(e)]
    prod=fmpq_poly([1])
    for f in factors:
        prod*=f
    assert prod==sf and norm.degree()==112 and sf.degree()==45
    assert sorted(f.degree() for f in factors)==[1,1,1,4,4,34]
    return out[:3], norm, sorted(factors,key=lambda f:(f.degree(),sing(f)))


def fibre_source(f, mod=None, prof=None):
    # The certificate only uses explicit constants and ordinary polynomial
    # products. A typed modular number is required: bare integers can invoke
    # integer division inside expressions such as (3*ii)/2.
    t=literal_prefix()
    if mod is not None:
        t=t.replace("ring r=(0,ii),","ring r=1009,").replace("minpoly=ii^2+1;","").replace("ii","number(469)")
    if prof is not None:
        g=",".join(prof).replace("ii","number(469)")
        verify=f'ideal profile_ref={g};'
        verify+='ideal pF=std(F);ideal pG=std(profile_ref);'
        verify+='print("profile transfer");print(size(reduce(F,pG))==0);print(size(reduce(profile_ref,pF))==0);'
    else:
        verify=""
    prefix=verify+f'poly cut={sing(f)};print("cut degree");print(deg(cut));'
    prefix+='ideal j1=F,cut;ideal g0=std(j1);print("ambient length");print(vdim(g0));qring q=g0;'
    return t.replace("qring q=std(F);",prefix)


def certify(prof,f):
    d=f.degree()
    if f==fmpq_poly([0,1]):
        return dict(degree=1, excluded_by="y3=0 makes zp1 zero")
    if d==34:
        code=fibre_source(f, mod=PRIME, prof=prof)+"""
poly row3=reduce(R[3,1]*py+R[3,2]*px,q0);
setring r;
ideal J3=j1,imap(q,row3);
ideal std3=std(J3); print("row3 quotient length");print(vdim(std3));
matrix L=lift(J3,ideal(1));matrix U3=matrix(J3)*L;
print("unit identity");print(U3[1,1]==1);
quit;
"""
        out=run(code)
        assert out==["profile transfer","1","1","cut degree","34","ambient length","136",
                     "row3 quotient length","0","unit identity","1"],out
        return dict(degree=d, excluded_by="row 3 unit before localization",
                    finite_free_length=136, split_prime=PRIME, i_image=I_IMAGE,
                    verified_modular_unit_identity=True)
    code=fibre_source(f)+"""
poly row2=reduce(R[2,1]*py+R[2,2]*px,q0);
poly left_h=h0[1,1];poly right_h=h1[1,1];
setring r;
ideal initial=j1,imap(q,row2);ideal small=std(initial);
print("row2 quotient length");print(vdim(small));
print("left vanishes");print(reduce(imap(q,left_h),small)==0);
print("right vanishes");print(reduce(imap(q,right_h),small)==0);
quit;
"""
    out=run(code)
    assert out[:6]==["cut degree",str(d),"ambient length",str(4*d),"row2 quotient length",str(d)],out
    assert out[6] == "left vanishes" and out[8] == "right vanishes" and "1" in (out[7],out[9]),out
    return dict(degree=d, initial_row2_length=d,
                vanishing_named_pivots=[x for x,y in zip(("h_left[1]","h_right[1]"),(out[7],out[9])) if y=="1"],
                excluded_by="exact pivot normal form zero")


def main():
    prof,norm,factors=export_norm()
    results=[certify(prof,f) for f in factors]
    print(json.dumps(dict(
        field="Q(i)", fixed_left_normal=LEFT, right_normal=["1","y1","y2","y3"],
        B_pivot_rows=[5,6,9,10], ratio_row=1, amplitude_coordinate=1,
        initial_row2_degree=28, initial_row2_terms=108,
        profile_basis_over_Qi_y3=list(BASE), initial_finite_algebra_length=112,
        norm_sha256=hashlib.sha256(sing(norm).encode()).hexdigest(),
        squarefree_projection_degree=45, factor_certificates=results,
        saturated_unit=True, survivors=0, paired_targets_tested=False,
        scope="Whole named fixed-left pivot slice, not the six-variable normal chart.",
    ),indent=2))


if __name__=="__main__":
    main()
