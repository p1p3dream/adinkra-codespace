"""Check the corrected four literal columns at one unequal-pivot control."""
import hashlib
import json
import re
import subprocess

import numpy as np
import sympy as s

from p05_doublet_carrier_rank4_both_two_nonpure_rank1_quadratic import (
    corrected_scale_free, normalization_audit, quadratic,
)
from p05_doublet_carrier_rank4_both_two_nonpure_transverse_residue import P, constants, lines, rr


def control_data():
    # Synthetic profile control over the archive split field, not a lift,
    # archived H witness, or sample of the fixed-left Q(i) chart.
    c = constants(P)
    normal = np.array([[1,2,1,1],[1,2,1,2]], dtype=np.int64)
    J, p = c["join"], c["profiles"]
    hs = []
    for k in (0,1):
        m = np.column_stack([J[4*k:4*k+4,4*j:4*j+4]@p[i][j]@normal[i]
                             for i in (0,1) for j in (0,1)]) % P
        M = s.Matrix(m.tolist())
        h = np.asarray((M.adjugate()[0,:].applyfunc(lambda v:v%P)).tolist()[0],dtype=np.int64)
        assert len(rr(m)[1][1]) == 3 and h[0] and not np.any(h@m % P)
        hs.append(h)
    h0,h1 = hs
    E = np.stack([np.r_[h0,[0]*4],np.r_[[0]*4,h1]])@J % P
    g = [np.concatenate([E[:,4*j:4*j+4]@p[i][j] for j in order],axis=0)[:,:2] % P
         for i,order in enumerate(((0,1),(1,0)))]
    t = np.column_stack(g)
    a,(_,pc,_) = rr(np.column_stack([t,np.eye(4,dtype=np.int64)]))
    assert pc == [0,1,2,3]
    ti = a[:,4:]
    rows, projected, gamma, pivots = lines(c,normal,hs)
    assert pivots == [0,0]
    z = -normal[:,3] % P
    assert all(z) and z[0]!=z[1]
    expected = np.vstack([rows,projected])
    assert np.all(np.any(expected,axis=0))
    return normal, np.array(hs), ti, expected, gamma, z


def columns(source, normal, h, ti, gamma, z, is_quadratic):
    prefix = source[:source.index("matrix U[4]")]
    head,rest = prefix.split("\n",1)
    names = re.fullmatch(r"ring r=\(0,ii\),\((.+)\),dp;",head)[1].split(",")
    vals = dict.fromkeys(names,0)
    def update(keys, values):
        for key,val in zip(keys,values,strict=True):
            assert key in vals
            vals[key]=int(val)%P
    update(("x1","x2","x3","y1","y2","y3"),normal[:,1:].flatten())
    update([f"h{side}{i}" for side in ("l","r") for i in range(1,5)],h.flatten())
    update([f"g{i}" for i in range(1,17)],ti.flatten())
    if is_quadratic:
        update(("middL","middR"),[int(normal[i,2])*pow(int(z[i]),-1,P) for i in (0,1)])
        for side,k in (("gl",0),("gr",1)):
            for i,col in enumerate((1,3)):
                update([f"{side}{i}q{j}" for j in range(1,9)],gamma[col,k].flatten())
    lines0=[f"ring r={P},(test_var),dp;","number ii=5;"]
    lines0.extend(f"number {key}={value};" for key,value in vals.items())
    lines0.append(rest.replace("minpoly=ii^2+1;",""))
    lines0.append("matrix idn[4][4]=1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1;print(T*adjT==idn);")
    if is_quadratic:
        lines0.append("print(GL0==HL*C0);print(GR0==-HR*C0);print(GL1==-HL*C1);print(GR1==HR*C1);")
    B,D=("Blit","Dlit") if is_quadratic else ("B","D")
    lines0.append("int i;for(i=1;i<=12;i++){")
    lines0.extend([
        f"print({B}[i,1]*La[1,1]+{B}[i,2]*La[2,1]);", f"print({D}[i,1]);",
        f"print({B}[i,3]*Ra[1,1]+{B}[i,4]*Ra[2,1]);", f"print({D}[i,2]);",
        "}quit;",
    ])
    p = subprocess.run(["Singular","-q"],input="\n".join(lines0)+"\n",text=True,capture_output=True,check=True)
    out = p.stdout.split()
    k = 5 if is_quadratic else 1
    assert not p.stderr.strip() and out[:k]==["1"]*k and len(out)==48+k, (p.stdout,p.stderr)
    return np.array(list(map(int,out[k:])),dtype=np.int64).reshape(12,4)%P


def exact_common_factor():
    normalization_audit()
    zl,zr = s.symbols("zL zR", nonzero=True)
    sl,tl,sr,tr = s.symbols("sL tL sR tR")
    l,r = s.symbols("lamL lamR")
    dl,dr = s.symbols("DL DR")
    k = zl*zr
    scaled = (k*l)*sl+(k*dl)*tl+(k*r)*sr+(k*dr)*tr
    assert s.expand(scaled-k*(l*sl+dl*tl+r*sr+dr*tr))==0
    # Column scaling by a common unit does not change the weight vector or
    # reciprocity. The legacy column coefficients do require weights.
    assert s.expand(zr*(zl*sl)*tl-zl*(zr*sr)*tr-k*(sl*tl-sr*tr))==0


def solver_input(source):
    assert source.endswith("quit;\n")
    return source[:-6]+'option(prot);ideal g=slimgb(all);print("basis ready");print(dim(g));print(g[1]==1);quit;\n'


def main():
    exact_common_factor()
    n,h,ti,want,gamma,z=control_data()
    sq=corrected_scale_free()
    qu=quadratic()
    k=int(z[0]*z[1])%P
    got=columns(sq,n,h,ti,gamma,z,False)
    gq=columns(qu,n,h,ti,gamma,z,True)
    assert np.array_equal(got,k*want%P) and np.array_equal(gq,want)
    old = columns(sq.replace("HR*a0*zp0*zp1","HR*a0*zp1")
                     .replace("HL*a1*zp0*zp1","HL*a1*zp0"),n,h,ti,gamma,z,False)
    assert np.array_equal(old,want*np.array([z[1],k,z[0],k])%P)
    print(json.dumps(dict(
        split_prime=P,i_image=5,normal_control=n.tolist(),response_control=h.tolist(),
        first_deviation_pivots=z.tolist(),common_scalar_mod_prime=k,
        column_order=["s_L","t_L","s_R","t_R"],rows_per_column=12,
        corrected_scale_free_matches=[12]*4,
        normalized_quadratic_matches=[12]*4,
        legacy_differing_entries_per_column=np.count_nonzero(old!=got,axis=0).tolist(),
        exact_common_factor_and_reciprocity=True,
        corrected_scale_free_solver_input_sha256=hashlib.sha256(solver_input(sq).encode()).hexdigest(),
        normalized_quadratic_solver_input_sha256=hashlib.sha256(solver_input(qu).encode()).hexdigest(),
        scope="Normalization control, not a normal survivor or elimination replay.",
    ),indent=2))


if __name__=="__main__":
    main()
