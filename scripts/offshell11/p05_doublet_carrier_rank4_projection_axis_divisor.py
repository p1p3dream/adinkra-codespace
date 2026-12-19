"""Exact persistent factor of the degree-38 left-normal rank test."""
from argparse import ArgumentParser
from hashlib import sha256
import json
import subprocess

import numpy as np

from p05_doublet_carrier_rank4_both_two_nonpure_offdiag_witness import (
    SEEDS, Jet, arr, constants, det, inverse, line, rr,
)
from p05_doublet_carrier_rank4_left_projection import (
    LEFT, P, ROOT, ROWS, WITNESS, WITNESS_NAME, circuit,
)


PARENT = "p05_doublet_carrier_rank4_left_projection-20261202.json"
PARENT_HASH = "610a61259fee838d19c6b8b689b7801e96d742a087ec6bb16091a8ad94cf0c76"


def axis_circuit(modular):
    program = circuit(False).split("matrix jM0=")[0]
    if modular:
        program = program.replace("ring r=(0,ii)", "ring r=13").replace(
            "minpoly=ii^2+1;", "number ii=5;")
    program += r'''
proc axis(poly p){return(subst(subst(subst(p,y0,1),y2,0),y3,0));}
proc bin(poly p){return(subst(subst(p,y0,0),y3,0));}
proc evalbin(poly p,number a,number b){return(subst(subst(bin(p),y1,a),y2,b));}
poly f=axis(F[1]);poly g=axis(F[2]);
poly c=subst(f,y1,0);poly b=subst(diff(f,y1),y1,0);
poly a=subst(diff(diff(f,y1),y1),y1,0)/2;
poly zz=subst(g,y1,0);poly e=subst(diff(g,y1),y1,0);
poly d=subst(diff(diff(g,y1),y1),y1,0)/2;
poly l1=a*e-d*b;poly l0=a*zz-d*c;
poly R=l0^2-l1*(b*zz-e*c);
'''
    if not modular:
        return program
    return program + r'''
// This reduction only proves facts about the exact polynomial circuit.
print(deg(R));print(R==resultant(f,g,y1));
ideal factors=factorize(R,1);
print(size(factors));print(deg(factors[1]));
print(deg(a));print(deg(l1));
proc rootnum(poly a){return(l1*subst(a,y1,0)-l0*subst(diff(a,y1),y1,0));}
matrix Jacobian[2][2]=rootnum(axis(diff(F[1],y1))),rootnum(axis(diff(F[1],y2))),
 rootnum(axis(diff(F[2],y1))),rootnum(axis(diff(F[2],y2)));
poly jN=det(Jacobian);
print(deg(jN));print(reduce(jN,std(ideal(R)))!=0);
matrix B[2][3]=evalbin(F[1],1,0),evalbin(F[1],1,1)-evalbin(F[1],1,0)-evalbin(F[1],0,1),evalbin(F[1],0,1),
evalbin(F[2],1,0),evalbin(F[2],1,1)-evalbin(F[2],1,0)-evalbin(F[2],0,1),evalbin(F[2],0,1);
poly da=B[1,1]*B[2,2]-B[1,2]*B[2,1];
poly np=B[2,2]*B[1,3]-B[1,2]*B[2,3];
poly nq=B[1,1]*B[2,3]-B[2,1]*B[1,3];
poly db=da*np+nq^2;
print(deg(da));print(deg(db));print(reduce(db,std(ideal(R)))!=0);
print(number(subst(subst(subst(R,x1,3),x2,10),x3,12)));
print(string(R/leadcoef(R)));
quit;
'''


def projection_differential(witness):
    """Use ambient independent right derivatives at the archived point only."""
    seed = SEEDS[1]
    x,y = witness["scale_branches"][0]["normal"]
    assert tuple(x) == LEFT and y[0] == 1
    c = constants(P)
    normals = arr([[Jet(v) for v in x], [Jet(1)]+[
        Jet(v, b) for v, b in zip(y[1:],np.eye(4,dtype=np.int64))]])
    j,pf = c["join"],c["profiles"]
    matrices = [
        arr([(j[4*k:4*k+4,4*t:4*t+4]@pf[i][t]%P)@normals[i]
             for i in range(2) for t in range(2)]).T
        for k in range(2)]
    h = [line(M.T,spec)[0] for M,spec in zip(matrices,seed["response_pivots"])]
    e = arr([list(h[0])+[Jet(0)]*4,[Jet(0)]*4+list(h[1])])@j
    graphs, rhs = [], []
    for i,order in enumerate(((0,1),(1,0))):
        table=np.concatenate([e[:,4*k:4*k+4]@pf[i][k] for k in order])
        graphs.append(table[:,:2])
        z=arr([[Jet(0)]*2,[Jet(0)]*2])
        z[i]=arr([Jet(1),-normals[i,2]/normals[i,3]])
        rhs.extend((np.outer(table[:,2],h[i]),
                    -np.concatenate([z@c["corr"][i][k] for k in order])))
    inv,_=inverse(np.column_stack(graphs))
    columns=[]
    for k,v in enumerate(rhs):
        Q=inv@v
        O=graphs[0]@Q[:2]
        if k<2:
            O=v-O
        columns.append((np.column_stack((O[:2],O[2:]))@c["right"]).flatten())
    scale=np.column_stack(columns)
    w,_=line(scale,seed["scale_pivots"])
    equations=[det(M) for M in matrices]+[det(scale),w[0]*w[1]-w[2]*w[3]]
    assert not any(q.a for q in equations)
    jac=np.array([q.b[:3] for q in equations])%P
    _, minor=rr(jac)
    assert len(minor[1])==3 and minor[2]==4
    return dict(rows=["profile L","profile R","H determinant","scale reciprocity"],
                right_differential=jac.tolist(), right_minor=minor,
                projection_image_dimension=2, generic_fibre_dimension=0)


def main():
    parser=ArgumentParser()
    parser.add_argument("--emit",action="store_true",help="emit the symbolic resultant circuit over Q(i)")
    args=parser.parse_args()
    if args.emit:
        print(axis_circuit(False),end="")
        return
    pdir=ROOT/"docs/11d-offshell-work/P05"
    parent=(pdir/PARENT).read_bytes()
    w=(pdir/WITNESS_NAME).read_bytes()
    assert sha256(parent).hexdigest()==PARENT_HASH
    assert sha256(w).hexdigest()==WITNESS
    run=subprocess.run(["Singular","-q"],input=axis_circuit(True),text=True,
                       capture_output=True,check=True)
    assert not run.stderr and "?" not in run.stdout, run.stderr or run.stdout
    out=run.stdout.splitlines()
    vals=list(map(int,out[:-1]))
    assert len(vals)==12 and vals[:11]==[8,1,1,8,2,4,12,1,4,8,1] and vals[11]%P, vals
    vanishing_orders=[sum(k<=4 for k in rows)+1 for rows in ROWS]
    assert min(vanishing_orders)==3
    witness=json.loads(w)["witnesses"][1]
    assert witness["jacobian_det"] and witness["scale_pivot"]
    print(json.dumps(dict(
        input_sha256=PARENT_HASH,
        witness_sha256=WITNESS,
        split_prime=P, i_image=5,
        right_axis="y2=y3=0",
        resultant_degree=8, mod_13_factor_degrees=[8],
        monic_resultant_mod_13=out[-1],
        axis_root_linear_eliminant_degree=4,
        right_profile_jacobian_numerator_degree=12,
        right_profile_jacobian_numerator_mod_resultant_nonzero=True,
        left_profile_denominators_coprime_to_resultant=True,
        resultant_at_archived_left_residue_mod_13=vals[11]%P,
        minor_vanishing_orders=vanishing_orders,
        generic_degree_slice_rank_ceiling=149,
        common_resultant_exponent_lower_bound=3,
        geometric_degree_of_ambient_axis_divisor=8,
        witness_projection=projection_differential(witness),
        scope="Persistent common factor on the left pivot open and projective curve on the witnessed projected surface. Does not locate its intersections with the pivot-open part of that surface or decide regular right lifts on the same left normals.",
    ),indent=2))


if __name__=="__main__":
    main()
