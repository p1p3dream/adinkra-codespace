#!/usr/bin/env python3
"""Independent character and strict source-relation audit for grade20 G4 maps."""

import hashlib
import itertools
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

from p06_psi_q2_hom_inventory import VECTOR,add,decompose,sym_weights,tensor
from p06_curvature_fourform_grade26_hom_independent import fixture

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
OUT=P06/"actual-image-curvature-fourform-grade20-relation-independent-audit.json"
FILES=[
    "actual-image-curvature-fourform-grade20-parameter-inventory.json",
    "actual-image-curvature-fourform-grade20-q2-relation-rank.json",
    "actual-image-curvature-fourform-grade20-q3-relation-rank.json",
    "actual-image-curvature-fourform-grade20-q4-q5-relation-rank.json",
]


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


# Independent sparse Chevalley action on Sym^q(V) tensor Lambda^4(V).
# The vector order is v1,...,v5,z,w5,...,w1. These matrix entries are
# written here rather than imported from either relation producer.
ROOT_STEPS=(
    {1:(0,1),10:(9,-1)},
    {2:(1,1),9:(8,-1)},
    {3:(2,1),8:(7,-1)},
    {4:(3,1),7:(6,-1)},
    {5:(4,2),6:(5,-1)},
)
V_LABELS=(1,2,3,4,5,0,-5,-4,-3,-2,-1)


def weight(column):
    sym,wedge=column
    out=[0]*5
    for index in sym+wedge:
        label=V_LABELS[index]
        if label:out[abs(label)-1]+=2 if label>0 else -2
    return tuple(out)


def move(column,root):
    sym,wedge=column
    result=Counter()
    for slot,index in enumerate(sym):
        if index not in ROOT_STEPS[root]:continue
        target,scale=ROOT_STEPS[root][index]
        nxt=list(sym);nxt[slot]=target
        result[(tuple(sorted(nxt)),wedge)]+=scale
    for slot,index in enumerate(wedge):
        if index not in ROOT_STEPS[root]:continue
        target,scale=ROOT_STEPS[root][index]
        nxt=list(wedge);nxt[slot]=target
        if len(set(nxt))!=4:continue
        inversions=sum(nxt[a]>nxt[b] for a in range(4) for b in range(a+1,4))
        result[(sym,tuple(sorted(nxt)))]+=scale*(-1 if inversions%2 else 1)
    return {k:v for k,v in result.items() if v}


def raising_rows(columns):
    by_root=[]
    for root in range(5):
        outputs=[move(c,root) for c in columns]
        keys=sorted(set().union(*(set(v) for v in outputs)))
        by_root.append([[v.get(k,0) for v in outputs] for k in keys])
    return by_root


def exact_rank_kernel(rows,width):
    a=[[Fraction(x) for x in row] for row in rows]
    pivots=[]
    for col in range(width):
        pivot=next((r for r in range(len(pivots),len(a)) if a[r][col]),None)
        if pivot is None:continue
        top=len(pivots);a[top],a[pivot]=a[pivot],a[top]
        d=a[top][col];a[top]=[v/d for v in a[top]]
        for r in range(len(a)):
            if r!=top and a[r][col]:
                d=a[r][col];a[r]=[x-d*y for x,y in zip(a[r],a[top])]
        pivots.append(col)
    free=[c for c in range(width) if c not in pivots]
    basis=[]
    for col in free:
        vector=[Fraction(0)]*width;vector[col]=1
        for r,p in enumerate(pivots):vector[p]=-a[r][col]
        basis.append(vector)
    return len(pivots),basis


def p_g_null(mask):
    # At p=v1, only contraction of the w1 basis bit10 survives.
    if not(mask>>10&1):return 0
    source=mask^(1<<10)
    if source&1:return 0
    return source|1


def orthogonal_weight(label):
    digits=[int(v) for v in label]
    return tuple(sum(digits[i:4]) + Fraction(digits[4],2) for i in range(5))


def contains_d5_transverse_210(label):
    lam=orthogonal_weight(label)
    mu=(1,1,1,1,0)
    return all(lam[i]>=mu[i]>=lam[i+1] for i in range(4)) and lam[4]>=abs(mu[4])


def main():
    inventory,q2,q3,q45=[json.loads((P06/name).read_text()) for name in FILES]
    assert all(d["passed"] for d in (inventory,q2,q3,q45))
    four=Counter(add(*(VECTOR[i] for i in choice)) for choice in itertools.combinations(range(11),4))
    assert decompose(four)=={"00010":1}
    independently=[]
    for q in range(7):
        theta=20+2*q
        source=decompose(tensor(sym_weights(q),four))
        target=fixture(theta)
        common={name:source[name]*target[name] for name in source.keys()&target.keys()}
        expected=inventory["complete_Hom_inventory"]["20"][q]
        assert common==expected["channels"]
        assert sum(common.values())==expected["hom_dimension"]
        independently.append({"q":q,"theta":theta,"source_multiplicities":source,
                              "target_overlap":common})
    assert [sum(x["target_overlap"].values()) for x in independently]==[1,1,5,2,3,1,0]
    assert [(independently[q]["source_multiplicities"].get(name,0),fixture(20+2*q).get(name,0))
            for q,name in ((2,"20010"),(3,"20100"),(4,"10002"))]==[(1,2),(1,1),(1,1)]
    # Three source-level old relation vectors at the fixed null frame.
    relation_transverse=sum(1<<i for i in (1,2,3,4))
    relation_p_wedge=sum(1<<i for i in (0,1,2,3))
    relation_p_n_wedge=sum(1<<i for i in (0,1,2,10))
    assert all(p_g_null(x)==0 for x in (relation_transverse,relation_p_wedge,relation_p_n_wedge))
    assert q2["10002_unique_highest_vector"]==[1,-1,1,-1,1]
    assert q2["10002_weight_columns"][0]==[0,0,[1,2,3,4]]
    assert q3["20100_weight_columns"][0]==[[0,0,0],[0,1,2,10]]
    assert q3["highest_vector"][0]=="1"
    target2=(4,2,2,2,2)
    cols2=[(sym,wedge) for sym in itertools.combinations_with_replacement(range(11),2)
           for wedge in itertools.combinations(range(11),4) if weight((sym,wedge))==target2]
    assert [[*sym,list(wedge)] for sym,wedge in cols2]==q2["10002_weight_columns"]
    rows2=raising_rows(cols2)
    rank2,kernel2=exact_rank_kernel([r for block in rows2 for r in block],len(cols2))
    assert (rank2,len(kernel2))==(4,1)
    assert [int(v) for v in kernel2[0]]==q2["10002_unique_highest_vector"]
    assert [r for block in rows2 for r in block]==q2["10002_raising_rows"]
    target3=(6,2,2,0,0)
    cols3=[(sym,wedge) for sym in itertools.combinations_with_replacement(range(11),3)
           for wedge in itertools.combinations(range(11),4) if weight((sym,wedge))==target3]
    assert [[list(sym),list(wedge)] for sym,wedge in cols3]==q3["20100_weight_columns"]
    rows3=raising_rows(cols3)
    rank3,kernel3=exact_rank_kernel([r for block in rows3 for r in block],len(cols3))
    assert (rank3,len(kernel3))==(13,1)
    assert [str(v) for v in kernel3[0]]==q3["highest_vector"]
    assert [len(block) for block in rows3]==q3["raising_rows_by_root"]
    # The relation monomial is the first basis vector in each weight space.
    # Orthogonality and positive monomial norms in the compact tensor form
    # make a nonzero highest coefficient a nonzero irrep projection.
    assert cols2[0]==((0,0),(1,2,3,4)) and kernel2[0][0]==1
    assert cols3[0]==((0,0,0),(0,1,2,10)) and kernel3[0][0]==1
    assert q45["effective_source_level_descending_dimensions"]=={"q4":1,"q5":1}
    # Regular kernel is ker(i_p), not the larger pointwise null ker(P_G).
    # q(s)=v1-s*w1 obeys p(s).q(s)=0, so the q2 p^B witness lifts.
    # A=p^w1^B does not lift: its i_p value is nonzero at s=0.
    assert not contains_d5_transverse_210("00100")
    assert not contains_d5_transverse_210("20100")
    assert all(contains_d5_transverse_210(x) for x in ("00010","10002","20010"))
    result={
        "schema":"p06-grade20-relation-independent-audit-v2",
        "Hom_dimensions_q0_to_q6":[1,1,5,2,3,1,0],
        "total_Hom_dimension":13,
        "Schur_source_target_multiplicities":{"q2_20010":[1,2],"q3_20100":[1,1],"q4_10002":[1,1]},
        "independent_raising_replay":{"q2_10002":{"weight_columns":len(cols2),"rank":rank2,"nullity":len(kernel2),"relation_highest_coefficient":str(kernel2[0][0])},"q3_20100":{"weight_columns":len(cols3),"rank":rank3,"nullity":len(kernel3),"relation_highest_coefficient":str(kernel3[0][0])}},
        "null_relation_canaries":{"transverse":relation_transverse,"p_wedge_regular_specialization":relation_p_wedge,"p_n_wedge_nonregular":relation_p_n_wedge},
        "regular_kernel_identity":"Over the torsion-free polynomial/DVR module, ker(P_G)=ker(i_p), since i_p P_G=p² i_p. At the null fiber ker(i_p) has dimension210; the extra36 in pointwise ker(P_G) do not give regular relations.",
        "q2_20010_regular_lift":"For p(s)=v1+s*w1 and q(s)=v1-s*w1, p(s).q(s)=0. Thus q(s) wedge B is a regular ker(i_p) section specializing to the 20010 highest witness v1 wedge B; the two target copies remain excluded by Schur.",
        "q3_20100_correction":"The prior p wedge w1 wedge B witness lies only in pointwise null ker(P_G), not in the regular kernel. B5 20100 has orthogonal highest weight (3,1,1,0,0), whose Spin10 restriction omits transverse Lambda4 highest (1,1,1,1,0) by the B5-to-D5 interlacing rule. Therefore this nonzero equivariant map vanishes on the regular generic transverse kernel and descends through the image module.",
        "q4_10002_polynomial_test":"For A=v2 wedge v3 wedge v4 wedge v5, i_p(s)A=0 identically at p(s)=v1+s w1, hence P_G(p(s))A=0. In the domain Sym^4(V) tensor Lambda4(V), the unique q4 10002 projection is a nonzero scalar multiple of p² times the q2 domain projection, because q4 source multiplicity is one. Its q2 highest coefficient at s=0 is nonzero, so the q4 domain class has nonzero order-s coefficient. The theta28 target embedding is new, not the theta24 map, but is nonzero and injective by Schur and target multiplicity one. No equality of target source cells across q2 and q4 is asserted.",
        "strict_descending_dimensions_q0_to_q5":[0,1,1,2,1,1],
        "strict_descending_basis":["i_p A (q1)","P_G A (q2)","p² i_p A (q3)","20100 projected channel (q3)","p² P_G A (q4)","(p²)^2 i_p A (q5)"],
        "old_four_column_closure":"Superseded as complete. Its all-row constrained-source rank remains valid only on the tested four-dimensional subfamily; q1 00100 and q3 20100 have not been included in that C_sigma solve.",
        "input_sha256":{str((P06/name).relative_to(ROOT)):sha(P06/name) for name in FILES},
        "scope":"Corrected source-level regular factorization through the image module of P_G. The old 13-to-4 theorem is withdrawn. The present six-dimensional relation-compatible family has not been screened for C_sigma. Image-only descent modulo ker Fhat and other grades remain open."
    }
    OUT.write_text(json.dumps(result,sort_keys=True,indent=2)+"\n")
    print(OUT,sha(OUT))


if __name__=="__main__":main()
