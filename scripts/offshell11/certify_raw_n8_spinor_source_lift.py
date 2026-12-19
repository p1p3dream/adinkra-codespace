#!/usr/bin/env python3
"""Bind the frozen extraction to the actual polynomial spinor source."""
from collections import Counter, defaultdict
from fractions import Fraction as F
import hashlib
from itertools import product
import json
from pathlib import Path
import sys

import build_quartic_pure_spinor_raw_n8_m3_gamma_rank as gram
import build_quartic_pure_spinor_raw_n8_m3_pivot_rows as pc

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts/fk'))
import certify_scalar_source_origin as arc

RESULT=ROOT/'results/fk_eq40_20261031'
TO=RESULT/'primal-p3-variance-audit/translation.json'
GO=RESULT/'physical-fk-scalar-source-origin-20261119/actual-symmetric-gauges.json'
OR=GO.parent/'sealed.json'
J=ROOT/'docs/scalar-superfield-pure-spinor-raw-n8-m2-fixed-hit-20261201.json'
JHASH='894b236952c917e96632110e7b5ced82364f402a769a3cb96fc25dbdcf401dd2'
# B_origin[f(j)] = phase[j] B_raw[j]. Thus p_origin[f(j)]
# maps to p_raw[j]/phase[j]. Spin labels are unchanged.
PERM=(10,1,3,5,7,9,0,2,4,6,8)
PHASE=tuple((F(0),F(q)) for q in (F(-1,2),-1,-1,-1,-1,-1,1,-1,1,-1,1))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_bracket():
    cov,_=arc.load_bracket(TO)
    tb=gram.load_gamma()
    G=[{} for _ in range(11)]
    for w,a,b in product(range(11),range(32),range(32)):
        vg=F(tb.get((a,b,1),{}).get((w,),0),2)
        assert cov.get((PERM[w],a,b),arc.Z)==arc.times(PHASE[w],vg)
        if vg:
            G[w][a,b]=vg
            want=[0]*5
            if 1<=w<=5:want[w-1]=-2
            if w>=6:want[w-6]=2
            assert [x+y for x,y in zip(gram.W[a],gram.W[b])]==want
    assert [len(x) for x in G]==[32]+[16]*10
    return G


def check_all_gauges(G):
    native=json.loads(GO.read_text())
    assert native['schema']=='11d-actual-charge-normalized-symmetric-source-gauges-v1'
    counts=Counter()
    cells=0
    # A symmetric column has G_a = sum_b M_ab D_b. The off-diagonal
    # entries give the full anticommutator; diagonal entries give D_a^2.
    for row in native['columns']:
        c=row['degree']
        counts[c]+=1
        M=arc.sparse_column_entries(row)
        cells+=len(M)
        saved=list(map(arc.parse,row['scalar_p_coefficients_in_B5_chart']))
        out=[]
        for w,B in enumerate(G):
            z=arc.Z
            for (a,b),x in M.items():
                z=arc.plus(z,arc.times(x,B.get((a,b),0)*(1 if a==b else 2)))
            assert z==arc.mul(saved[PERM[w]],arc.inv(PHASE[w]))
            out.append(z)
        assert any(z!=arc.Z for z in out)==(c==1)
    assert counts=={1:11,2:55,5:462}
    return counts,cells


def c(a):
    return (-1)**((a&5).bit_count())


def block_identity(G):
    H={(a,15-a):F(c(a)) for a in range(16)}
    X=defaultdict(dict)
    for w,M in enumerate(G):
        AA={(a-16,b-16):v for (a,b),v in M.items() if a>=16 and b>=16}
        RR={(a,b):v for (a,b),v in M.items() if a<16 and b<16}
        assert AA==({j:-v for j,v in H.items()} if w==1 else {})
        assert RR==(H if w==6 else {})
        for (a,b),v in M.items():
            if a<16<=b:X[a,b-16][w]=v
    Q={(0,0):1,**{(w,w+5):1 for w in range(2,6)}}
    # The active inverse at unit p_1 is -H since H^2=I.
    # Check X(-H)X^T = -H Q over the actual polynomial ring.
    for a,b in product(range(16),repeat=2):
        vals=defaultdict(F)
        for v in range(16):
            for i,ci in X[a,v].items():
                for j,cj in X[b,15-v].items():
                    vals[tuple(sorted((i,j)))]-=c(v)*ci*cj
        expected={w:-H[a,b]*q for w,q in Q.items()} if (a,b) in H else {}
        assert gram.clean(vals)==expected
    # In particular B(D16,D31) = -p_1 on the full affine chart.
    assert [(w,M[16,31]) for w,M in enumerate(G) if (16,31) in M]==[(1,-1)]


def source():
    assert digest(pc.M4)==pc.M4_SHA
    dual,w,*_=pc.active_data()
    ps=json.loads(pc.M4.read_text())
    pivots,_=pc.source_maps(dual,pc.highest_duals(dual,w),ps)
    sources=[{},{}]
    for u in range(256):
        if u.bit_count()%2:continue
        for out,d in zip(sources,pc.evaluate_source({u:1},pivots)):
            for I,x in d.items():
                assert len(I)==8
                out[u,I]=x
    total=dict(sources[0]);pc.sparse_add(total,sources[1])
    lift={16:{},31:{}}
    # Store (amplitude, exponent of t) in the regular local Fock basis.
    for (u,I),x in total.items():
        if u&1:lift[31][u^1,I]=(x,0)
        else:lift[16][u|1,I]=(-x/2,-1)
    check={}
    for a,entries in lift.items():
        for (u,I),(x,k) in entries.items():
            assert u.bit_count()%2
            for v,z in pc.g(a-16,u).items():
                d=k+int(a==16)
                assert d==0
                pc.sparse_add(check,{(v,I):z*x})
    assert check==total
    def dump(v):
        return [[u,I,str(x)] for (u,I),x in sorted(v.items())]
    return dict(component_supports=[len(x) for x in sources],common_support=len(total),
                source_two_singlets=[dump(v) for v in sources],
                lift_components={a:[[u,I,str(x),k] for (u,I),(x,k) in sorted(v.items())]
                                 for a,v in lift.items()},
                verified_source_rows=len(check),
                nonzero_source_slots={a:len(v) for a,v in lift.items()},
                lift_formula='Psi16=-D31 U/(2 p_raw_1), Psi31=-D16 U/(2 p_raw_1)')


def main():
    assert digest(J)==JHASH
    seal=json.loads(OR.read_text())
    assert seal['literal_tracezero_form_columns']==517
    assert seal['inputs_sha256']=={TO.name:digest(TO),GO.name:digest(GO)}
    G=check_bracket()
    counts,cells=check_all_gauges(G)
    block_identity(G)
    row=source()
    out=dict(schema='raw-n8-frozen-j-spinor-source-lift-v1',
             frozen_j_sha256=JHASH,origin_presentation_sha256=digest(OR),
             translation_sha256=digest(TO),actual_gauges_sha256=digest(GO),
             gamma_sha256=gram.GAMMA_SHA,raw_to_archive_translation_axis=PERM,
             archive_bracket_multiplier_for_raw_axis=[arc.enc(z) for z in PHASE],
             bracket_entries_checked=11*32**2,nonzero_bracket_weight_checks=sum(map(len,G)),
             literal_symmetric_gauge_counts=dict(counts),literal_symmetric_input_cells=cells,
             tracezero_generators=[55,462],lg_and_jlg_polynomial_zero=True,
             schur_identity_entries_checked=16**2,
             schur='(p_raw^2 / p_raw_1) H_R',
             calculation_chart='p_raw_1 invertible; null equation for the chosen radical Fock extension',
             witness=row,global_composite_weight=14)
    print(json.dumps(out,separators=(',',':')))


if __name__=='__main__':main()
