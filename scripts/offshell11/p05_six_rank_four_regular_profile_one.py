"""Identify all reciprocal profile-one projected planes without an assumption on the full slices."""
from itertools import combinations
import json
from hashlib import sha256
import sympy as s
from p05_doublet_carrier_spin4_returns import read

def main():
    rev,rh=read("p05_doublet_carrier_rank4_aligned_reversal_probe-20261202.json",
                "be1698ca27db881ad1810106cbb121d683f43c4d0fb2ad0e5d236a8dbe321c1a")
    old,oh=read("p05_doublet_carrier_rank4_aligned_outer_two_atlas-20261202.json",
                "233cb6ea4d3e543b2186c7203ef8386b51635f6c1c1160e95d9c27a681df0611")
    u,r=s.symbols("u r"); rec=[]
    cases=old["pure_outer_slice_lift_cases"]
    for chart in rev["charts"]:
        eq=list(map(s.sympify,chart["coefficient_zero_locus"]))
        if chart["graph_infinity"]:
            assert eq==[1];continue
        lab=chart["slot_chart"]
        if lab=="interior":
            assert len(eq)==2 and eq[0].coeff(u)==1 and eq[1].subs(r,0)==0
            poly=s.Poly(eq[1]/r,r);assert poly.degree()==2 and poly.is_irreducible and poly.nth(0)!=0
            U=u-eq[0];a,b=1,r
            def red(x):return s.Poly(x.subs(u,U),r).rem(poly).as_expr()
        else:
            assert len(eq)==1 and eq[0].coeff(u)==1
            U=u-eq[0];a,b=(1,0) if lab=="first_axis" else (0,1)
            def red(x):return x.subs(u,U)
        assert not U.has(u)
        cv=lambda ls:s.Poly.from_list(list(map(s.sympify,ls)),u).as_expr()
        matching=[c for c in cases if red(cv(c["graph_factor"]))==0]
        assert len(matching)==1
        M=s.Matrix([[red(cv(x)) for x in row] for row in matching[0]["outer_amplitude_frame"]])
        E=s.Matrix([[a,b,0,0],[0,0,b,a]])
        assert any(red(M[:,cols].det())!=0 for cols in combinations(range(4),2))
        J=M.col_join(E)
        assert all(red(J.extract(rows,cols).det())==0 for rows in combinations(range(4),3)
                   for cols in combinations(range(4),3))
        rec.append(dict(slot=lab,graph_expression=str(U),slot_polynomial=str(poly.as_expr()) if lab=="interior" else None,
                        matched_graph_factor=matching[0]["graph_factor"]))
    assert len(rec)==3
    print(json.dumps(dict(profile_receipt=rh,frame_receipt=oh,cases=rec,
                     scope="four projected profile-one planes only; full non-pure slices and transverse lifts not identified"),indent=2))
if __name__=="__main__": main()
