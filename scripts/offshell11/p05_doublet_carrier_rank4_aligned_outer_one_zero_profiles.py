"""Exact single-slot obstruction and transverse test for collinear two-slot probes."""
from itertools import combinations
import json

import sympy as s

from p05_doublet_carrier_rank4_aligned_outer_one_octic_lift_no import Hn, MB, Dlt, Bmat, mu
from p05_doublet_carrier_spin4_returns import read

x,y,a,b,z=s.symbols('x y a b z')
Q=s.QQ_I
gl=s.Matrix([[x,y]])
gr=gl*mu
outer=[0,1,2,3,12,13,14,15]


def slot_row(slot,l,r):
    w=s.zeros(1,16)
    w[:,12*slot:12*slot+4]=(l*gl).row_join(r*gr)
    return w


def main():
    old,oh=read('p05_doublet_carrier_rank4_aligned_outer_two_atlas-20261202.json',
                '233cb6ea4d3e543b2186c7203ef8386b51635f6c1c1160e95d9c27a681df0611')
    tn,ph=read('six-rank-four-outer-one-zero-pinned-tn-no-20261202.json',
               '60540172f300c34906842a31139197af09326ab2e81f1afc5bdfb3c1e9a3b3ed')
    assert tn['pure_profile_atlas']==oh
    dif=[Hn[0][j]-Hn[1][1-j] for j in range(2)]
    assert all(d[outer+list(range(6,12)),:].is_zero_matrix for d in dif)
    assert Dlt[0]==Dlt[1][::-1]
    m=s.zeros(1,16);m[:,4:6]=gl
    assert all((m*M).is_zero_matrix for M in Bmat)
    frame=[]
    for r in old['pure_outer_slice_lift_cases']:
        parse=lambda u:s.Poly.from_list(list(map(s.sympify,u)),y,domain=Q)
        f=parse(r['graph_factor'])
        E=s.Matrix([[parse(v).as_expr() for v in row] for row in r['outer_amplitude_frame']])
        frame.append((f,E))

    def check_pin(slot,ls,rs,u,mod):
        def reduce(e):
            return s.Poly(e.subs(y,u),*mod.gens,domain=Q).rem(mod).as_expr()
        row=s.zeros(1,4)
        row[:,2*slot:2*slot+2]=s.Matrix([[ls,rs]])
        compatible=[]
        for i,(p,E) in enumerate(frame):
            if reduce(p.as_expr()): continue
            join=E.col_join(row)
            if all(reduce(join[:,jj].det())==0 for jj in combinations(range(4),3)):
                compatible.append(i)
        assert len(compatible)==1
        h=s.Matrix.vstack(*(slot_row(slot,ls,rs)*M for M in Bmat)).subs(x,1)
        nz=next(reduce(h[:,ij].det()) for ij in combinations(range(4),2)
                if reduce(h[:,ij].det())!=0)
        # The pinning fields are irreducible, so this minor is a unit.
        assert s.Poly(nz,*mod.gens,domain=Q).gcd(mod).is_one
        return compatible[0],str(nz)

    single=[]
    for slot in (0,1):
        w=slot_row(slot,a,b)
        h=[w*M for M in Bmat]
        db=b*w*MB[0][slot]-a*w*MB[1][slot]
        F=[a*b*m*d+db*Dlt[0][j] for j,d in enumerate(dif)]
        L=h[0].col_join(h[1]).col_join(F[0]).col_join(F[1])
        minors=[s.Poly(L.extract(I,J).det(method='domain-ge'),x,y,a,b,domain=Q).monic().as_expr()
                for I in combinations(range(4),3) for J in combinations(range(4),3)]
        gb=s.groebner([f.subs({x:1,a:1}) for f in minors]+[z*b-1],z,y,b,domain=Q)
        assert s.groebner([f.subs({x:0,y:1,a:1}) for f in minors]+[z*b-1],z,b,domain=Q).contains(s.Integer(1))
        poly=s.Poly(gb.polys[-1].as_expr(),b,domain=Q)
        assert poly==s.Poly(18216*b*b-39949*b+18216,b,domain=Q).monic() and poly.is_irreducible
        relation=next(v.as_expr() for v in gb.polys if v.as_expr().has(y))
        assert relation.coeff(y)==1 and not relation.has(z)
        u=y-relation
        j,nz=check_pin(slot,1,b,u,poly)
        axes=[]
        for l,r,missing in [(1,0,1),(0,1,0)]:
            zero_graph=slot_row(slot,l,r)*MB[missing][slot]
            assert any(zero_graph.subs({x:0,y:1}))
            gcdn=s.Poly(s.gcd_list([f.subs(x,1) for f in zero_graph],y,domain=Q),y,domain=Q).monic()
            assert gcdn.degree()==1
            t=-gcdn.nth(0)
            k,d=check_pin(slot,l,r,t,s.Poly(b,b,domain=Q))
            axes.append(dict(amplitudes=[l,r],graph=str(t),frame=k,unit_response_minor=d))
        single.append(dict(slot=slot,interior_ideal=list(map(str,gb)),
                           interior_frame=j,interior_unit_response_minor=nz,axes=axes))

    collinear=[]
    for i,(p,E) in enumerate(frame):
        def red(e):return s.Poly(e,y,domain=Q).rem(p).as_expr()
        def mat(M):return M.subs(x,1).applyfunc(red)
        f=next(E[j,:2] for j in range(E.rows) if any(E[j,:2]))
        a0,b0=map(red,f)
        for sign in (1,-1):
            amp=s.Matrix([[a0,b0,sign*b0,sign*a0]])
            c0,d0=amp[0,2],amp[0,3]
            W=mat(slot_row(0,a0,b0)+slot_row(1,c0,d0))
            last=mat(slot_row(1,c0,d0))
            h=mat(W*Bmat[0])
            assert mat(W*Bmat[1])==sign*h
            for R in Bmat:
                arow=mat(last*R)
                assert any(red(h.col_join(arow)[:,uv].det()) for uv in combinations(range(4),2))
            bet=[]
            for side,amps in enumerate(((a0,c0),(b0,d0))):
                j=next(j for j,v in enumerate(amps) if red(v))
                inv=s.Poly(amps[j],y,domain=Q).invert(p).as_expr()
                bet.append(mat(inv*W*MB[side][j]))
                assert all(mat(W*MB[side][j])==mat(v*bet[-1]) for j,v in enumerate(amps))
            F=[mat(m*d+(bet[0]-bet[1])*Dlt[0][j]) for j,d in enumerate(dif)]
            assert all(red(h.col_join(row)[:,uv].det())==0 for row in F for uv in combinations(range(4),2))
            assert red(c0) or red(d0)
            collinear.append(dict(frame=i,sign=sign,both_transverse_differences_in_h=True,
                                  both_last_slot_responses_independent_of_h=True))
    print(json.dumps(dict(profile_atlas_sha256=oh,tn_core_sha256=ph,
                         single_active_slot=single,collinear_two_slot=collinear),indent=2))


if __name__=='__main__':
    main()
