"""Silent-input gate for the already specified metric/flux Rarita gauge graph."""
from hashlib import sha256
from itertools import combinations_with_replacement
import json

from p05_doublet_gauge_spin32 import (
    AXES, ROOT, Data, Fiber, Lift, Z, eye, join, rank, s, simp, zero,
)
from p05_six_new_fermion_support import simple_bounds


def gauge_descent(D,gb,gf,ph):
    """a=-f_h; pull its target gauge through the original trace isomorphism."""
    S=Lift(D.S)
    gh={}
    for j in range(8):
        q=D.E[:,j]
        c={}
        for a in AXES:
            x=join([D.g[a]*D.g[b]*q/2 if a!=b else Z(32,1) for b in range(11)])
            # Pair qi with the two signed diffeomorphism parameters.
            c[a]=S.coordinates(x*D.W).row_join(Z(8,14))
        gh[j]=c
    n=0
    for j in range(8):
        f=D.fb[j]
        for a,b in combinations_with_replacement(AXES,2):
            z=-(f[a]*ph*gb[b])-gf[a]*gh[j][b]
            if a!=b:z=z-f[b]*ph*gb[a]-gf[b]*gh[j][a]
            assert zero(z), (j,a,b)
            n+=1
    return n


def check_on_support(D,gb,gf,ph):
    rb,_=Fiber.time_section(D.B,gb[0],D.b0)
    rf,_=Fiber.time_section(D.F,gf[0],D.f0)
    B=rb[:,list(rb.rref()[1])]
    F=rf[:,list(rf.rref()[1])]
    assert [B.cols,F.cols]==[44,80]
    L=Lift(F)
    f=[L.coordinates(rf*v[0]*B) for v in D.fb]
    a=[L.coordinates(-rf*v[0]*ph*B) for v in D.fb]
    z=[L.coordinates(rf*v[0]*(eye(58)-ph)*B) for v in D.fb]
    assert all(zero(x+y-z0) for x,y,z0 in zip(a,f,z))
    cases={}
    for name,part,rows in (('specified_metric_connection',ph,a),
                            ('same_graph_after_shear_to_flux',eye(58)-ph,z)):
        # First test the inputs the new rows leave untouched. No joint
        # augmented embedding or coefficient solve is needed if either fails.
        miss=join((part*B).nullspace())
        rr=s.SparseMatrix.vstack(*rows)
        assert zero(rr*miss)
        assert rank(rr)+miss.cols==44  # this is the complete joint kernel
        arr=[simp(g*miss) for g in f]
        r=rank(join(arr))
        ms=[simple_bounds(arr,p,r) for p in (1009,1013)]
        assert ms[0]==ms[1]
        bound=min(r,8*sum(ms[0]))
        cases[name]=dict(common_silent_input_dimension=miss.cols,
            old_image_dimension_from_silent_inputs=r,
            simple_Hom_dimension_upper_bounds=ms[0],
            max_stacked_rank_capped_by_old_odd_image=bound,
            excluded=bound<r)
    assert cases['specified_metric_connection']['excluded']
    return cases


def main():
    D=Data();gb,gf,_=D.gauge_coefficients()
    # Signed +1 metric has no ordinary trace. Thus the previously
    # recorded polynomial identity is literally a=-f_h in this slice.
    from p05_doublet_gauge_spin32 import MTR
    trace=s.SparseMatrix(1,66,{(0,k):(-1 if i==0 else 1) for k,(i,j) in enumerate(MTR) if i==j})
    assert zero(trace*D.H)
    ph=s.SparseMatrix.diag(eye(14),Z(44,44))
    count=gauge_descent(D,gb,gf,ph)
    out=check_on_support(D,gb,gf,ph)
    pins={
        'results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion32_320_duplicate_identity.json':'1b39eec69bef2ce98046662d3a407abfba2bc853345e2f9fd6c900eea01dc85f',
        'results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion32_320_gauge_graph.json':'d4fcbfb3b6ecdb99f18300de0d0311afe8e847beee906376923534d4e9248594',
        'docs/11d-offshell-work/P05/six-new-fermion-support-20261202.json':'af2101ef72103359dbd49a0926ccd1db67157ff701f4a7ac44caa0e3edec0e1d',
    }
    assert all(sha256((ROOT/n).read_bytes()).hexdigest()==v for n,v in pins.items())
    print(json.dumps(dict(schema='p05-geometric-rarita-graph-silent-support-v1',source_digests=pins,
        new_field='independent gamma-traceless vector-spinor plus its spinor trace, with pullback of p tensor epsilon gauge',
        ordinary_section_rows='negative metric-only part of the archived B-to-F maps; trace correction zero at signed +1',
        gauge_coefficient_checks=count,extra_gauges='independent signed spinor gradient',
        timelike_diagnostics=out,primes=[1009,1013],
        stronger_generic_verdict='new rows supported only on metric inputs modulo a shared old-output redefinition cannot suffice',
        augmented_fit_launched=False,
        scope='fixed ordinary B-to-F arrows and unchanged signed old pre-Euler gauge quotient; source-specific graph plus a support obstruction'),indent=2))


if __name__=='__main__':main()
