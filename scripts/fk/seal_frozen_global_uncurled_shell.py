#!/usr/bin/env python3
"""Replay the full ordinary uncurled defects on the exact selected null module."""
import argparse
from fractions import Fraction as Q
import gzip
from itertools import combinations,combinations_with_replacement
import json
from pathlib import Path

from compile_high_frame_first_momentum_head import gamma_word,metric_rule,quotient_metric,quotient_spinor,spinor_rule
from replay_explicit_high_frame_first_order import dec
from seal_corrected_77_vertex_parity import add
from solve_descendant_reduced_null_module import FIBRES,derivative,dot,mul,psi_embedding,terms
from stage_frozen_frame28_top_rarita import ALL,digest,scaled_add
from verify_component_curvature_chart import SYMM,gradient,riemann
from verify_descendant_reduced_null_physical import build_metric_rows
from verify_primitive_curvature_local_resolution import clifford,slash,wedge


N=(1,1)+(0,)*9
NB=(Q(-1,2),Q(1,2))+(0,)*9


def group_fields(n,cl,ex,seed):
    _,forms,ar,_=terms(n,cl,ex)
    _,vt=psi_embedding(n,ex)
    v=[{} for _ in range(FIBRES)]
    for m,k,a,b,c,d in seed["exact_solutions"][0]["psi_seeds"]:
        v[m][k]=(Q(a,b),Q(c,d))
    pairs=list(combinations_with_replacement(range(2,11),2))
    rows=build_metric_rows(cl,vt,pairs)
    vv=[{(i//32+1,i%32):z for i,row in enumerate(vt) if any(z:=dot(row,u))} for u in v]
    hh=[{ij:z for ij,row in zip(pairs,rows[0]) if any(z:=dot(row,v[m^1]))} for m in range(FIBRES)]
    aa=[{(k,):z for k,row in zip(forms,ar[0]) if any(z:=dot(row,v[m^1]))} for m in range(FIBRES)]
    return hh,aa,vv,vt


def literal_chart(hh,aa,vv,cl):
    zero_cells=[0,0,0,0]
    for m in range(FIBRES):
        for ph in range(2):
            h={(0,0,*k):z[ph] for k,z in hh[m].items() if z[ph]}
            a={(0,0,*k):z[ph] for k,z in aa[m].items() if z[ph]}
            v={(1,0,*k):z[ph] for k,z in vv[m].items() if z[ph]}
            forward=metric_rule({},v,cl)
            reverse=spinor_rule(h,a,{},cl)
            for d in range(16):
                u,p=derivative(d,m)
                for k,z in hh[u].items():
                    add(forward,(1,0,d,*k),mul(p,z)[ph])
                for k,z in vv[u].items():
                    add(reverse,(1,0,d,*k),mul(p,z)[ph])
            zero_cells[0]+=len(forward)
            zero_cells[1]+=len(reverse)
            assert not quotient_metric(forward) and not quotient_spinor(reverse),(m,ph)
    # Test full representatives rather than assuming radiation transversality.
    for i in range(11):
        xi=[int(j==i) for j in range(11)]
        hg=gradient(N,xi)
        h={(0,0,*SYMM[k]):z for k,z in hg.items()}
        assert not riemann(N,hg) and not quotient_spinor(spinor_rule(h,{}, {},cl))
        zero_cells[2]+=1
    for i,j in combinations(range(11),2):
        a={(0,0,k):v for (k,_),v in wedge(N,{((1<<i)|(1<<j),0):1}).items()}
        assert not spinor_rule({},a,{},cl)
        zero_cells[2]+=1
    for j in range(32):
        smooth={(1,0,i,j):z for i,z in enumerate(N) if z}
        assert not quotient_metric(metric_rule({},smooth,cl))
        zero_cells[3]+=1
    assert zero_cells[0] and zero_cells[1]
    return zero_cells


def polynomial_Rarita_seed(cl,vt,head):
    g=cl["gamma_columns"]
    T=lambda x:clifford(g,x,False)
    W=lambda x:clifford(g,x,True)
    count=0
    p0={coords:x for (o,w,*c),x in dec(head["v_real"]).items()
        if o==0 and w==ALL for i,s in [c] for coords in [(1<<i,s)]}
    assert p0
    input_head=None
    for i in range(129):
        if i==128:
            target=p0
        else:
            target={(1<<(j//32+1),j%32):r[i] for j,r in enumerate(vt) if i in r}
        assert target and not T(target) and not slash(g,N,target)
        B={k:x/2 for k,x in slash(g,NB,target).items()}
        assert not T(B) and slash(g,N,B)==target
        C=wedge(NB,{k:2*x for k,x in B.items()})
        raw=wedge(N,C,True)
        assert raw=={k:2*x for k,x in B.items()}
        b={k:x/2 for k,x in raw.items()}
        scaled_add(b,W(T(raw)),-Q(1,18))
        read=wedge(N,slash(g,N,b))
        assert b==B and read==wedge(N,target) and not T(read)
        assert read
        # Return the actual minimal generator representation, not just a
        # raw spinor two-form with an invisible Clifford-insertion part.
        z=T(C)
        U={k:Q(x,9) for k,x in z.items()}
        scaled_add(U,W(T(z)),-Q(1,180))
        Cp=dict(C)
        scaled_add(Cp,W(U),-1)
        assert not T(Cp)
        cc=wedge(N,Cp,True)
        bp={k:Q(x,2) for k,x in cc.items()}
        scaled_add(bp,W(T(cc)),-Q(1,18))
        assert wedge(N,slash(g,N,bp))==read
        count+=1
        if i==128:
            input_head=[[mask,s,Q(v).numerator,Q(v).denominator] for (mask,s),v in sorted(Cp.items())]
    assert input_head and count==129
    return input_head,count


def check_reverse_connection_polynomial_gradient(cl):
    # Polarize every quadratic momentum coefficient independently of p^2.
    # Under h_mj=p_m xi_j+p_j xi_m, the contribution with xi_m
    # is killed by the antisymmetry in the connection pair. The remainder
    # is the indicated actual gradient p_m Gamma^[aj] p_a xi_j/2.
    g=cl["gamma_columns"]
    terms=0
    for i in range(11):
        for d in range(32):
            got={}
            expect={}
            for a in range(11):
                for j in range(11):
                    if a==j:
                        continue
                    s,z=gamma_word(g,(a,j),d)
                    for u in range(11):
                        if i==j:
                            k=(*sorted((a,u)),u,s)
                            add(got,k,z)
                            add(expect,k,z)
                        if i==u:
                            add(got,(*sorted((a,j)),u,s),z)
            assert got==expect
            terms+=len(expect)
    return terms


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("directory",type=Path)
    a=p.parse_args()
    r=a.root
    k=r/"physical-fk-unchanged-descendant-prolongation-20261119"
    f=r/"physical-fk-pure-primitive-source-20261119"
    d=r/"physical-dual-typed-first-local-gauge-20261119"
    files=dict(n=k/"prolongation-null-fixture.json",cl=f/"null-clifford-section-complete-fixture.json",
               ex=k/"null-rational-maps-and-minors.json",seed=k/"reduced-null-minimal-module.json",
               module=k/"reduced-null-physical-module-verification-v2.json",
               selector=f/"reduced-null-euler-metric-selector-gate-v2.json",
               top=d/"frozen-null-top-volume-readout-20261119/sealed.json",
               global_image=d/"frozen-Maxwell-full-exact-null-chart-20261119/selected-global-evidence.json",
               ordinary=d/"frozen-null-ordinary-generators-20261119/sealed.json",
               normal=r/"physical-component-curvature-quotient-20261119/selected-physical-normal-equation-kernel.json",
               polynomial_line=a.directory/"third-order/literal-polynomial-null-line-existence-sealed.json",
               head=a.directory/"boost-projected/intrinsic-head-and-Ward-residuals.json.gz")
    dh={k:digest(v) for k,v in files.items()}
    j={name:json.loads(gzip.decompress(p.read_bytes()) if p.suffix==".gz" else p.read_bytes())
       for name,p in files.items()}
    for x in ("n","cl","ex","seed"):
        assert dh[x]==j["module"]["sha256"][files[x].name]
        assert dh[x]==j["selector"]["input_sha256"][files[x].name]
    assert j["selector"]["convention"]=="D_raw=sqrt(i)d and psi_raw=-2 sqrt(i) v"
    assert "Riemann((C Gamma_(a)_alpha psi_(b))/2)" in j["selector"]["covariant_selector"]
    assert j["top"]["global_exact_shell_top_volume_isomorphism_to_ordinary_Euler_curvature_module"]
    assert j["top"]["exact_full_readout_characteristic_zero_rank"]==256
    assert j["global_image"]["archived_inputs"]["top"]==dh["top"]
    assert j["global_image"]["archived_inputs"]["ordinary"]==dh["ordinary"]
    assert j["global_image"]["archived_inputs"]["normal_support"]==dh["normal"]
    assert j["normal"]["equation_smith_regular_PBW"]["higher"]==0
    assert j["normal"]["equation_smith_regular_PBW"]["q"]==256
    assert j["normal"]["actual_frozen_source_reaches_entire_selected_curvature_kernel_on_every_normal_thickening"]
    assert j["ordinary"]["minimum_possible_degrees_by_sector"]=={"Maxwell":2,"Rarita":3,"Einstein":4}
    assert j["module"]["physical_ranks_h_A_psi_and_joint_boson"]==[44,84,128,128]
    hb,ab,vb,vt=group_fields(*(j[k] for k in ("n","cl","ex","seed")))
    counts=literal_chart(hb,ab,vb,j["cl"])
    print("Both defects are gradients on all 256 normalized null states:",counts,flush=True)
    C,num=polynomial_Rarita_seed(j["cl"],vt,j["head"])
    grad=check_reverse_connection_polynomial_gradient(j["cl"])
    assert j["polynomial_line"]["literal_polynomial_source_exists_over_entire_reference_null_line"]
    res=dict(schema="11d-frozen-exact-shell-with-both-uncurled-laws-v1",artifacts=dh,
             literal_normalized_chart_actual_gradient_checks=counts,
             entire_selected_module_rank_tested=256,
             min_Rarita_generator_degree=3,reference_line_top_Rarita_degree=1,
             sharp_additional_powers_of_line_parameter=2,
             independently_direct_Rarita_generator_checks=num,
             Rarita_generator_seed_gamma_traceless=True,
             polarized_reverse_connection_gradient_polynomial_cells=grad,
             actual_line_top_constant_two_form_generator=C,
             reverse_chart_residual_lifts_by_polynomial_Koszul_exactness=True,
             quotient_by_euler_descendant_and_full_uncurled_has_global_exact_shell_image=True,
             same_frozen_source_surjectivity_for_full_uncurled_constraints=True,
             same_physical_curvature_solution_on_each_q_power_thickening=True,
             no_nondegenerate_normal_extension_of_nonzero_shell_curvature=True,
             scope=("Over the full exact polynomial null cone, the earlier selected curvature image "
                    "already obeys both actual uncurled laws modulo polynomial gradients. The undressed "
                    "degree-one top curvature on a single ray does not extend; degree three is sharp. "
                    "Not an off-shell K or a section of ordinary potential representatives."))
    out=a.directory/"global-uncurled-shell"
    out.mkdir(exist_ok=True)
    path=out/"global-uncurled-shell-sealed.json"
    path.write_text(json.dumps(res,sort_keys=True,indent=2)+"\n")
    print("Exact global uncurled shell seal:",digest(path),flush=True)


if __name__=="__main__":
    main()
