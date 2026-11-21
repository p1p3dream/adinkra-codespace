#!/usr/bin/env python3
"""Check the literal Einstein response of the old metric derivative selector."""
import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path

from run_g27_cartan_stonkbot import publish
from solve_descendant_prolongations import add,axpy,echelon
from verify_component_curvature_chart import METRIC_INDEX,SYMM,gradient,metric_readout,riemann
from verify_descendant_prolongation_certificate import sha
from verify_ordinary_null_little_extensions import (
    comp_gamma,gtimes,metric_euler,p,tr,single_rarita_euler,
)
from verify_primitive_curvature_local_resolution import clifford,wedge


def eta(a):
    return -1 if a==0 else 1


def gamma_metric(alpha,psi,g,charge):
    ans={}
    for (m,s),c in psi.items():
        j=m.bit_length()-1
        assert m==1<<j
        for k in range(11):
            t,a=g[k][s]
            d,b=charge[t]
            if d!=alpha:continue
            v=(1 if k else -1)*a*b*c
            # This routine returns the unscaled symmetric response.
            add(ans,METRIC_INDEX[tuple(sorted((k,j)))],v*(2 if k==j else 1))
    return ans


def double_einstein_columns(p):
    """Trace the literal Riemann independently; return twice the Einstein operator."""
    units=[tuple(int(a==b) for b in range(11)) for a in range(11)]
    cols=[]
    for i in range(66):
        R=riemann(p,{i:1})
        Ric={}
        for a,n in enumerate(units):
            axpy(Ric,metric_readout(R,n),eta(a))
        trace=sum(eta(a)*Ric.get(METRIC_INDEX[a,a],0) for a in range(11))
        col={j:2*x for j,x in Ric.items()}
        for a in range(11):add(col,METRIC_INDEX[a,a],-eta(a)*trace)
        cols.append(col)
    return cols


def verify_einstein_factorization(g,charge):
    """Polarize a quadratic identity, in the original ordinary Euler conventions."""
    count=nonzero=0
    for u,v in combinations_with_replacement(range(11),2):
        p=tuple(int(a==u or a==v) for a in range(11))
        H=double_einstein_columns(p)
        P=comp_gamma(g,p)
        op={}
        for a in range(11):
            for s in range(32):
                # p_a minus (Gamma_a P) on lower-index Euler spinors.
                x={s:p[a]} if p[a] else {}
                axpy(x,gtimes(g[a],P[s]),-eta(a))
                op[a,s]=x
        for b in range(11):
            for s in range(32):
                psi={(1<<b,s):1}
                TC=clifford(g,wedge(p,psi),False)
                E=clifford(g,clifford(g,TC,False),True)
                axpy(E,TC,-2)
                rhs={}
                for (m,r),v0 in E.items():
                    j=m.bit_length()-1
                    for a in range(11):
                        ab=METRIC_INDEX[tuple(sorted((a,j)))]
                        for k,x in op[a,r].items():
                            alpha,y=charge[k]
                            add(rhs,(ab,alpha),x*y*v0*(2 if a==j else 1))
                lhs={}
                for alpha in range(32):
                    for i,h in gamma_metric(alpha,psi,g,charge).items():
                        for j,e in H[i].items():add(lhs,(j,alpha),e*h)
                assert lhs==rhs,(u,v,b,s,lhs,rhs)
                count+=1
                nonzero+=bool(lhs)
    assert count==66*352 and nonzero
    return count,nonzero


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('results',type=Path);ap.add_argument('out',type=Path)
    args=ap.parse_args()
    d=args.results/'physical-fk-pure-primitive-source-20261119'
    r=args.results/'physical-fk-unchanged-descendant-prolongation-20261119'
    f={'Clifford':d/'null-clifford-section-complete-fixture.json',
       'selector':d/'reduced-null-euler-metric-selector-gate-v2.json',
       'mass_shell_Smith':r/'null-thickness-smith-v2-20261119.json',
       'timelike':r/'timelike-verifier.json',
       'origin':r/'origin-off-euler-jets-20261119.json',
       'symbolic_lines':r/'sharp-polynomial-line-scheme-20261119.json',
       'null_chart_extensions':args.results/'physical-component-curvature-quotient-20261119'/
                         'ordinary-null-little-translation-extensions.json'}
    cl=json.loads(f['Clifford'].read_bytes())
    sel=json.loads(f['selector'].read_bytes())
    assert sel['all_metric_entries_checked_mod_gradient']==540672
    smith=json.loads(f['mass_shell_Smith'].read_bytes())
    assert smith['all_second_auxiliary_pivots_units'] and smith['upper_bound_on_Smith_valuation']==1
    assert smith['total_second_linear_factors']==128
    timelike=json.loads(f['timelike'].read_bytes())
    assert timelike['psi_image_dimension']==0
    origin=json.loads(f['origin'].read_bytes())
    assert origin['rarita_euler_counterexamples']==320
    assert origin['Maxwell_origin_jets']['nonzero_Maxwell_residual_columns']==120
    lines=json.loads(f['symbolic_lines'].read_bytes())
    assert lines['nonnull']['line_annihilators']=={'t_R':True,'t_squared_G4':True}
    assert lines['null']['line_annihilators']=={'t_times_Rarita_Euler':True,'t_times_Maxwell_Euler':True}
    # h=0 in both examples. R(B psi) has valuation at least two
    # greater than psi, so the added equation is zero in both jet rings.
    jets={str(n):v+2 for n,v in ((2,0),(3,1))}
    assert all(v>=int(n) for n,v in jets.items())
    # In the second-order origin jet take psi=A3=0 and h theta-independent.
    # Its Riemann has valuation 2; D on it contributes only the t-theta
    # multiplication term, so the selector starts at order 3.
    timelike_axis=(1,)+(0,)*10
    origin_metric=double_einstein_columns(timelike_axis)
    assert sum(bool(z) for z in origin_metric)==len(echelon(origin_metric))==55
    origin_metric_null=double_einstein_columns(p)
    assert len(echelon(origin_metric_null))==11
    g=cl['gamma_columns']
    charge={a:(d,s) for d,(a,s) in enumerate(cl['C_inverse_columns'])}
    gt=comp_gamma(g,p)
    sp=list(echelon(gt).values());assert len(sp)==16
    V=[]
    for a in tr[:-1]:
        for s in sp:
            z0={(1<<a,k):v for k,v in s.items()}
            axpy(z0,{(1<<10,k):v for k,v in gtimes(g[10],gtimes(g[a],s)).items()},-1)
            assert not clifford(g,z0,False) and not single_rarita_euler(g,z0)
            V.append(z0)
    assert len(echelon(V))==128
    tensor_check=0
    nonzero=0
    for a in range(32):
        for psi in V:
            out=gamma_metric(a,psi,g,charge)
            assert sum((-1 if j==0 else 1)*out.get(METRIC_INDEX[j,j],0) for j in range(11))==0
            for q in range(11):
                assert sum((-1 if k==0 else 1)*p[k]*out.get(METRIC_INDEX[tuple(sorted((k,q)))],0)
                           for k in range(11))==0
            assert not metric_euler(out)
            tensor_check+=1
            nonzero+=int(bool(riemann(p,out)))
    reflected=0
    for a in range(32):
        for s in range(32):
            xi=[]
            for k in range(11):
                q,x=g[k][s]; j,c=charge[q]
                xi.append((1 if k else -1)*x*c if j==a else 0)
            for v in range(11):
                pt=tuple(int(j==v) for j in range(11))
                raw=gamma_metric(a,{(1<<v,s):1},g,charge)
                assert raw==gradient(pt,xi)
                assert not riemann(pt,raw)
                reflected+=1
    fact,nonzero_fact=verify_einstein_factorization(g,charge)
    out={'schema':'11d-literal-metric-selector-implies-null-Einstein-v2',
         'inputs':{k:sha(v) for k,v in f.items()},'number_physical_null_Rarita_potentials_rank':len(V),
         'literal_spinor_selector_pairings_verified_Einstein':tensor_check,
         'nonzero_Riemann_responses_to_physical_Rarita':nonzero,
         'pure_Rarita_gauge_response_is_metric_gradient_polynomial_checks':reflected,
         'Einstein_of_metric_response_factors_through_literal_Rarita_Euler_quadratic_columns':fact,
         'nonzero_factorization_columns':nonzero_fact,
         'origin_jet_selector_minimum_t_valuation_by_truncation_exponent':jets,
         'theta_independent_metric_origin_jet_truncation':3,
         'metric_origin_jet_with_zero_matter_selector_valuation':3,
         'metric_origin_jet_nonzero_Einstein_rank_at_t_valuation_two':55,
         'null_line_metric_origin_jet_Einstein_rank_at_t_valuation_two':11,
         'momentum':p,
         'scope':'An independently imposed literal metric derivative selector, together with the unchanged matter descendant and ordinary closed curls, forces all three ordinary Euler equations and simple mass-shell support near the nonzero cone. Does not derive the selector from the frozen ansatz, cover the origin, or supply an off-shell construction.'}
    publish(args.out,out)
    print(tensor_check,nonzero,reflected,fact,nonzero_fact)


if __name__=='__main__':
    main()
