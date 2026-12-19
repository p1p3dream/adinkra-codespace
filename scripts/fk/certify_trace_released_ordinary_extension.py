#!/usr/bin/env python3
"""Seal the separate, trace-released ordinary F/K extension and its exact column append."""
import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path

from run_g27_cartan_stonkbot import publish
from solve_descendant_prolongations import axpy,echelon
from verify_descendant_prolongation_certificate import sha
from verify_primitive_curvature_local_resolution import clifford,slash,wedge


def scaled(v,n):
    return {k:n*x for k,x in v.items() if n*x}


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('results','output','operator'):a.add_argument(k,type=Path)
    z=a.parse_args()
    d=z.results/'physical-fk-pure-primitive-source-20261119'
    files={'completed_compatible_source':d/'trace-compensated-minimum-metric-completion.json',
           'additional_metric_columns':d/'trace-compensated-S65-metric-extension-operator.json',
           'Clifford':d/'null-clifford-section-complete-fixture.json',
           'full_existing_gauge':d/'combined-PBW-vector-gauge.json',
           'matter_gauge':d/'trace-compensator-gauge-and-jets.json'}
    X=json.loads(files['completed_compatible_source'].read_bytes())
    assert X['metric_extension_operator_sha256']==sha(files['additional_metric_columns'])
    D=2**16
    assert X['independent_off_shell_target_cokernel_on_regular_PBW_module']==32*D*D
    g=json.loads(files['Clifford'].read_bytes())['gamma_columns']
    W=lambda u:clifford(g,u,True)
    T=lambda u:clifford(g,u,False)
    units=[tuple(int(a==b) for a in range(11)) for b in range(11)]
    rep=[units[0],units[1],tuple(a+b for a,b in zip(units[0],units[1])),
         tuple(a+b+c for a,b,c in zip(units[2],units[3],units[5]))]
    C=[]; lower=0; bianchi=0
    for s in range(32):
        v={(0,s):1}
        w=W(v);w3=W(W(w))
        assert T(w)==scaled(v,11)
        curl=[];correction=[]
        for j,p in enumerate(units):
            H=slash(g,p,T(w))
            axpy(H,wedge(p,w,True),-1)
            assert H==scaled(slash(g,p,v),10)
            Omega=T(T(w3))
            U=slash(g,p,T(Omega))
            axpy(U,wedge(p,Omega,True),-3)
            assert U==scaled(slash(g,p,v),4320)
            cr=wedge(p,w)
            d3=wedge(p,w3)
            assert d3==W(W(cr))
            curl.extend((j,m,t,n,1) for (m,t),n in sorted(cr.items()))
            correction.extend((j,m,t,n,4) for (m,t),n in sorted(d3.items()))
            lower+=1
        for i,j in combinations_with_replacement(range(11),2):
            p=tuple(a+b for a,b in zip(units[i],units[j],strict=True))
            assert not wedge(p,wedge(p,w)) and not wedge(p,wedge(p,w3))
            bianchi+=1
        C.append({'spinor_source_column':s,'ordinary_Rarita_curl':curl,'extra_nonprimitive_descendant':correction})
    trace_ranks=[]
    for p in rep:
        E=[slash(g,p,{(0,s):1}) for s in range(32)]
        R=[wedge(p,W({(0,s):1})) for s in range(32)]
        n=-p[0]**2+sum(x*x for x in p[1:])
        expected=32 if n else 16
        assert len(echelon(E))==expected and len(echelon(R))==32
        trace_ranks.append({'p':p,'momentum_square':n,'new_trace_rank':expected,'independent_new_Rarita_curl_rank':32})
    publish(z.operator,{'schema':'11d-trace-spinor-extension-polynomial-columns-v1',
                        'record_layout':['momentum_axis','form_mask','spinor','numerator','denominator'],
                        'columns':C,'all_new_metric_and_threeform_columns_zero':True,
                        'all_existing_gauges_have_zero_new_spinor_component':True})
    out={'schema':'11d-trace-released-full-generic-ordinary-FK-extension-v1',
         'inputs':{k:sha(v) for k,v in files.items()},
         'new_spinor_operator_sha256':sha(z.operator),
         'trace_readout_identity_columns':lower,'polynomial_Bianchi_column_checks':bianchi,
         'trace_and_Rarita_checks':trace_ranks,
         'source_columns':320+1+1760+65+32,
         'new_independent_spinor_components':32,
         'generic_ordinary_potential_rank_regular_PBW':(66+165+352)*D*D,
         'generic_ordinary_curvature_rank_regular_PBW':(55+120+320)*D*D,
         'additional_gauge_invariant_descendant':'(1/4) p wedge W^3 sigma',
         'scope':'A changed polynomial source and changed descendant with a full ordinary generic nonnull F image and the existing exact gauges. It does not fill the independent null off-shell trace, imply a finite action, or solve the unchanged frozen checklist.'}
    publish(z.output,out)
    print(trace_ranks,out['generic_ordinary_curvature_rank_regular_PBW'],flush=True)


if __name__=='__main__':
    main()
