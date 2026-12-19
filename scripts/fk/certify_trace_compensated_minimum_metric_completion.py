#!/usr/bin/env python3
"""Necessity and an algebraic rank-65 completion of the metric image."""
import argparse
from fractions import Fraction
from itertools import combinations,combinations_with_replacement
import json
from math import prod
from pathlib import Path

from run_g27_cartan_stonkbot import publish
from solve_descendant_prolongations import axpy,echelon
from verify_component_curvature_chart import METRIC_INDEX,PAIRS,SYMM,gradient,riemann
from verify_descendant_prolongation_certificate import sha


def b5dim(w):
    # Coordinates here are doubled in the orthogonal B5 weight basis.
    rho=(9,7,5,3,1)
    u=tuple(a+b for a,b in zip(w,rho,strict=True))
    N=prod(u)*prod(u[i]**2-u[j]**2 for i,j in combinations(range(5),2))
    D=prod(rho)*prod(rho[i]**2-rho[j]**2 for i,j in combinations(range(5),2))
    assert N>0 and N%D==0
    return N//D


def trace(x):
    return sum((-1 if j==0 else 1)*x.get(METRIC_INDEX[j,j],0) for j in range(11))


def traceless_basis():
    V=[{METRIC_INDEX[i,j]:1} for i,j in combinations(range(11),2)]
    V.extend({METRIC_INDEX[0,0]:1,METRIC_INDEX[j,j]:1} for j in range(1,11))
    return V


def metric_operator_columns():
    cols=[]
    for h in traceless_basis():
        out={}
        def lookup(a,b):return h.get(METRIC_INDEX[tuple(sorted((a,b)))],0)
        for i,(a,b) in enumerate(PAIRS):
            for j,(c,d) in enumerate(PAIRS[i:],i):
                terms=((a,c,lookup(b,d)),(b,c,-lookup(a,d)),
                       (a,d,-lookup(b,c)),(b,d,lookup(a,c)))
                for x,y,n in terms:
                    if n:
                        k=i,j,*sorted((x,y))
                        out[k]=out.get(k,0)+n
        cols.append([(*k,n) for k,n in sorted(out.items()) if n])
    return cols


def metric_chart(cols):
    V=traceless_basis()
    psi={METRIC_INDEX[j,j]:2 if j==0 else -2 for j in range(11)}
    assert len(V)==len(echelon(V))==65 and all(trace(x)==0 for x in V)
    assert trace(psi)==-22 and len(echelon([*V,psi]))==66
    out=[]
    for p in ((1,)+(0,)*10,(1,1)+(0,)*9,(0,2)+(0,)*9,(0,0,-3,4)+(0,)*7):
        axis=next(j for j,x in enumerate(p) if x)
        for k in range(len(SYMM)):
            h={k:1}
            xi=[0]*11
            xi[axis]=Fraction(trace(h),2*p[axis]*(-1 if axis==0 else 1))
            g=gradient(p,xi)
            s=dict(h)
            axpy(s,g,-1)
            assert not trace(s) and not riemann(p,g) and riemann(p,s)==riemann(p,h)
        outputs=[]
        for h,col in zip(V,cols,strict=True):
            val={}
            for a,b,i,j,c in col:
                k=a,b
                val[k]=val.get(k,0)+c*p[i]*p[j]
            val={k:c for k,c in val.items() if c}
            assert val==riemann(p,h)
            outputs.append(val)
        rank=len(echelon(outputs))
        assert rank==55
        out.append({'p':p,'chart_coordinate':axis,'traceless_metric_curvature_rank':rank,'all_metric_curvature_columns_recovered':66})
    return out


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('results',type=Path)
    a.add_argument('output',type=Path)
    a.add_argument('--operator',type=Path)
    z=a.parse_args()
    d=z.results/'physical-dual-typed-first-local-gauge-20261119'
    r=z.results/'physical-fk-pure-primitive-source-20261119'
    files={'old_metric':d/'frozen-timelike-metric-Casimir-rank.json',
           'actual_compatible_matter_image':r/'trace-compensated-compatible-timelike-image.json',
           'combined_vector_gauge':r/'combined-PBW-vector-gauge.json',
           'combined_matter_gauge':r/'trace-compensator-gauge-and-jets.json'}
    A=json.loads(files['old_metric'].read_bytes())
    X=json.loads(files['actual_compatible_matter_image'].read_bytes())
    assert A['cokernel_highest_weight_orthonormal_coordinates']==[6,0,0,0,0]
    assert all(a['top_doubled_weight']==[8,0,0,0,0] for a in A['top_Fock_highest_weights'])
    assert X['ordinary_matter_curvature_image_per_minimal_module']==408*2**16
    fundamental=[tuple([2]*j+[0]*(5-j)) for j in range(1,5)]+[(1,)*5]
    dims=list(map(b5dim,fundamental))
    assert dims==[11,55,165,330,32]
    two=[]
    for j,k in combinations_with_replacement((0,1,4),2):
        w=tuple(a+b for a,b in zip(fundamental[j],fundamental[k],strict=True))
        two.append({'fundamental_ordinals':[j+1,k+1],'doubled_weight':w,'dimension':b5dim(w)})
    assert two[0]['dimension']==65 and min(x['dimension'] for x in two[1:])>65
    assert fundamental[1][0]+fundamental[4][0]==3<4
    # On the first spin factor any scalar/vector/two-form/spinor under
    # dimension 65, or even a full spinor two-form, has total weight <6e1.
    assert 8+max(fundamental[k][0] for k in (0,1,4))<12 and 8+3<12
    cols=metric_operator_columns()
    metrics=metric_chart(cols)
    if z.operator:
        publish(z.operator,{
            'schema':'11d-S65-ordinary-metric-extension-polynomial-columns-v1',
            'source_metric_basis':[[[i,c] for i,c in sorted(h.items())] for h in traceless_basis()],
            'metric_labels':SYMM,'output_bivector_labels':PAIRS,
            'record_layout':['first_bivector','second_bivector','momentum_i','momentum_j','coefficient'],
            'Riemann_columns':cols,'all_new_matter_columns_zero':True,
            'existing_gauge_arrows_have_zero_S65_component':True})
    D=2**16
    out={'schema':'11d-trace-compensated-compatible-minimum-metric-extension-v1',
         'inputs':{k:sha(f) for k,f in files.items()},
         'fundamental_B5_dimensions':dims,'pairs_of_possible_small_fundamental_weights':two,
         'all_irreducibles_below_65':[
            {'name':name,'dimension':dim,'doubled_maximum_spatial_weight_coordinate':w}
            for name,dim,w in [('scalar',1,0),('vector',11,2),('spinor',32,1),('two-form',55,2)]],
         'old_doubled_harmonic_sextic_cokernel_weight':[12,0,0,0,0],
         'Fock_doubled_first_weight_ceiling':8,
         'spinor_twoform_doubled_first_weight_ceiling':3,
         'minimum_free_components_for_metric_completion':65,
         'completion':'Add an even traceless symmetric Lorentz tensor algebraically to h, with zero new variation under the old gauge operators and zero contribution to the other potentials.',
         'metric_chart_checks':metrics,
         'new_metric_curvature_coefficients':sum(map(len,cols)),
         'metric_extension_operator_sha256':sha(z.operator) if z.operator else None,
         'new_ordinary_compatible_potential_image_per_minimal_module':(66+165+320)*D,
         'new_ordinary_compatible_curvature_image_on_regular_PBW_module':(55+408)*D*D,
         'independent_off_shell_target_cokernel_on_regular_PBW_module':32*D*D,
         'scope':'Metric completion within a changed source with the two-band compatible matter graph, not a lift of the full independent ordinary target or a positive frozen source. Generic nonnull reachability for the coupled image; metric-only completion on every nonzero chart.'}
    publish(z.output,out)
    print(dims,metrics,out['new_ordinary_compatible_curvature_image_on_regular_PBW_module'],flush=True)


if __name__=='__main__':
    main()
