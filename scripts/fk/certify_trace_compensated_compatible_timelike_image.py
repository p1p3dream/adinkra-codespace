#!/usr/bin/env python3
"""Certify the complete ordinary compatible image of the trace-compensated extension."""
import argparse
from functools import lru_cache
from itertools import combinations,product
import json
from pathlib import Path

from check_frozen_flat_a3_injectivity import (
    PIN,SPATIAL,S,accum,axpy,exterior_gamma,gram_checks,metric_and_spin_checks,q_quad,
    signed_comp,signed_transpose,spin_on_values,cartan_checks,projection_checks,
)
from run_g27_cartan_stonkbot import publish
from verify_descendant_prolongation_certificate import sha


def gram_three(g):
    masks=[sum(1<<j for j in p) for p in combinations(SPATIAL,3)]

    def columns(m):
        Y={}
        TY={}
        for a in SPATIAL:
            if not (m>>a)&1:continue
            n=m^(1<<a)
            x=(-1)**((m&((1<<a)-1)).bit_count())
            Y.setdefault(n,[]).append((x,g[a]))
            for b in SPATIAL:
                if not (n>>b)&1:continue
                k=n^(1<<b)
                y=(-1)**((n&((1<<b)-1)).bit_count())
                TY.setdefault(k,[]).append((x*y,signed_comp(g[b],g[a])))
        return Y,TY

    @lru_cache(None)
    def qprod(A,B):
        return q_quad(signed_comp(signed_transpose(A),B))

    def gram(A,B):
        q={}
        for k in A.keys()&B.keys():
            for v,g0 in A[k]:
                for w,g1 in B[k]:
                    axpy(q,qprod(g0,g1),v*w)
        return q

    ops=[columns(m) for m in masks]
    for i,j in product(range(len(ops)),repeat=2):
        Y0,T0=ops[i];Y1,T1=ops[j]
        q=gram(Y0,Y1)
        v=axpy({k:8*x for k,x in q.items()},gram(T0,T1),-1)
        assert v==({0:384} if i==j else {}),(i,j,v)
    return len(ops)**2


def check_projections_and_time_signs(g):
    Ts=lambda x:exterior_gamma(g,x,axes=SPATIAL)
    Ws=lambda x:exterior_gamma(g,x,wedge=True,axes=SPATIAL)
    T=lambda x:exterior_gamma(g,x)
    W=lambda x:exterior_gamma(g,x,wedge=True)

    def wedge_d(x,axes):
        out={}
        for (mask,s),v in x.items():
            for a in axes:
                b=1<<a
                if mask&b:continue
                d,w=g[a][s]
                sg=(-1)**((mask&(b-1)).bit_count())*(-1 if a==0 else 1)
                accum(out,(mask|b,d),sg*w*v)
        return out

    def time(x):
        assert all(not m&1 for m,s in x)
        return {(m|1,s):v for (m,s),v in x.items()}

    # TW=8I+WT on the Euclidean spatial one-form spinor; its value on
    # the trace-free subspace is what enters the norm of W_s P.
    small=0
    for a,s in product(SPATIAL,range(S)):
        e={(1<<a,s):1}
        assert Ts(Ws(e))==axpy({k:8*v for k,v in e.items()},Ws(Ts(e)))
        L=axpy({k:10*v for k,v in e.items()},Ws(Ts(e)),-1)
        assert not Ts(L)
        PL=spin_on_values(L,g[0])
        assert not Ts(PL) and Ts(Ws(PL))=={k:8*v for k,v in PL.items()}
        Z=time(L)
        assert T(Z)==PL and not T(T(Z))
        assert T(W(PL))=={k:9*v for k,v in PL.items()}
        # For Z=e0 wedge L the actual projected U is
        # [50 Z + 3 W P L]/56. Check both potential components.
        U=axpy({k:50*v for k,v in Z.items()},W(PL),3)
        raw=wedge_d(U,range(11))
        assert {k:v for k,v in raw.items() if k[0]&1}=={k:-56*v for k,v in time(wedge_d(L,SPATIAL)).items()}
        A=Ws(PL)
        assert {k:v for k,v in raw.items() if not k[0]&1}=={k:3*v for k,v in wedge_d(A,SPATIAL).items()}
        small+=1
    large=0
    for (i,j),s in product(combinations(SPATIAL,2),range(S)):
        e={((1<<i)|(1<<j),s):1}
        t=Ts(e)
        # The bare connection acts only through the spatial gamma trace.
        # T^2(e0 wedge e) = -2 P Ts(e) + e0 wedge Ts^2(e).
        v0=axpy({k:-2*v for k,v in spin_on_values(t,g[0]).items()},time(Ts(t)))
        assert T(T(time(e)))==v0
        B=axpy({k:144*v for k,v in e.items()},Ws(t),-18)
        axpy(B,Ws(Ws(Ts(t))))
        assert not Ts(B) and not T(B)
        assert not T(T(time(B)))
        large+=1
    return small,large


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('results',type=Path)
    a.add_argument('output',type=Path)
    z=a.parse_args()
    p=z.results/'physical-fk-pure-primitive-source-20261119'
    r=z.results/'physical-fk-unchanged-descendant-prolongation-20261119'
    d=z.results/'physical-dual-typed-first-local-gauge-20261119'
    files={'Clifford':r/'global-translation-20261119.json',
           'trace_compensated_gauge_and_symbol':p/'trace-compensator-gauge-and-jets.json',
           'trace_compatibility':p/'primitive-target-local-resolution-v2.json',
           'typed_metric_rank':d/'frozen-timelike-metric-Casimir-rank.json',
           'combined_F_assembly':p/'combined-PBW-F-assembly-v2.json'}
    assert sha(files['Clifford'])==PIN
    new=json.loads(files['Clifford'].read_bytes())
    g=tuple(tuple(map(tuple,m)) for m in new['gamma_columns'])
    metric_and_spin_checks(g,new['translation_i_coefficients'])
    projection_checks(g)
    # The spatial two-form norm lower bound follows from these exact
    # ordered polynomial checks and the prior highest-weight Casimir bound.
    gram_checks(g)
    assert cartan_checks(g)==[4,4]
    three=gram_three(g)
    low,high=check_projections_and_time_signs(g)
    D=2**16
    metric=json.loads(files['typed_metric_rank'].read_bytes())
    metric_rank=metric['exact_ordinary_metric_curvature_rank_on_simple_Clifford_module']
    assert metric_rank==55*D-4290
    # The correction norm is <=64*(3/56) and cannot cancel the
    # smallest spatial-twoform singular value, >=sqrt(32).
    assert 24**2<32*7**2
    out={'schema':'11d-trace-compensated-compatible-timelike-ordinary-image-v1',
         'inputs':{k:sha(f) for k,f in files.items()},
         'ordered_spatial_threeform_gram_rows_compared':three,
         'eight_YadjY_minus_TYadjTY_constant':384,
         'squared_spatial_threeform_singular_value_lower_bound':48,
         'squared_spatial_twoform_singular_value_lower_bound':32,
         'timelike_projected_connection_oneform_columns':low,
         'timelike_spatial_gamma_traceless_twoform_columns':high,
         'temporal_threeform_correction_norm_upper_bound':[24,7],
         'full_literal_matter_potential_image_per_minimal_module':(165+320)*D,
         'ordinary_matter_curvature_image_per_minimal_module':(165+320-45-32)*D,
         'ordinary_combined_curvature_image_per_minimal_module':metric_rank+408*D,
         'ordinary_combined_curvature_image_regular_PBW':(metric_rank+408*D)*D,
         'ordinary_independent_full_target_cokernel_per_minimal_module':32*D+4290,
         'ordinary_independent_full_target_cokernel_regular_PBW':(32*D+4290)*D,
         'scope':'The changed 1760 trace-compensated source saturates the compatible ordinary matter graph at generic nonnull momentum. The metric is unchanged, and primitive curvatures are not included in this image rank. This is not the frozen construction or a mass-shell result.'}
    publish(z.output,out)
    print(three,low,high,out['ordinary_combined_curvature_image_regular_PBW'],flush=True)


if __name__=='__main__':
    main()
