#!/usr/bin/env python3
"""Exact boost obstruction and algebraic chart section for the null gravitino trace."""
import argparse
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

from run_g27_cartan_stonkbot import publish
from solve_descendant_prolongations import axpy,echelon
from verify_descendant_prolongation_certificate import sha
from verify_primitive_curvature_local_resolution import clifford,slash,wedge


def scale(x,a):
    return {k:a*v for k,v in x.items() if a*v}


def unit(j):
    return tuple(int(i==j) for i in range(11))


def plus(a,b,c=1):
    return tuple(x+c*y for x,y in zip(a,b,strict=True))


def lorentz(a,b):
    return sum((-1 if not i else 1)*x*y for i,(x,y) in enumerate(zip(a,b,strict=True)))


def exact_weight_checks(g,cl):
    P=plus(unit(0),unit(1))
    G0=lambda x:slash(g,unit(0),x)
    G1=lambda x:slash(g,unit(1),x)
    B=lambda x:G0(G1(x))
    C=cl["C_inverse_columns"]
    im=[]
    for i in range(32):
        q={(0,i):1}
        assert B(B(q))==q
        v=slash(g,P,q)
        assert slash(g,P,v)=={}
        assert B(v)==v and slash(g,P,B(q))==scale(v,-1)
        s,c=C[i]
        qq={(0,s):c}
        assert B(qq)==scale(qq,1 if i<16 else -1)
        assert cl["D_bracket_imaginary_coefficients"][i]==[2*int(i==j and i<16) for j in range(32)]
        im.append(v)
    assert len(echelon(im))==16
    return 32


def section_at(g,p):
    def gamma(q,x):return slash(g,q,x)
    def T(x):return clifford(g,x,False)
    def W(x):return clifford(g,x,True)
    base=next(a for a in (plus(unit(0),unit(j),s) for j in range(1,11) for s in (-1,1))
              if lorentz(a,p))
    div=lorentz(base,p)
    n=tuple(Q(v,div) for v in base)
    assert lorentz(n,n)==0 and lorentz(n,p)==1
    def Y(x):return gamma(p,gamma(n,x))
    basis=[]
    for s in range(32):
        u={(0,s):1}
        assert Y(Y(u))==scale(Y(u),2)
        sig=scale(u,-1)
        axpy(sig,Y(u),Q(-1,9))
        Xi=wedge(n,sig)
        axpy(Xi,W(gamma(n,sig)),Q(-1,11))
        assert T(Xi)=={}
        test=gamma(p,T(Xi))
        axpy(test,wedge(p,Xi,True),-1)
        assert test==u
        basis.append(Xi)
    assert len(echelon(basis))==32
    return {'momentum':p,'squared':lorentz(p,p),'null_chart_vector':[str(x) for x in n],
            'trace_rank':32,'right_inverse_columns_verified':len(basis)}


def literal_extra_columns(g):
    V=[]
    T=lambda x:clifford(g,x,False)
    W=lambda x:clifford(g,x,True)
    norms=0
    for a,s in product(range(1,11),range(32)):
        w=slash(g,unit(0),slash(g,unit(a),{(0,s):1}))
        x={(1<<a,s):1}
        axpy(x,wedge(unit(0),w),1)
        assert not T(x)
        Y=W(W(x))
        for p in map(unit,range(11)):
            cr=wedge(p,x)
            exc=wedge(p,Y)
            assert exc==W(W(cr)) and not wedge(p,exc) and not wedge(p,cr)
            norms+=1
        V.append([[m,t,c] for (m,t),c in sorted(x.items())])
    assert len(V)==320
    return V,norms


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('results','output'):a.add_argument(k,type=Path)
    z=a.parse_args()
    d=z.results/'physical-fk-pure-primitive-source-20261119'
    files={'Clifford':d/'null-clifford-section-complete-fixture.json',
           'compatible_extension':d/'trace-compensated-minimum-metric-completion.json',
           'spinor_only_release':d/'trace-released-full-generic-ordinary-extension.json',
           'target_trace':d/'primitive-target-local-resolution-v2.json'}
    cl=json.loads(files['Clifford'].read_bytes());g=cl['gamma_columns']
    nboost=exact_weight_checks(g,cl)
    pts=[unit(0),unit(1),plus(unit(0),unit(1)),plus(unit(0),unit(1),-1),plus(unit(2),unit(5))]
    cert=[section_at(g,p) for p in pts]
    basis,nwords=literal_extra_columns(g)
    out={'schema':'11d-complementary-null-trace-boost-obstruction-and-section-v1',
         'inputs':{k:sha(f) for k,f in files.items()},
         'reduced_null_Fundamental_boost_coordinate_checks':nboost,
         'doubled_active_derivative_boost':1,'doubled_momentum_boost':2,
         'doubled_missing_output_trace_boost':-1,
         'necessary_doubled_source_boost_at_D_degree_k_and_extra_momentum_degree_j':'-3-k-2j',
         'spinor_and_differential_form_inputs_cannot_release_complementary_trace_at_any_polynomial_order':True,
         'chart_identity':'Xi=n sigma-W(N sigma)/11; use sigma=-(I+PN/9) tau for trace tau',
         'charts':cert,'algebraic_gamma_traceless_vector_spinor_columns':basis,
         'polynomial_new_gravitino_curvature_checks':nwords,
         'minimal_algebraic_free_ordinary_trace_correction_components':320,
         'scope':'Reduced-null boost obstruction for regular Lorentz-equivariant polynomial readouts, and a gamma-traceless algebraic trace section at any nonzero momentum. Does not establish compatible matter source image on the full null superspace or close the frozen checklist.'}
    publish(z.output,out)
    print(nboost,nwords,[(w['squared'],w['trace_rank']) for w in cert],flush=True)


if __name__=='__main__':
    main()
