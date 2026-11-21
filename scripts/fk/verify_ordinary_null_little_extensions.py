#!/usr/bin/env python3
"""Exact null little-translation extensions of the ordinary Euler potentials."""
import argparse
from collections import defaultdict
from itertools import combinations
import json
from pathlib import Path

from run_g27_cartan_stonkbot import publish
from solve_descendant_prolongations import add,axpy,echelon
from verify_component_curvature_chart import (
    METRIC_INDEX,SYMM,gradient,mask,riemann,metric_readout,
)
from verify_primitive_curvature_local_resolution import clifford,wedge
from verify_descendant_prolongation_certificate import sha

N=11
S=32
p=(1,1)+(0,)*9
tr=tuple(range(2,11))
eta=lambda x:-1 if x==0 else 1


def basis(k,n):
    return tuple(int(k==i) for i in range(n))


def vector_generator(i):
    rows=[]
    for a in range(N):
        w={}
        if a==i:
            for v,t in enumerate(p):
                if t:add(w,v,2*t)
        if p[a]:add(w,i,-2*p[a]*eta(a))
        rows.append(w)
    assert not extend(p,rows)
    return rows


def extend(x,A):
    w={}
    for j,a in enumerate(x):
        if a:axpy(w,A[j],a)
    return w


def spin_act(g,s):
    return extend([s.get(j,0) for j in range(S)],g)


def gtimes(g,x):
    out={}
    for j,c in x.items():
        k,v=g[j];add(out,k,c*v)
    return out


def comp_gamma(g,p):
    return [{t:w for t,w in op.items() if w}
            for j in range(S) for op in [gamma_vector(g,p,{j:1})]]


def gamma_vector(g,v,x):
    out={}
    for a,c in enumerate(v):
        if c:axpy(out,gtimes(g[a],x),c)
    return out


def form_derive(A,inp,spin=None):
    out={}
    for (m,s),val in inp.items():
        for a in range(N):
            if not m&(1<<a):continue
            for b,c in A[a].items():
                if b!=a and (m&(1<<b)):continue
                lo,hi=sorted((a,b))
                flips=(m&((1<<hi)-(1<<(lo+1)))).bit_count() if a!=b else 0
                add(out,(m^(1<<a)^(1<<b),s),val*c*(-1)**flips)
        if spin is not None:
            for t,c in spin[s].items():add(out,(m,t),val*c)
    return out


def metric_derive(A,inp):
    out={}
    for j,c in inp.items():
        u,v=SYMM[j]
        for x,y in ((u,v),) if u==v else ((u,v),(v,u)):
            for o,w in A[x].items():
                if o<=y:add(out,METRIC_INDEX[o,y],c*w)
            for o,w in A[y].items():
                if x<=o:add(out,METRIC_INDEX[x,o],c*w)
    return out


def metric_euler(h):
    R=riemann(p,h);out={}
    for a in range(N):
        axpy(out,metric_readout(R,basis(a,N)),eta(a))
    return out


def single_rarita_euler(g,x):
    R=wedge(p,x)
    a=clifford(g,R,False)
    b=clifford(g,clifford(g,a,False),True)
    axpy(b,a,-2)
    return b


def in_span(x,piv):
    z=dict(x)
    while z:
        j=min(z)
        if j not in piv:return False
        axpy(z,piv[j],-z[j])
    return True


def invariants(dim,actions):
    constraints=defaultdict(dict)
    for i,columns in enumerate(actions):
        for j,col in enumerate(columns):
            for k,v in col.items():add(constraints[i,k],j,v)
    return dim-len(echelon(constraints.values()))


def canon_digest(cs):
    nums=[]
    for y in cs:
        z=[]
        for k,v in sorted(y.items()):
            num,den=v.as_integer_ratio()
            z.append((k,num,den))
        nums.append(z)
    import hashlib
    return hashlib.sha256(json.dumps(nums,separators=(',',':')).encode()).hexdigest()


def verify_sector(name,V,K,J,Ev,Curv,known):
    B=[*K,*V]
    basis_space=echelon(B)
    gauge=echelon(K)
    assert len(basis_space)==len(B) and len(gauge)==len(K)
    assert all(not Ev(x) for x in B)
    assert all(not Curv(x) for x in K)
    images=[[N(x) for x in B] for N in J]
    assert all(in_span(s,gauge) and not Curv(s) for R in images for s in R)
    for i,j in combinations(range(len(J)),2):
        assert all(J[i](y)==J[j](x) for x,y in zip(images[i],images[j],strict=True))
    inv=invariants(len(B),images)
    inv_gauge=invariants(len(K),[r[:len(K)] for r in images])
    assert inv==inv_gauge
    power=[]
    T=basis_space
    while T:
        Q=echelon(N(v) for v in T.values() for N in J)
        assert len(Q)<len(T)
        assert all(in_span(y,T) for y in Q.values())
        power.append(len(Q))
        T=Q
    orbit=echelon(x for columns in images for x in columns[len(K):])
    primitive=len(orbit); prev=-1
    while len(orbit)!=prev:
        prev=len(orbit)
        orbit=echelon([*orbit.values(),*(N(y) for y in orbit.values() for N in J)])
    k=(len(B),len(K),len(V),inv,inv_gauge,power,primitive)
    assert k==known,(name,k,known)
    assert len(orbit)==power[0] and all(in_span(y,orbit) for r in images for y in r)
    return {'sector':name,'Euler_kernel_dimension':len(B),'gauge_dimension':len(K),
            'physical_quotient_dimension':len(V),'little_translation_invariants':inv,
            'gauge_invariants':inv_gauge,'physical_classes_with_invariant_representatives_dimension':0,
            'successive_translation_image_dimensions':power,'span_of_first_physical_shifts':primitive,
            'translation_stable_gauge_directions_required_for_a_section':len(orbit),
            'Euler_potential_basis_sha256':canon_digest(B),
            'little_action_sha256':canon_digest(y for r in images for y in r),
            'all_ordinary_Euler_equations_verified':True,
            'all_translations_commute_and_act_as_gauge_on_Euler_kernel':True}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ('gamma','chart','output'):ap.add_argument(k,type=Path)
    a=ap.parse_args()
    g=json.loads(a.gamma.read_bytes())['gamma_columns']
    old=json.loads(a.chart.read_bytes())
    assert old['gamma_fixture_sha256']==sha(a.gamma)
    info,=[v for v in old['chart_checks'] if v['p']==list(p)]
    assert info['ordinary_euler_kernel_mod_gauge']==[44,84,128]
    P=comp_gamma(g,p)
    assert all(not spin_act(P,x) for x in P)
    Sp=list(echelon(P).values());assert len(Sp)==16
    A=[vector_generator(i) for i in tr]
    J=[[spin_act(P,gtimes(g[i],{s:1})) for s in range(S)] for i in tr]
    for G,xi in zip(A,J,strict=True):
        for i in range(N):
            for s in range(S):
                x=spin_act(xi,gtimes(g[i],{s:1}))
                axpy(x,gtimes(g[i],xi[s]),-1)
                y=gamma_vector(g,[G[i].get(a,0) for a in range(N)],{s:1})
                assert x==y
        assert all(not spin_act(xi,x) for x in Sp)
    mh=[{METRIC_INDEX[i,j]:1} for i,j in combinations(tr,2)]
    mh+=[{METRIC_INDEX[i,i]:1,METRIC_INDEX[10,10]:-1} for i in tr[:-1]]
    ph=[gradient(p,basis(i,N)) for i in range(N)]
    a3=[{(mask(q),0):1} for q in combinations(tr,3)]
    b2=[wedge(p,{(mask(q),0):1}) for q in combinations(range(1,N),2)]
    vpsi=[]
    for i in tr[:-1]:
        for s in Sp:
            apsi={(1<<i,x):v for x,v in s.items()}
            axpy(apsi,{(1<<10,x):v for x,v in gtimes(g[10],gtimes(g[i],s)).items()},-1)
            assert not clifford(g,apsi,False)
            vpsi.append(apsi)
    epsi=[wedge(p,{(0,s):1}) for s in range(S)]
    outputs=[
       verify_sector('Einstein',mh,ph,[lambda x,y=y:metric_derive(y,x) for y in A],
                     metric_euler,lambda x:riemann(p,x),(55,11,44,1,1,[10,1,0],9)),
       verify_sector('Maxwell-three-form',a3,b2,[lambda x,y=y:form_derive(y,x) for y in A],
                     lambda x:wedge(p,wedge(p,x),True),lambda x:wedge(p,x),(129,45,84,36,36,[36,0],36)),
       verify_sector('Rarita-Schwinger',vpsi,epsi,
                     [lambda x,y=y,j=j:form_derive(y,x,j) for y,j in zip(A,J,strict=True)],
                     lambda x:single_rarita_euler(g,x),lambda x:wedge(p,x),(160,32,128,16,16,[16,0],16))]
    out={'schema':'11d-ordinary-null-Euler-little-translation-extensions-v1',
         'inputs':{'gamma_fixture_sha256':sha(a.gamma),'independent_component_chart_sha256':sha(a.chart)},
         'momentum':p,'translation_generators':9,'Lorentz_spin_commutator_checks':9*N*S,
         'sectors':outputs,'scope':'At every nonzero null momentum by Lorentz covariance. Euler quotient exists but no equivariant choice of representatives or equivariant right inverse on any nonzero class; not a new field equation or an off-shell lift.'}
    publish(a.output,out)
    for w in outputs:print(w['sector'],w['Euler_kernel_dimension'],w['successive_translation_image_dimensions'],
                            w['physical_classes_with_invariant_representatives_dimension'])


if __name__=='__main__':
    main()
