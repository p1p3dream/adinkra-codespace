"""Spin(4) character gate from the actual metric-restricted D tuple space."""
from collections import Counter
from hashlib import sha256
from itertools import combinations,product
import json

from p05_doublet_dirac_quadratic_odd_square import kernel
from p05_doublet_euler_dressed_ward import row_conditions
from p05_doublet_gauge_spin32 import Data,I,Lift,eye,join,s,simp,zero
from p05_doublet_uncontracted_euler_first_bracket import adj,gram,old,root
from p05_six_silent_one_form_exact import dm


def torus(Js,n,vals):
    ret={}
    for a,b in product(vals,repeat=2):
        x=kernel((Js[0]-I*s.Rational(a,2)*eye(n)).col_join(Js[1]-I*s.Rational(b,2)*eye(n)))
        if x.cols:ret[a,b]=x
    assert sum(x.cols for x in ret.values())==n
    return ret


def irrep(W):
    k=max(abs(a) for a,b in W)+1
    j=max(abs(b) for a,b in W)+1
    D={}
    for a in range(k):
        for b in range(j):
            x=W[a,b]-W[a+2,b]-W[a,b+2]+W[a+2,b+2]
            assert x>=0
            if x:D[a,b]=x
    test=Counter()
    for (a,b),n in D.items():
        for i in range(-a,a+1,2):
            for j in range(-b,b+1,2):
                test[i,j]+=n
    assert test==W
    return D


def mul(A,B):
    out=Counter()
    for (a,b),x in A.items():
        for (c,d),y in B.items():
            for i in range(abs(a-c),a+c+1,2):
                for j in range(abs(b-d),b+d+1,2):out[i,j]+=x*y
    return out


def add(*Cs):
    x=Counter()
    for C in Cs:x.update(C)
    return dict((k,n) for k,n in x.items() if n)


def scale(n,C):
    return {a:n*b for a,b in C.items()}


def dim(C):
    return sum((a+1)*(b+1)*n for (a,b),n in C.items())


def serial(C):
    # Output SU(2) dimension labels rather than highest weights.
    return [[a+1,b+1,n] for (a,b),n in sorted(C.items()) if n]


def char_options(W):
    one={(0,0):1};v={(1,1):1};l={(1,0):1,(0,1):1}
    t={(2,0):1,(0,2):1};mid={(2,1):1,(1,2):1};head={(3,0):1,(0,3):1}
    E=add(scale(4,one),v);O=scale(2,l)
    Be=add(scale(8,one),scale(6,v),scale(2,t))
    F=add(scale(56,l),scale(26,mid),scale(8,head))
    sols=[]
    for c in range(4):
        A=add(scale(15-4*c,one),scale(9-c,v),scale(4,t))
        B=scale(2*c,l)
        assert dim(A)+dim(B)==75 and add(mul(A,O),mul(B,E))==F
        even=add(mul(A,E),mul(B,O))
        X2=add(even,scale(-1,Be),scale(-1,W))
        assert dim(even)==600 and dim(X2)==278
        sols.append(dict(c=c,even_oriented_multiplicities=serial(A),odd_oriented_multiplicities=serial(B),
                required_complement=serial(X2),negative_terms=serial({a:n for a,n in X2.items() if n<0}),
                admissible=all(n>=0 for n in X2.values())))
    return Be,F,sols


def main():
    d=Data();gb,gf,_=d.gauge_coefficients();B,F,f,b,K=old(d,gb,gf)
    V,G,digest=gram(f)
    N=V[0].T.col_join(V[1].T)
    for v in V[2:]:N=N.col_join(v.T)
    assert N.shape==(640,278)
    R=dm(row_conditions([a[:,:12] for a in f])); Nd=dm(N)
    assert (R*Nd).is_zero_matrix
    columns={}
    byrow={}
    for (r,c),e in N.todok().items():byrow.setdefault(r,{})[c]=e
    for r,m in sorted(byrow.items()):
        if len(m)!=1:continue
        (c,e),=m.items()
        if e==1:columns.setdefault(c,r)
    assert set(columns)==set(range(278))
    sli=dm(s.SparseMatrix(278,640,{(j,r):1 for j,r in columns.items()}))
    assert (sli*Nd)==dm(eye(278))
    qlift=Lift(d.E); rawf=d.F*F; flift=Lift(rawf)
    qq={};ff={};Gcheck=None
    for a,b in combinations(range(1,5),2):
        j=d.g[a]*d.g[b]/2
        u=s.SparseMatrix(11,11,{(a,b):1,(b,a):-1})
        q=qlift.coordinates(j*d.E)
        ff0=flift.coordinates((s.kronecker_product(u,eye(32))+s.kronecker_product(eye(11),j))*rawf)
        qq[a,b]=-q.T;ff[a,b]=-ff0.T
        act=dm(s.kronecker_product(-q.T,eye(80))+s.kronecker_product(eye(8),-ff0.T))
        v=act*Nd; assert (R*v).is_zero_matrix
        if Gcheck is None:
            Y=-(sli*v).to_Matrix().T
            ward=simp(adj(Y)*G+G*Y)
            if not zero(ward):
                ((i,k),entries)=sorted(ward.todok().items())[0]
                Gcheck=dict(rotation=[a,b],row=i,col=k,value=str(s.expand(entries)))
    qw=torus([qq[1,2],qq[3,4]],8,(-1,1))
    fw=torus([ff[1,2],ff[3,4]],80,(-3,-1,1,3))
    tm={}
    for (a,b),x in qw.items():
        for (c,d),y in fw.items():
            ij=a+c,b+d
            tm.setdefault(ij,[]).append(s.kronecker_product(x,y))
    weights=Counter()
    for (a,b),vs in tm.items():
        U=join(vs)
        m=U.cols-len((R*dm(U)).rref(method='GJ')[1])
        assert m>=0 and (a+b)%2==0 and (a-b)%2==0
        if m:weights[(a+b)//2,(a-b)//2]=m
    assert sum(weights.values())==278
    W=irrep(weights); assert dim(W)==278
    be,fo,cs=char_options(W)
    p=root()/'p05_doublet_carrier_image_quotient-20261202.json'
    h=sha256(p.read_bytes()).hexdigest()
    assert h=='b747c0b8f95634edb03715b73b7138f44a9506614831edcb35e8dddc1399d047'
    print(json.dumps(dict(schema='p05-six-carrier-quotient-spin4-character-v1',image_quotient_sha256=h,
      saved_gram_sha256=digest,compact_generators_on_actual_tuple_kernel=6,
      W_dimension=278,W_spin4_character=serial(W),old_even_character=serial(be),
      full_fixed_odd_character=serial(fo),both_doubled_impossible_dimension_multiple_of_8=75,
      all_character_options=cs,saved_G_compact_invariance_failure=Gcheck,
      scope='pure-time Spin(4) character test; X complement unspecified, no Gram refit or tilt'),indent=2))


if __name__=='__main__':main()
