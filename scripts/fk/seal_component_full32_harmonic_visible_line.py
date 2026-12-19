#!/usr/bin/env python3
"""Small harmonic directional controls and the unequal-multiplicity pairing gate."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations_with_replacement, product
import json
from pathlib import Path

from sympy import I, Matrix, QQ, zeros
from sympy.polys.matrices import DomainMatrix

from seal_component_euler_action_signature import sha


def small_harmonic():
    n=4
    N=1<<n
    coeff=QQ.algebraic_field(I)

    def monomials(degree):
        return list(combinations_with_replacement(range(n),degree))

    def lap(degree):
        bas=monomials(degree)
        out={v:i for i,v in enumerate(monomials(degree-2))}
        mat=zeros(len(out),len(bas))
        for k,t in enumerate(bas):
            for i in range(n):
                count=t.count(i)
                if count>=2:
                    j=t.index(i)
                    mat[out[t[:j]+t[j+2:]],k]+=count*(count-1)
        return mat

    def wedge(w,i,right=False):
        if w&(1<<i):
            return None,0
        count=(w>>i).bit_count() if right else (w&((1<<i)-1)).bit_count()
        return w|(1<<i),1-2*(count%2)

    def rank(dok,shape):
        return DomainMatrix.from_dok({k:coeff.convert(v) for k,v in dok.items() if v},
                                     shape,coeff).rank()

    answers=[]
    for r in (2,3):
        hr=lap(r).nullspace()
        hm=lap(r-1).nullspace() if r>2 else list(Matrix.eye(n).columnspace())
        H=Matrix.hstack(*hm)
        piv=H.T.rref()[1]
        inverse=H.extract(piv,range(H.cols)).inv()
        a,b=monomials(r),monomials(r-1)
        bi={t:i for i,t in enumerate(b)}
        deriv=[]
        for i in range(n):
            D=zeros(len(b),len(a))
            for j,t in enumerate(a):
                if i in t:
                    k=t.index(i)
                    D[bi[t[:k]+t[k+1:]],j]=t.count(i)
            Y=D*Matrix.hstack(*hr)
            M=inverse*Y.extract(piv,range(Y.cols))
            assert H*M==Y
            deriv.append(M)
        dom,tar=len(hr),len(hm)
        d={}
        for w in range(N):
            for i,D in enumerate(deriv):
                v,s=wedge(w,i,True)
                if s:
                    for a0 in range(tar):
                        for b0 in range(dom):
                            if D[a0,b0]:
                                d[(v*tar+a0,w*dom+b0)]=s*D[a0,b0]
        qd=defaultdict(int)
        for (rid,cid),z in d.items():
            w,label=divmod(rid,tar)
            for i,value in ((0,1),(1,I)):  # y=(1,i,0,0)
                v,s=wedge(w,i)
                if s:
                    qd[(v*tar+label,cid)]+=value*s*z
        d_rank=rank(d,(N*tar,N*dom))
        q_rank=rank(qd,(N*tar,N*dom))
        top_cycle=dom-rank({k:v for k,v in qd.items() if k[1]<dom},(N*tar,dom))
        assert d_rank-2*q_rank==2 and top_cycle==1
        answers.append({"harmonic_degree":r,"harmonic_top_dimension":dom,
                        "actual_null_syzygy_dimension":d_rank,
                        "isotropic_direction_homology":2,"top_image_dimension":top_cycle})
    return answers


def seal(harmonic,twisted,graded,old):
    a,b,c,d=(json.loads(p.read_bytes()) for p in (harmonic,twisted,graded,old))
    # From torsion lengths and opposite free degree: visible side must
    # have exactly one more harmonic directional summand than the other.
    rows=[]
    for u,v in product((0,1),repeat=2):
        if 1-2*u==-(1-2*v):
            rows.append({"visible_plus_minus":[u,v],"required_m_plus_minus_m_minus":u-v})
    assert len(rows)==2
    assert d["opposite_quotient_transport_still_fails"]
    return {
        "schema":"11d-harmonic-visible-line-unequal-multiplicity-Ward-gate-v1",
        "source_sha256":{k:sha(p) for k,p in (("harmonic",harmonic),("twisted",twisted),
                        ("graded_replacement",graded),("one_sided_old_readout",old))},
        "unequal_multiplicity_possibilities":rows,
        "quadric_projective_ambient_and_dimension":[15,14],
        "visible_line_requires_a_nonzero_Z1_weighted_constant_component":True,
        "directional_degree_match_visible_equals_one_trivial_plus_dual_transform_of_invisible":True,
        "small_actual_isotropic_top_controls":small_harmonic(),
        "scope":"direct sums of actual harmonic syzygies, Ward duals, and free summands with finite compact twists; necessary conditions even with unequal opposite lists, not a new Lorentz lift"
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for field in ("harmonic","twisted","graded","old","output"):
        p.add_argument(field,type=Path)
    a=p.parse_args()
    z=seal(a.harmonic,a.twisted,a.graded,a.old)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
