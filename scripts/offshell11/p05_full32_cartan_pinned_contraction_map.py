#!/usr/bin/env python3
"""Literal cubic ideal <-> gamma-traceless two-form spinor, no theta expansion."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from time import monotonic
import json
import resource
import struct

import numpy as np
import build_quartic_pure_spinor_raw_n8_m3_gamma_rank as gram


def put(z,k,c):
    x=z.get(k,0)+c
    if x:
        z[k]=x
    else:
        z.pop(k,None)


def accum(z,c,d):
    for k,v in d.items():
        put(z,k,c*v)


def packed(d):
    return [(k,str(c)) for k,c in sorted(d.items())]


def hash_obj(x):
    return sha256(json.dumps(x,separators=(',',':')).encode()).hexdigest()


class Echelon:
    def __init__(self):
        self.rows={}
        self.touches=0
        self.peak_column=0

    def insert(self,col,tag):
        u={k:F(x) for k,x in col.items()}
        h={tag:F(1)}
        while u:
            i=min(u)
            a=u[i]
            if i not in self.rows:
                self.rows[i]=({k:v/a for k,v in u.items()},
                              {k:v/a for k,v in h.items()})
                self.peak_column=max(self.peak_column,len(u)+len(h))
                return
            v,r=self.rows[i]
            self.touches+=len(v)+len(r)
            accum(u,-a,v)
            accum(h,-a,r)
        return h

    def read(self,col):
        u={k:F(x) for k,x in col.items()}
        h={}
        while u:
            i=min(u)
            a=u[i]
            if i not in self.rows:
                raise ValueError(('outside vector-plus-bivector cubic ideal',i))
            v,r=self.rows[i]
            accum(u,-a,v)
            accum(h,a,r)
        return h


class Coefficients:
    # Exterior input indices are vectors, spin labels are lambda linear forms.
    def __init__(self):
        self.tbl=gram.load_gamma()
        raw=gram.GAMMA.read_bytes()
        g=(2*np.asarray(struct.unpack_from('<11264h',raw,72),
                        dtype=np.int64)).reshape(11,32,32)
        self.m=[4]+[2]*10
        self.dual=[[(int(t),int(g[a,j,t])) for t in np.flatnonzero(g[a,j])]
                   for a in range(11) for j in range(32)]
        # Reconstruct C gamma and C gamma[a,b] in the same archived normalization.
        C=np.zeros((32,32),dtype=np.int64)
        for i,c in enumerate(gram.C):
            C[i,31-i]=c
        assert np.array_equal(C.T,-C) and np.array_equal(C@C,-np.eye(32,dtype=np.int64))
        self.pairs=list(combinations(range(11),2))
        I=np.eye(32,dtype=np.int64)
        for a in range(11):
            for b in range(11):
                rhs=2*self.m[a]*I if gram.ETA[a]==b else 0*I
                assert np.array_equal(g[a]@g[b]+g[b]@g[a],rhs)
                assert np.array_equal(g[a].T@C,-C@g[a])
        K=np.zeros((32,32),dtype=np.int64)
        Ell=K.copy()
        for j in range(16):
            K[j,16+j]=2
            Ell[16+j,j]=1
        assert np.array_equal(g[1],K) and np.array_equal(g[6],2*Ell)
        self.quad={}
        for w in [(a,) for a in range(11)]+self.pairs:
            mat=C@g[w[0]] if len(w)==1 else C@(g[w[0]]@g[w[1]]-g[w[1]]@g[w[0]])//2
            assert np.array_equal(mat,mat.T)
            assert all(int(mat[i,j])==self.tbl.get((i,j,len(w)),{}).get(w,0)
                       for i in range(32) for j in range(32))
            self.quad[w]={(i,j):int(mat[i,j])*(1+(i!=j))
                          for i in range(32) for j in range(i,32) if mat[i,j]}
        self.ech=Echelon()
        self.columns={}
        self.dependencies={}
        for w,q in self.quad.items():
            for s in range(32):
                p={tuple(sorted((*a,s))):c for a,c in q.items()}
                tag=(*w,s)
                self.columns[tag]=p
                r=self.ech.insert(p,tag)
                if r is not None:
                    self.dependencies[tag]=r
        assert len(self.ech.rows)==1760 and len(self.dependencies)==352
        assert all(len(k)==3 for k in self.dependencies)

    def gamma(self,a,j):
        return self.dual[32*a+j]

    def trace(self,x):
        y={}
        for (a,b,j),c in x.items():
            for i,d in self.gamma(a,j):
                put(y,(b,i),c*d)
            for i,d in self.gamma(b,j):
                put(y,(a,i),-c*d)
        return y

    def spin_trace(self,x):
        y={}
        for (a,j),c in x.items():
            for i,d in self.gamma(a,j):
                put(y,i,c*d)
        return y

    def inv_trace(self,x):
        # c( sum_a e^a wedge x tensor gamma_a ) = 9*x + gamma^#*slash(x).
        # gamma^# is gamma_wedge in degree zero (normalization spin trace=11).
        s=self.spin_trace(x)
        w={k:c/9 for k,c in x.items()}
        for a in range(11):
            for j,c in s.items():
                for i,d in self.gamma(gram.ETA[a],j):
                    put(w,(a,i),-c*d/F(180*self.m[a]))
        y={}
        for (b,j),c in w.items():
            for a in range(11):
                if a==b:
                    continue
                for i,d in self.gamma(gram.ETA[a],j):
                    put(y,(min(a,b),max(a,b),i),
                        c*d*(1 if a<b else -1)/self.m[a])
        assert self.trace(y)==x
        return y

    def project(self,x):
        y=x.copy()
        accum(y,-1,self.inv_trace(self.trace(x)))
        assert not self.trace(y)
        return y

    def polynomial(self,x):
        y={}
        for k,c in x.items():
            accum(y,c,self.columns[k])
        return y

    def from_polynomial(self,x):
        y=self.ech.read(x)
        return self.project({k:v for k,v in y.items() if len(k)==3})

    def contract(self,t,a,scale=1):
        # g(p,e_i) is nonzero only at ETA[a] for a single named vector.
        j=gram.ETA[a]
        s=scale*self.m[a]
        out={}
        for (b,c,h),v in t.items():
            if b==j:
                put(out,(c,h),s*v)
            if c==j:
                put(out,(b,h),-s*v)
        assert not self.spin_trace(out)
        assert not any(b==j for b,h in out)
        return out


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    ts=monotonic()
    f=Coefficients()
    rank_vec=sum(all(len(k)==2 for k in h) for v,h in f.ech.rows.values())
    assert rank_vec==352
    # All 352 exact cubic syzygies project to zero in the gamma-traceless model.
    for dep in f.dependencies.values():
        assert not f.polynomial(dep)
        assert not f.project({k:v for k,v in dep.items() if len(k)==3})
    nn={}
    coeff_minors={}
    for a0,s in [(1,F(1)),(6,F(1,2))]:
        p=Echelon()
        nn[a0]=0
        for ab in f.pairs:
            for j in range(32):
                h=(*ab,j)
                projected=f.project({h:F(1)})
                v=f.contract(projected,a0,s)
                nn[a0]+=len(v)
                p.insert(v,h)
        assert len(p.rows)==288
        coeff_minors[a0]=hash_obj([(k,packed(col)) for k,(col,_) in sorted(p.rows.items())])
    # Check that trace projection changes polynomials only within vector-quadratic relations.
    relation_nnz=0
    for ab in f.pairs:
        for j in range(32):
            h=(*ab,j)
            x=f.polynomial(f.inv_trace(f.trace({h:F(1)})))
            y=f.ech.read(x)
            assert all(len(z)==2 for z in y)
            relation_nnz+=len(y)
    a.out.write_text(json.dumps(dict(schema='p05-cartan-pinned-literal-coefficient-contraction-v1',
        gamma_sha256=gram.GAMMA_SHA,domain_cubic_monomials=5984,
        vector_columns=352,bivector_columns=1760,total_coefficient_rank=len(f.ech.rows),
        vector_column_rank=rank_vec,ideal_cubic_rank=1408,checked_exact_dependencies=len(f.dependencies),
        gamma_projection_correction_vector_syzygy_coordinates=relation_nnz,
        opposite_slash_word_factors=[[1,"1"],[6,"1/2"]],
        ambient_clifford_gram_pairs=[[a,b,f.m[a]] for a,b in enumerate(gram.ETA)],
        checked_exact_pinned_null_coefficient_contraction_ranks=[288,288],
        contraction_nonzero_entries_on_projected_redundant_columns=nn,
        contraction_echelon_hashes=coeff_minors,
        literal_polynomial_column_hash=hash_obj([(k,packed(v)) for k,v in f.columns.items()]),
        cubic_elimination_touches=f.ech.touches, cubic_peak_column=f.ech.peak_column,
        elapsed_seconds=monotonic()-ts,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        no_theta_expansion=True, no_wave_membership_result=True),sort_keys=True,indent=2)+'\n')


if __name__=='__main__':
    main()
