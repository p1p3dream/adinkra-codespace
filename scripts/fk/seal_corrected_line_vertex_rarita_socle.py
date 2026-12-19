#!/usr/bin/env python3
"""Kill the first-momentum Rarita readout using the coupled vertex equations."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from check_descendant_vertex_symbol_remainders import targets
from solve_descendant_global_origin import Global,sha
from solve_descendant_prolongations import Q,axpy,echelon,minor
from verify_primitive_curvature_local_resolution import clifford


def constraints(g,X,tau):
    n=X.shape[1]
    def arr():
        return np.zeros(n,dtype=np.int64)
    e=defaultdict(arr)
    for i in range(11):
        for r,m in enumerate(g.rr):
            s=g.r_spin(tau,i,r)
            z={(m,s):1}
            t=clifford(g.g,z,False)
            cc=clifford(g.g,clifford(g.g,t,False),True)
            axpy(cc,t,-2)
            for (v,a),coeff in cc.items():
                e[i,v,a]+=coeff*X[55*i+r]
    b,c=defaultdict(arr),defaultdict(arr)
    for j,m in enumerate(g.gg):
        for i in range(11):
            bit=1<<i
            a=tau^g.bs[i]^g.flips[m]
            v=arr()
            for r,s,k in g.m[j][a]:
                assert s==g.r_spin(tau,i,r)
                v+=k*X[55*i+r]
            sign=(-1)**((m&(bit-1)).bit_count())
            if m&bit:
                c[m^bit,a]+=sign*(-1 if i==0 else 1)*v
            else:
                b[m|bit,a]+=sign*v
    return e,b,c


def transport(g,X,axes):
    out={0:X}
    for a in axes:
        flip=g.gx[a]^g.gx[10]
        pair=(1<<a)|(1<<10)
        for tau,z in list(out.items()):
            t=tau^flip
            assert t not in out
            signs=[]
            for i in range(11):
                for r,m in enumerate(g.rr):
                    s=g.r_spin(tau,i,r)
                    u,p=g.g[10][s]
                    v,q=g.g[a][u]
                    assert v==g.r_spin(t,i,r)
                    signs.append(p*q*(-1)**((pair&((1<<i)^m)).bit_count()))
            out[t]=z*np.asarray(signs,dtype=np.int64)[:,None]
    assert len(out)==32
    return out


def verify(fixture,remainder,prior):
    g=Global(json.loads(fixture.read_text()))
    r=json.loads(remainder.read_text())
    p=json.loads(prior.read_text())
    assert r['fixture_sha256']==sha(fixture)
    assert (r['degree'],r['readout'],r['kernel_dimension'],r['target_rank_on_remainder'])==(3,'uncurled-metric',10,10)
    assert p['scopes_kept_separate']
    assert p['input_sha256']['uncurled-metric-d3.json']==sha(remainder)
    n=np.asarray(r['kernel_vectors'],dtype=np.int64)
    Y=targets(g,3,'uncurled-metric')
    assert sha256(Y.astype('<i4').tobytes()).hexdigest()==r['integer_target_matrix_sha256']
    assert (Y.shape,n.shape)==((605,3146),(10,3146))
    assert int(np.max(np.abs(Y)))*int(np.max(np.abs(n)))*Y.shape[1]<2**63
    X=Y.astype(np.int64)@n.T
    cov=g.covariance()
    sectors=transport(g,X,cov['spin_rotation_axes'])
    def check_vector(v):
        return {j:Q(int(x)) for j,x in enumerate(v) if x}
    out=[]
    for tau,x in sorted(sectors.items()):
        assert len(echelon(check_vector(v) for v in x))==10
        e,b,c=constraints(g,x,tau)
        assert not any(np.any(v) for v in b.values())
        def witness(D):
            keys=sorted(D)
            rows=[check_vector(D[k]) for k in keys]
            assert len(echelon(rows))==10
            M=minor(rows,list(range(10)))
            M['row_labels']=[keys[i] for i in M['rows']]
            return M
        out.append(dict(sector=tau,rarita_Euler_minor=witness(e),
                        differentiated_Maxwell_minor=witness(c),differentiated_Bianchi_rows=len(b)))
    return dict(schema='11d-corrected-line-vertex-first-momentum-rarita-socle-v1',
                input_sha256=dict(fixture=sha(fixture),uncurled_metric_degree3=sha(remainder),previous_bound=sha(prior)),
                covariance=cov,sector_count=len(out),initial_rank_of_first_momentum_rarita_readout_per_sector=10,
                final_rank_of_first_momentum_rarita_readout_per_sector=0,
                first_momentum_rarita_obstruction_dimension_killed=320,
                independent_Euler_and_differentiated_Maxwell_each_close=True,
                sector_minors=out,
                scope='Canonically gradient-compensated corrected line on arbitrary central modules. p R_psi=0, not R_psi=0.')


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for key in ('fixture','remainder','prior','out'):a.add_argument(key,type=Path)
    z=a.parse_args()
    z.out.write_text(json.dumps(verify(z.fixture,z.remainder,z.prior),indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
