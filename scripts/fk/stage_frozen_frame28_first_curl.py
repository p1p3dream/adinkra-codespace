#!/usr/bin/env python3
"""First literal curvature band of the high-frame route on square-zero momentum."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import lcm
from pathlib import Path
import struct

from seal_corrected_77_vertex_parity import add, t_gamma, w_metric
from solve_descendant_reduced_null_module import psi_embedding

N,S=11,32
ETA=[-1]+[1]*10
PAIR={sum(1<<i for i in v):j for j,v in enumerate(combinations(range(N),2))}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def combined(*terms):
    out={}
    for tab,scale in terms:
        for k,v in tab.items():
            add(out,k,scale*v)
    return out


def wedge(axes, tensor):
    out={}
    for (mask,s), z in tensor.items():
        for axis in axes:
            b=1<<axis
            if not mask&b:
                add(out,(mask|b,s),z*(-1)**((mask&(b-1)).bit_count()))
    return out


def cliff_wedge(gamma,tensor):
    out={}
    for (mask,s), z in tensor.items():
        for a in range(N):
            b=1<<a
            if not mask&b:
                j, coeff=gamma[a][s]
                add(out,(mask|b,j),z*coeff*ETA[a]*(-1)**((mask&(b-1)).bit_count()))
    return out


def rarita(gamma,u):
    x=t_gamma(gamma,u)
    return combined((w_metric(gamma,t_gamma(gamma,x)),1),(x,-2))


def tracefree_basis(g):
    target=[]
    for a in range(1,N):
        for s in range(S):
            j,c=g[a][s]
            k,d=g[0][j]
            col={(1<<a,s):1,(1,k):c*d}
            assert not t_gamma(g,col)
            target.append(col)
    return target


def vector_rows(tensor):
    return {S*(mask.bit_length()-1)+s:v for (mask,s),v in tensor.items()}


def curl_rows(tensor):
    return {S*PAIR[mask]+s:v for (mask,s),v in tensor.items()}


def pack(path,blocks):
    # Each block is the transpose of a literal map: rows are source vectors.
    ranges=[]
    buf=bytearray()
    for cols,n in blocks:
        ranges.append((len(buf)//4,len(cols),n))
        for col in cols:
            buf.extend(struct.pack("<"+"i"*n,*(col.get(i,0) for i in range(n))))
    path.write_bytes(b"FKPRMR01"+struct.pack("<II",len(blocks),len(buf)//4)
                     +b"".join(struct.pack("<III",*r) for r in ranges)+buf)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    r,o=a.root,a.out
    o.mkdir(parents=True,exist_ok=True)
    d=r/"physical-fk-unchanged-descendant-prolongation-20261119"
    c=r/"physical-fk-pure-primitive-source-20261119"
    paths=dict(clifford=c/"null-clifford-section-complete-fixture.json",
               candidate=r/"physical-fk-frame28-leading-rarita-gate-20261120/complete/sealed.json",
               null_fixture=d/"prolongation-null-fixture.json",
               null_exact=d/"null-rational-maps-and-minors.json",
               null_seed=d/"reduced-null-minimal-module.json")
    h={k:digest(v) for k,v in paths.items()}
    data={k:json.loads(v.read_bytes()) for k,v in paths.items()}
    assert data["null_seed"]["input_sha256"] == {
        paths[k].name:h[k] for k in ("clifford","null_fixture","null_exact")}
    assert data["candidate"]["exact_full_gamma_tracefree_image_rank"] == 320
    assert data["candidate"]["frame30_h31_tracefree_metric_rank"] == 2080
    g=data["clifford"]["gamma_columns"]
    n=(0,1)
    assert data["clifford"]["reference_momentum"] == [int(i in n) for i in range(N)]
    basis=tracefree_basis(g)
    mono=[]; en=[]; cn=[]; enon=[]
    for v in basis:
        mono.append({k+352*a:w for a in range(N)
                     for k,w in vector_rows(rarita(g,wedge((a,),v))).items()})
        rv=wedge(n,v)
        en.append(vector_rows(rarita(g,rv)))
        cn.append(curl_rows(rv))
        enon.append(vector_rows(rarita(g,wedge((0,),v))))
    _,embed=psi_embedding(data["null_fixture"],data["null_exact"])
    physical=[]
    derivative_checks=0
    gauge_tail_checks=0
    for j in range(128):
        # Radiation representative, with axis 0 zero. No momentum divisor.
        v={(1<<(i//S+1),i%S): col[j] for i,col in enumerate(embed) if j in col}
        assert v and all(not (mask&0b11) for mask,_ in v)
        assert not t_gamma(g,v)
        unit=lcm(*(x.denominator for x in v.values()))
        v={k:int(x*unit) for k,x in v.items()}
        rv=wedge(n,v)
        assert rv and not rarita(g,rv)
        physical.append(curl_rows(rv))
        # X is -4 times the actual transported derivative of the pure Rarita A_3.
        # Verify the three-form split normalization, its actual n-wedge, and the
        # unchanged curl descendant, coefficientwise rather than by rank alone.
        x=cliff_wedge(g,cliff_wedge(g,v))
        assert t_gamma(g,t_gamma(g,x)) == {k:144*c for k,c in v.items()}
        nx=wedge(n,x)
        assert nx==cliff_wedge(g,cliff_wedge(g,rv))
        # Changing the p-directed potential representative cannot affect this curl.
        assert not wedge(n,nx)
        derivative_checks+=330*S
        gauge_tail_checks+=330*S
    path=o/"first-curvature-rank.bin"
    pack(path,[(en,352),(cn,1760),(physical,1760),(mono,352*N),(enon,352)])
    receipt=dict(schema="11d-frozen-high-frame-first-momentum-curl-v1",
        input_sha256=h,matrix_sha256=digest(path),
        rank_job_order=["null_Euler_on_320","null_curl_on_320",
                        "literal_physical_null_curvatures","independent_momenta_Euler",
                        "nonnull_line_Euler_on_320"],
        expected_ranks=[176,304,128,320,320],
        derivative_identity_cells=derivative_checks,
        closed_g4_derivative_cells=gauge_tail_checks,
        literal_physical_null_basis_count=len(physical),
        source_readout="Pure W^2 320 summand of the literal metric-zero H28 image by Lorentz equivariance.",
        scope="First-order curls on fixed null, nonnull and independent square-zero momentum. Not the full literal first-order uncurled source correction.")
    (o/"stage.json").write_text(json.dumps(receipt,sort_keys=True,indent=2)+"\n")
    print("Staged literal H28 first-momentum curl, descendant, and Euler checks.")


if __name__=="__main__":
    main()
