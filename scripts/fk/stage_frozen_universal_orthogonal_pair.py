#!/usr/bin/env python3
"""Inventory the local stabilizer comparison for the nonflat quadratic lift test."""

from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement, product
import json
from pathlib import Path

import numpy as np

from count_frozen_Maxwell_top_packet import SPIN, VECTOR, ZERO, plus, tensor
from count_frozen_physical_anchor_packets import dominant, halfcounts, minus
from stage_frozen_Maxwell_top_intertwiners import action_basis, gamma_matrices


PIN = "b1b53c1ab950d27310e4d30335738068e1d607cfd3db504abbfdd4fbc73033bf"
GAMMA_PIN = "869254be42a5e544b92fe042743c3f14e38bdad7ca8be4d563e0b20e40037928"
WALL_PIN = "d2d14c78b7963081d44d0ed5ac9777c174739f44f21e0ee9d589be2633ecb678"


def operators(fixture, mode="orthogonal", normal_vectors=(3,)):
    sw,vw,hw,_,spin,V,H = action_basis(fixture)
    eta=np.array([-1]+[1]*10)
    gram=(V.T*eta)@V
    assert gram[1,1]==gram[3,3]==gram[1,3]==0 and gram[1,2]==gram[3,4]==2
    G=gamma_matrices(fixture)*eta[:,None,None]
    iso=np.einsum("ab,aij->bij",V,G)
    sd=spin.conj().T/np.sum(np.abs(spin)**2,axis=0).round()[:,None]
    Vd=V.conj().T/np.sum(np.abs(V)**2,axis=0).round()[:,None]
    vr = lambda i, b: 2*i+1+(b<0)
    positive=[(vr(i,1),vr(k,b)) for i in (0,1) for k in range(2,5) for b in (1,-1)]
    positive += [(1,0),(3,0),(1,3)]
    positive += [(vr(i,1),vr(i+1,-1)) for i in (2,3)] + [(9,0)]
    if mode=="opposite":
        assert normal_vectors and len(set(normal_vectors))==len(normal_vectors)
        assert all(3<=b<=10 and gram[b,b]==0 for b in normal_vectors)
        positive=[(vr(i,1),vr(i+1,-1)) for i in (1,2,3)]+[(9,0)]
        positive.extend((1,b) for b in normal_vectors)
    else:
        assert mode=="orthogonal" and normal_vectors==(3,)
    roots=[]
    for a,b in positive:
        M=iso[a]@iso[b]
        comm=M@G-G@M
        L=np.einsum("aij,bji->ab",G,comm)*eta[:,None]/32
        assert np.array_equal(np.einsum("ab,aij->bij",L,G),comm)
        if mode=="opposite" and a!=1:
            assert not (L@V[:,[1,2]]).any()
        elif mode=="opposite":
            assert not (L@V[:,[1,b]]).any()
            moved=Vd@L@V[:,2]
            assert np.flatnonzero(moved).tolist()==[b] and moved[b]!=0
        else:
            assert not (L@V[:,[1,3]]).any()
        delta=plus(vw[a],vw[b]); S=sd@M@spin; Z=Vd@L@V
        h1=np.einsum("ab,bjcn->ajcn",L,H)+np.einsum("ij,ajcn->aicn",M,H)
        B=np.einsum("ba,ij,ajcn->bicn",Vd[1:,1:],sd,h1[1:]).reshape(320,320)
        blocks=[]
        for mat,weights in ((S,sw),(Z,vw),(B,hw)):
            scaled=2*mat
            assert not scaled.imag.any() and np.array_equal(scaled.real,scaled.real.round())
            scaled=scaled.real.astype(np.int64)
            rr,cc=np.nonzero(scaled)
            assert len(rr) and all(weights[i]==plus(weights[j],delta) for i,j in zip(rr,cc,strict=True))
            blocks.append(scaled)
        roots.append((delta,*blocks))
    assert len(roots)==len({r[0] for r in roots})==(18 if mode=="orthogonal" else 4+len(normal_vectors))
    return (sw,vw,hw,gram,roots)


def fibre_characters():
    W9 = tuple(w for w in VECTOR if not w[0])
    Splus=Counter((0,*w[1:]) for w in SPIN if w[0]==1)
    spinor=tensor(Counter(W9),Splus)-Splus
    metric=Counter(plus(x,y) for x,y in combinations_with_replacement(W9,2))-Counter({ZERO:1})
    assert sum(spinor.values())==128 and sum(metric.values())==44
    return {"Rarita":spinor,"Einstein":metric}


def inventory(cases, roots):
    counts=halfcounts()
    H=tensor(Counter(VECTOR),Counter(SPIN))-Counter(SPIN)
    fibre=fibre_characters()

    @lru_cache(None)
    def ext(r,w):
        if w[0]>r or any((r-x)%2 for x in w):
            return 0
        a=(r-w[0])//2; b=r-a
        u,v=counts[0][a],counts[1][b]
        if len(u)>len(v):
            u,v=v,u
        return sum(n*v.get(minus(w,x),0) for x,n in u.items())

    all_rows=[]
    for name,d in (("Einstein",4),("Rarita",3)):
        low,high=(cases[name,j]["H"]["matter"]["bands"] for j in (2,3))
        old={b["PBW_degree"]:b["covariant_inputs"] for b in low}
        V=tensor(H,fibre[name])
        rows=[]
        for b in high:
            r,ell=b["PBW_degree"],b["coefficient_degree"]
            new=b["covariant_inputs"]-old.get(r,0)
            if not new:
                continue
            weight=(2*ell+d,6,0,0,0)
            ch=lambda w:sum(n*ext(min(r,32-r),dominant(minus(w,v))) for v,n in V.items())
            n=ch(weight)
            rows.append({"PBW_degree":r,"coefficient_degree":ell,"new_covariants":new,
                         "doubled_input_weight_without_common_p_line":weight,
                         "Cartan_input_dimension_before_stabilizer":n,
                         "Cartan_rows_by_root":[ch(plus(weight,z[0])) for z in roots]})
            assert n>=new
        assert sum(b["new_covariants"] for b in rows)==(42 if name=="Einstein" else 89)
        all_rows.append({"sector":name,"bands":rows})
    return all_rows


def certify(covariant_path,clifford_path,wall_path):
    def pinned(p,d):
        b=p.read_bytes(); assert sha256(b).hexdigest()==d, str(p)
        return json.loads(b)
    fields=pinned(covariant_path,PIN)
    f=pinned(clifford_path,GAMMA_PIN)
    wall=pinned(wall_path,WALL_PIN)["H1_of_quadric_bundles_in_ordinary_twists"]
    _,_,_,_,roots=operators(f)
    dual={s:{int(k)-d:v for k,v in wall[s].items()} for s,d in (("Rarita",3),("Einstein",4))}
    assert dual=={"Rarita":{-2:32},"Einstein":{-3:11,-2:55}}
    cases={(z["sector"],z["multiplier_momentum_degree"]):z["packets"] for z in fields["cases"]}
    rows=inventory(cases,roots)
    return {"schema":"11d-frozen-universal-orthogonal-pair-residual-inventory-v1",
            "input_sha256":{"covariants":PIN,"clifford":GAMMA_PIN,"Bott_walls":WALL_PIN},
            "ordered_isotropic_pair":["e1-i*e2","e3-i*e4"],"orbit_dimension":19,
            "dependent_locus_codimension_after_removing_apices":8,
            "dual_H2_by_momentum_degree":dual,"H1_divisor_extension_error_in_nonnegative_degree":False,
            "stabilizer_root_weights_doubled":[z[0] for z in roots],"root_action_slots":rows,
            "literal_residual_rank_computed":False,"independent_frozen_K_claim":False}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for name in ("covariants","clifford","walls","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    z=certify(a.covariants,a.clifford,a.walls)
    with a.output.open("x") as dst:
        json.dump(z,dst,sort_keys=True,indent=2)
        dst.write("\n")
