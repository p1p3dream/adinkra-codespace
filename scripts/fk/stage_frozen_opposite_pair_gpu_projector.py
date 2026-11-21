#!/usr/bin/env python3
"""Stage batched CUDA Spin(9) projection of actual complementary-pair source coordinates."""

from argparse import ArgumentParser
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from frozen_spin9_extremal import POS
from stage_frozen_Maxwell_B5_endpoint import fmod, root_matrices
from stage_frozen_Maxwell_top_intertwiners import plus
from stage_frozen_opposite_pair_highest import HIGHEST
from stage_frozen_spin9_cuda_plan import write_plan
from stage_frozen_universal_orthogonal_pair import GAMMA_PIN
from stage_frozen_universal_pair_einstein import half_masks, minus, root_column


class Source:
    p=257

    def __init__(self,raw,grade,carrier):
        self.grade=grade
        self.carrier=carrier
        self.boost=(29 if carrier=="H" else 30)-grade
        (sw,_,hw,*_),roots=root_matrices(raw)
        from stage_frozen_Maxwell_B5_endpoint import POS as B5_POS
        self.mask=half_masks(sw)
        self.hw=hw if carrier=="H" else ((0,)*5,)
        self.roots=[]
        for alpha in POS:
            result=[]
            for S,_,H in roots[B5_POS.index((0,*alpha))]:
                def mod(T):
                    return tuple({i:fmod(v,self.p) for i,v in col.items()} for col in T)
                result.append((mod(S),mod(H) if carrier=="H" else ({},),({},)))
            self.roots.append(result)

    @lru_cache(None)
    def coords(self,w):
        point=(self.boost,*w)
        return sorted((m,h) for h,v in enumerate(self.hw) for m in self.mask(self.grade,minus(point,v)))

    @lru_cache(None)
    def lookup(self,w):
        return {v:k for k,v in enumerate(self.coords(w))}

    def transition(self,w,j,direction):
        alpha=POS[j]
        if direction:
            alpha=tuple(-a for a in alpha)
        q=plus(w,alpha)
        src=self.coords(w)
        dst=self.lookup(q)
        n,m=len(src),len(dst)
        if not n or not m:
            return q,n,m,None
        ops=self.roots[j][direction]
        A=[]
        for k,(u,h) in enumerate(src):
            A.extend((dst[v,a],k,c%self.p) for (v,a,b),c in root_column(u,h,0,*ops))
        if not A:
            return q,n,m,None
        x=np.array(A,dtype=np.uint32)
        x=x[np.argsort(x[:,0],kind="stable")]
        cut=np.r_[0,np.flatnonzero(np.diff(x[:,0]))+1,len(x)]
        rows,cols,vals=x[cut[:-1],0],x[:,1],x[:,2]
        return q,n,m,(cols,rows,vals,cut)


def stage(fixture, source, grade, oversample, out):
    cl=fixture.read_bytes()
    assert sha256(cl).hexdigest() == GAMMA_PIN
    raw=(source/"manifest.json").read_bytes()
    data=json.loads(raw)
    assert data["schema"]=="11d-frozen-opposite-pair-highest-coefficient-source-v1"
    h=data["bands"][str(grade)]
    if "fields" in h:
        assert h["fields"]["257"]["exact_rank_from_characteristic_zero_ceiling"]
    sector,kind=data["sector"],data["carrier"]
    Q=Source(json.loads(cl),grade,kind)
    mu=HIGHEST[sector]
    src=Q.coords(mu)
    label=(source/f"g{grade}.labels.json").read_bytes()
    assert src==[tuple(x) for x in json.loads(label)["word_frame_addresses"]]
    H=h["ungated_dimension"]
    m=len(src)
    n=min(m,H+oversample)
    # Batched deterministically seeded columns; nullity/multiplicity is an
    # independent ceiling, so the trial is accepted only on full coverage.
    rng=np.random.default_rng(198731+grade)
    A=rng.integers(0,257,(m,n),dtype=np.uint16)
    out.mkdir(exist_ok=False,parents=True)
    A.astype("<u2").tofile(out/"input.bin")
    graphs=write_plan(Q,mu,m,n,out/"plan.bin")
    info={"schema":"11d-frozen-opposite-pair-batched-gpu-projector-input-v1",
          "prime":257,"sector":sector,"grade":grade,"carrier":kind,"rows":m,"columns":n,
          "graphs":graphs,"ungated_dimension":H,
          "polynomial_dimension":h["polynomial_dimension"],
          "source_stage_sha256":sha256(raw).hexdigest(),"source_labels_sha256":sha256(label).hexdigest(),
          "inputs":{k:sha256((out/k).read_bytes()).hexdigest() for k in ("input.bin","plan.bin")}}
    (out/"plan.json").write_text(json.dumps(info,indent=2,sort_keys=True)+"\n")
    print(info,flush=True)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("clifford","source","out"):
        p.add_argument(k,type=Path)
    p.add_argument("--grade",type=int,required=True)
    p.add_argument("--oversample",type=int,default=12)
    a=p.parse_args()
    assert a.oversample>=0
    stage(a.clifford,a.source,a.grade,a.oversample,a.out)
