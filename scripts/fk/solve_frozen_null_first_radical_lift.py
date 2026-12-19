#!/usr/bin/env python3
"""Lift the strict null gauge shifts through the first exterior radical band."""

import argparse
from functools import lru_cache
from itertools import combinations
import json
from math import lcm
from pathlib import Path

import numpy as np

from evaluate_frozen_null_next_frame_potentials import action, bases
from probe_frozen_null_next_frame_hook import load_rows
from solve_descendant_prolongations import Q, add
from verify_descendant_prolongation_certificate import sha
from verify_frozen_null_lowest_frame_hook import hook_rows, replay


P=65537
I=256
PARITY=np.array([(-1)**m.bit_count() for m in range(256)],dtype=np.int64)


def by_derivative(row,n):
    r=[{} for _ in range(32)]
    for j,x in row.items():
        if j//n<32:
            r[j//n][j%n]=Q(x)
    return r


def leftD(a,x):
    # a is a unit active generator after dividing raw D by sqrt(i).
    src,pr,pi=action((a,))
    pr=pr[None,src]
    pi=pi[None,src]
    r,i=x[:,src,0],x[:,src,1]
    y=np.empty_like(x)
    y[:,:,0]=r*pr-i*pi
    y[:,:,1]=r*pi+i*pr
    return y


def source_bank(basis):
    by_s,modes=bases(basis)
    total=len(modes)
    h=np.zeros((144,total,256,2),dtype=np.int64)
    for s,one in enumerate(by_s):
        m,j,x,y=one
        h[s,j,m,0]=x
        h[s,j,m,1]=y
    assert total==257
    return h


def clear(rows):
    scale=lcm(*(Q(v).denominator for row in rows for v in row.values()))
    return scale,[[(j,int(v*scale)) for j,v in row.items()] for row in rows]


class Problem:
    def __init__(self,root,h):
        files,labels,hooks,metric=load_rows(root,derivatives=32)
        geo=root/"physical-dual-typed-first-local-gauge-20261119"
        wr=geo/"null-lowest-frame-hook-20261119.json"
        receipt=json.loads(wr.read_bytes())
        assert receipt["input_sha256"]["hook_operands"]==sha(files["hooks"])
        self.witness=receipt["isolated_derivatives"]
        ordinals=receipt["lowest_frame_basis_ordinals"]
        low,_=hook_rows(files["hooks"],ordinals,derivatives=32)
        replay([dict((k,v) for k,v in row.items() if k<256) for row in low],
               self.witness,ordinals)
        assert 32*144 not in {j for row in hooks for j in row}
        low_metric=[{} for _ in range(66)]
        mfi=json.loads(files["metric"].read_bytes())
        for s,j in enumerate(ordinals):
            for d,k,(a,b,c,e) in mfi["typed_H_columns"][j]:
                assert not a
                add(low_metric[k],16*d+s,Q(c,e))
        self.low=[by_derivative(x,16) for x in low+low_metric]
        self.mid=[by_derivative(x,144) for x in hooks+metric]
        self.hook_count=len(hooks)
        self.source_h=h
        self.Hmax=int(np.abs(h).max())
        self.operand_files={**files,"lowest_frame_witness":wr}

        forcing={}
        for r in range(16):
            for s,w in enumerate(self.witness):
                row={}
                for i,c,d in w["rows"]:
                    for j,z in self.mid[i][16+r].items():
                        add(row,j,Q(c,d)*z)
                forcing[r,s]=row
        self.scale=lcm(*(z.denominator for row in forcing.values() for z in row.values()))
        assert self.scale>0
        self.solves={}
        for r in range(16):
            u=np.zeros((16,h.shape[1],256,2),dtype=np.int64)
            for s,w in enumerate(self.witness):
                raw=forcing[r,s]
                x=np.zeros(u.shape[1:],dtype=np.int64)
                bound=0
                for j,c in raw.items():
                    c=int(c*self.scale)
                    bound+=abs(c)*self.Hmax
                    assert bound<2**63
                    x+=c*h[j]
                # d_r = parity_Fock tensor exterior multiplication by eta_r.
                # d_a(U_r) + P_Fock B_r(H) = 0. d_a^2=1.
                u[s]=leftD(w["left_active_D"],-PARITY[None,:,None]*x)
            self.solves[r]=u
        self.Umax=max(int(np.abs(u).max()) for u in self.solves.values())
        self.reduce_cache_enabled=True

    @lru_cache(maxsize=24)
    def lowD(self,r,s,d):
        return leftD(d,self.solves[r][s])

    def pattern1(self,i,r):
        return (sum(len(d) for d in self.low[i][:16]), len(self.mid[i][16+r]))

    def coefficient1(self,i,r):
        scale,lows=clear(self.low[i][:16]+[self.mid[i][16+r]])
        y=np.zeros(self.source_h.shape[1:],dtype=np.int64)
        bound=0
        for d,row in enumerate(lows[:16]):
            for s,c in row:
                bound+=abs(c)*self.Umax
                assert bound<2**63
                y+=c*self.lowD(r,s,d)
        for j,c in lows[16]:
            c*=self.scale
            bound+=abs(c)*self.Hmax
            assert bound<2**63
            y+=c*PARITY[None,:,None]*self.source_h[j]
        return y

    def coefficient2(self,i,r,t):
        scale,rs=clear([self.low[i][16+r],self.low[i][16+t]])
        y=np.zeros(self.source_h.shape[1:],dtype=np.int64)
        bound=0
        for s,v in rs[0]:
            bound+=abs(v)*self.Umax
            assert bound<2**63
            y+=v*self.solves[t][s]
        for s,v in rs[1]:
            bound+=abs(v)*self.Umax
            assert bound<2**63
            y-=v*self.solves[r][s]
        return PARITY[None,:,None]*y


class Screen:
    def __init__(self,n):
        self.n=n
        self.piv={}
        self.witnesses=[]
        self.rows=0
    def add(self,y,identity):
        for m,coeff in enumerate(y.transpose(1,0,2)):
            if not coeff.any():
                continue
            x=(coeff[:,0]+I*coeff[:,1])%P
            self.rows+=1
            for j in range(self.n):
                c=int(x[j])
                if not c:continue
                if j in self.piv:
                    x[j:]=(x[j:]-c*self.piv[j])%P
                else:
                    self.piv[j]=(x[j:]*pow(c,-1,P))%P
                    self.witnesses.append((identity,m,j,c,coeff.tolist()))
                    break
            if len(self.piv)==self.n:
                return True
        return False


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("basis",type=Path)
    p.add_argument("basis_receipt",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--radicals",type=int,default=16)
    p.add_argument("--second-layer",action="store_true")
    a=p.parse_args()
    assert 0<a.radicals<=16
    assert json.loads(a.basis_receipt.read_bytes())["basis_sha256"]==sha(a.basis)
    basis=json.loads(a.basis.read_bytes())
    h=source_bank(basis)
    pb=Problem(a.results,h)
    print({"candidates":h.shape[1],"forced_degree1_correction_denominator":pb.scale,
           "forced_degree1_correction_max":pb.Umax},flush=True)
    screen=Screen(h.shape[1])
    visited=0
    last=0
    out={"schema":"11d-frozen-null-first-radical-lift-screen-v1",
         "input_sha256":{k:sha(v) for k,v in pb.operand_files.items()},
         "basis_sha256":sha(a.basis),
         "source_basis_dim":h.shape[1],"forced_correction_denominator":pb.scale,
         "forced_correction_max":pb.Umax,
         "modular_prime":P,"i":I,"status":"screening"}
    def receipt(status):
        out.update(status=status,checked_template_groups=visited,
                   number_nonzero_residual_rows=screen.rows,
                   obstruction_rank_lower_bound=len(screen.piv),
                   selected_submatrix_rows=screen.witnesses)
        a.output.write_text(json.dumps(out,separators=(",",":"))+"\n")
    done=False
    for r in range(a.radicals):
        chosen=[(pb.pattern1(i,r),i) for i in range(len(pb.low))]
        chosen=sorted((size,i) for size,i in chosen if sum(size))
        for size,i in chosen:
            visited+=1
            done=screen.add(pb.coefficient1(i,r),(1,i,r))
            if len(screen.piv)>last and (len(screen.piv)%16==0 or done):
                last=len(screen.piv)
                print({"layer":1,"radical":r,"rank":last,"groups":visited},flush=True)
                receipt("screening")
            if done:break
        pb.lowD.cache_clear()
        if done:break
        print({"layer":1,"radical":r,"rank":len(screen.piv),"groups":visited},flush=True)
        receipt("screening")
    if a.second_layer and not done:
        for r,t in combinations(range(a.radicals),2):
            for i in range(len(pb.low)):
                if not (pb.low[i][16+r] or pb.low[i][16+t]):
                    continue
                visited+=1
                done=screen.add(pb.coefficient2(i,r,t),(2,i,r,t))
                if done:break
            print({"layer":2,"radicals":[r,t],"rank":len(screen.piv),"groups":visited},flush=True)
            if done:break
    receipt("complete_exclusion" if done else "rank_lower_bound_only")


if __name__=="__main__":
    main()
