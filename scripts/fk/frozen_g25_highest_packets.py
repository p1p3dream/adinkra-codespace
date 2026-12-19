#!/usr/bin/env python3
"""Highest-weight projection on the actual grade-25 null curvature packets."""
import argparse
from collections import defaultdict
from ctypes import CDLL,c_void_p,c_long,c_ulong
from functools import lru_cache
import hashlib
from itertools import combinations,combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from check_frozen_g27_Cartan_actual_canary import add,eigenspaces,wedge
from check_frozen_g27_cartan_rank_dimensions import actual_fock,nsum,plus
from check_frozen_null_socle_source_preimage import PLAN_SHA,templates
from frozen_spin9_extremal import POS,RHO,SIM,coroot,matrices
from run_g27_cartan_stonkbot import publish
from stage_frozen_g27_cartan_augment import H1_coords,native,prepare,RADOUTNUM,source_cols,useful_rows
from stage_frozen_g27_compact_Cartan_blocks import dual,vector_basis
from verify_descendant_prolongation_certificate import sha


def wt_diff(u,v):
    return tuple(x-y for x,y in zip(u,v,strict=True))


class Rep:
    def __init__(self,w,actions,duals=None):
        self.w=w
        self.g=actions
        self.d=duals

    @classmethod
    def from_dense(cls,W,ef,d=None):
        def sparse(M):
            return [tuple((int(j),int(M[j,k])) for j in np.flatnonzero(M[:,k])) for k in range(len(W))]
        return cls(W,[(sparse(e),sparse(f)) for e,f in ef],d)


def exterior(rep,k,p):
    flags=list(combinations(range(len(rep.w)),k))
    ids={f:i for i,f in enumerate(flags)}
    def one(G):
        z=[]
        for t in flags:
            found={}
            for i,j in enumerate(t):
                for a,x in G[j]:
                    if a in t and a!=j:continue
                    tag=(*t[:i],a,*t[i+1:])
                    flips=sum(v>u for v,u in combinations(tag,2))
                    add(found,ids[tuple(sorted(tag))],x*(-1)**flips,p)
            z.append(tuple(found.items()))
        return z
    def cov(t):
        v={0:1}
        for j in t:v=wedge(v,rep.d[j],p)
        return v
    return Rep([nsum([rep.w[j] for j in t]) for t in flags],
               [tuple(one(E) for E in ef) for ef in rep.g],[cov(t) for t in flags])


def exterior_masks(rep,k,p):
    """Equivalent sparse exterior actions, retaining the original basis order."""
    n=len(rep.w)
    flags=list(combinations(range(n),k))
    bits=[1<<i for i in range(n)]
    masks=[sum(bits[i] for i in t) for t in flags]
    ids={m:i for i,m in enumerate(masks)}
    between=[[sum(bits[c] for c in range(min(a,b)+1,max(a,b)))
              for b in range(n)] for a in range(n)]

    def one(G):
        targets=[tuple((a,bits[a],bits[a]^bits[j],between[j][a],x) for a,x in col)
                 for j,col in enumerate(G)]
        z=[]
        for t,m in zip(flags,masks,strict=True):
            found={}
            for j in t:
                for a,bit,toggle,middle,x in targets[j]:
                    if a!=j and m&bit:
                        continue
                    sign=-1 if (m&middle).bit_count()&1 else 1
                    add(found,ids[m^toggle],sign*x,p)
            z.append(tuple(found.items()))
        return z

    # Maintain the most recent wedge prefix in lexicographic order. This
    # preserves every summation and dictionary iteration within a vertex.
    last=()
    stack=[{0:1}]
    cov=[]
    for t in flags:
        r=0
        while r<len(last) and last[r]==t[r]:
            r+=1
        del stack[r+1:]
        for j in t[r:]:
            stack.append(wedge(stack[-1],rep.d[j],p))
        cov.append(stack[-1])
        last=t
    return Rep([nsum([rep.w[j] for j in t]) for t in flags],
               [tuple(one(E) for E in ef) for ef in rep.g],cov)


def square(rep,p):
    flags=list(combinations_with_replacement(range(len(rep.w)),2))
    ids={f:i for i,f in enumerate(flags)}
    def one(G):
        z=[]
        for i,j in flags:
            out={}
            for u,v in ((i,j),(j,i)) if i!=j else ((i,j),):
                for a,x in G[u]:
                    if a<=v:add(out,ids[a,v],x,p)
                for b,x in G[v]:
                    if u<=b:add(out,ids[u,b],x,p)
            z.append(tuple(out.items()))
        return z
    def cov(i,j):
        out={}
        for a,x in rep.d[i].items():
            for b,y in rep.d[j].items():add(out,tuple(sorted((a,b))),x*y,p)
        return out
    return Rep([plus(rep.w[i],rep.w[j]) for i,j in flags],
               [tuple(one(E) for E in ef) for ef in rep.g],[cov(i,j) for i,j in flags])


def tensor(X,Y,p):
    n=len(Y.w)
    inds=[(i,j) for i in range(len(X.w)) for j in range(n)]
    def one(A,B):
        ret=[]
        for i,j in inds:
            z={}
            for a,x in A[i]:add(z,a*n+j,x,p)
            for b,x in B[j]:add(z,i*n+b,x,p)
            ret.append(tuple(z.items()))
        return ret
    d=None
    if X.d is not None and Y.d is not None:
        d=[{(a,b):x*y%p for a,x in X.d[i].items() for b,y in Y.d[j].items()} for i,j in inds]
    return Rep([plus(X.w[i],Y.w[j]) for i,j in inds],
               [tuple(one(a,b) for a,b in zip(A,B,strict=True)) for A,B in zip(X.g,Y.g,strict=True)],d)


class Packets:
    def __init__(self,cl,p,imag,grade=25):
        assert grade in (23,25)
        self.shift=(25-grade)//2
        v,s,r,f=matrices(cl,p)
        VD=dual(vector_basis(p,imag),p)
        HD=dual(eigenspaces(cl,0,p,imag),p)
        RD=dual(eigenspaces(cl,16,p,imag),p)
        V=Rep.from_dense(*v,[x for _,x in VD])
        H=Rep.from_dense(*s,[{cl['C_inverse_columns'][j][0]:c*cl['C_inverse_columns'][j][1]%p
                              for j,c in x.items()} for _,x in HD])
        R=Rep.from_dense(*r,[x for _,x in RD])
        self.f=Rep.from_dense(*f)
        self.F=defaultdict(list)
        for i,u in enumerate(self.f.w):self.F[u].append(i)
        RT=[exterior(R,k+self.shift,p) for k in (1,2,3)]
        for r in RT:
            r.d=[{m:x*(-1)**sum(j for j in range(16) if m>>j&1)%p for m,x in d.items()}
                 for d in r.d]
        b=Rep(V.w,V.g,[{(1<<a)|3:x for a,x in d.items()} for d in V.d])
        self.packets=[
           (0,exterior(V,3,p),RT[1]),(0,b,RT[1]),(1,tensor(V,H,p),RT[1]),
           (2,square(V,p),RT[2]),(3,exterior(V,2,p),RT[0])]
        self.p=p

    @lru_cache(maxsize=128)
    def coords(self,w):
        # Fibres are grouped by exact weight, not the complete ambient tensor.
        vals=[]
        for pk,(_,G,R) in enumerate(self.packets):
            for i,u in enumerate(G.w):
                w1=wt_diff(w,u)
                for j,v in enumerate(R.w):
                    vals.extend((pk,i,j,f) for f in self.F.get(wt_diff(w1,v),()))
        return tuple(vals)

    def projection(self,w,geo):
        gi={k:i for i,k in enumerate(geo)}
        degree=(2,2,3,1,2)
        shift=getattr(self,'shift',0)
        g_missing=np.asarray([degree[k]+shift for k,q in geo],dtype=np.uint8)
        base=[0]
        for n in g_missing:base.append(base[-1]+(1,17,137,697,2517)[n]*256)
        pairs=defaultdict(list)
        for j,(pk,u,v,f) in enumerate(self.coords(w)):
            k,G,R=self.packets[pk]
            for a,x in G.d[u].items():
                ii=base[gi[k,a]]
                for m,c in R.d[v].items():
                    pairs[ii+RADOUTNUM[m]*256+f].append((j,x*c%self.p))
        rows=np.zeros(base[-1]+1,dtype=np.uint32)
        out=[]
        for i,d in sorted(pairs.items()):
            rows[i+1]=len(d)
            out.extend(d)
        np.cumsum(rows,out=rows)
        return g_missing,np.asarray(base[:-1],dtype=np.uint32),rows,np.asarray(out,dtype=np.int32)

    @lru_cache(maxsize=40)
    def transition(self,w,j,which):
        alpha=POS[j]
        if which: alpha=tuple(-z for z in alpha)
        target=plus(w,alpha)
        L=self.coords(w); R=self.coords(target)
        if not R:
            return target,0,0,None
        idx={x:k for k,x in enumerate(R)}
        src=[];dest=[];val=[]
        for k,(pk,g,r,f) in enumerate(L):
            _,G,Rrep=self.packets[pk]
            for a,x in G.g[j][which][g]:
                src.append(k);dest.append(idx[pk,a,r,f]);val.append(x)
            for a,x in Rrep.g[j][which][r]:
                src.append(k);dest.append(idx[pk,g,a,f]);val.append(x)
            for a,x in self.f.g[j][which][f]:
                src.append(k);dest.append(idx[pk,g,r,a]);val.append(x)
        if not dest:
            return target,len(L),len(R),None
        val=np.asarray(val,dtype=np.int32)
        src=np.asarray(src,dtype=np.int32);dest=np.asarray(dest,dtype=np.int32)
        order=np.argsort(dest,kind='stable')
        group=np.r_[0,1+np.flatnonzero(np.diff(dest[order])),len(src)]
        assert int(np.diff(group).max())*(self.p-1)**2<2**31
        return target,len(L),len(R),(src[order],dest[order[group[:-1]]],val[order],group)

    def take_step(self,w,X,j,which):
        target,n,m,graph=self.transition(w,j,which)
        assert n==0 or X.shape[0]==n
        Y=np.zeros((m,X.shape[1]),dtype=np.int32)
        if graph is not None:
            src,dest,val,g=graph
            for a in range(0,len(dest),128):
                b=min(len(dest),a+128)
                lo,hi=g[a],g[b]
                valx=val[lo:hi,None]*X[src[lo:hi]]
                Y[dest[a:b]]=np.add.reduceat(valx,g[a:b]-lo,axis=0,dtype=np.int32)
        return target,Y%self.p

    def project(self,w,X):
        p=self.p
        V=X.astype(np.int32)
        for j in reversed(range(len(POS))):
            a=POS[j]; d=1; i=0
            up,cur=w,V
            result=V.copy()
            shift=coroot(w,a)+coroot(RHO,a)
            while True:
                i+=1
                up,cur=self.take_step(up,cur,j,0)
                if not cur.any():break
                d=d*i*(shift+i)%p
                assert d
                at,z=up,cur
                for k in range(i):at,z=self.take_step(at,z,j,1)
                assert at==w
                result=(result+(-1)**i*pow(d,-1,p)*z)%p
            V=result
        for a in SIM:
            _,z=self.take_step(w,V,POS.index(a),0)
            assert not z.any(),(w,a)
        return np.ascontiguousarray(V,dtype=np.int32)


def main():
    pp=argparse.ArgumentParser(description=__doc__)
    for k in ('results','native','flint','output'):pp.add_argument(k,type=Path)
    pp.add_argument('--prime',type=int,default=257)
    pp.add_argument('--limit',type=int,default=4)
    pp.add_argument('--skip',type=int,default=0)
    pp.add_argument('--skip-U',type=int,default=0)
    pp.add_argument('--all-matter',action='store_true')
    pp.add_argument('--cuda-stage',type=Path)
    pp.add_argument('--grade',type=int,choices=(23,25),default=25)
    pp.add_argument('--weight',type=int,nargs=4)
    a=pp.parse_args()
    d=a.results/'physical-dual-typed-first-local-gauge-20261119'
    mt=a.results/'physical-fk-pure-primitive-source-20261119'
    fs={'clifford':mt/'null-clifford-section-complete-fixture.json',
        'metric':mt/'null-metric-clifford-fixture.json','plan':mt/'strict-A3-formal-plan.bin',
        'capacity':d/f'frozen-null-g{a.grade}-highest-weight-preflight.json'}
    cl,metric,pre=(json.loads(fs[k].read_bytes()) for k in ('clifford','metric','capacity'))
    plan=fs['plan'].read_bytes(); assert sha(fs['plan'])==PLAN_SHA
    p=a.prime;imag=next(z for z in range(1,p) if z*z%p==p-1)
    if a.cuda_stage is not None:
        assert p==257
        from stage_frozen_spin9_cuda_plan import write_plan
        a.cuda_stage.mkdir(parents=True,exist_ok=True)
    W=actual_fock(cl);H=eigenspaces(cl,0,p,imag);R=eigenspaces(cl,16,p,imag)
    H1=H1_coords(cl,H,p,imag)
    shift=(25-a.grade)//2
    Q=Packets(cl,p,imag,a.grade)
    print(f'exact grade-{a.grade} packet root generators built',flush=True)
    _,h1,_,A1=templates(cl,metric,plan,1,active_only=False)
    _,h3,_,A3=templates(cl,metric,plan,3,active_only=False)
    r1=useful_rows(cl,metric,A1,h1,p,1);r3=useful_rows(cl,metric,A3,h3,p,3)
    geo=sorted(set(r1)|set(r3)); assert len(geo)==318
    P1=prepare(r1,geo,p,imag);P3=prepare(r3,geo,p,imag)
    rk=CDLL(str(a.flint)).frozen_socle_rank
    rk.argtypes=[c_void_p,c_long,c_long,c_ulong];rk.restype=c_long
    block=[x for x in pre['blocks'] if x['highest_weight_target_multiplicities']['U']>0 or
           (a.all_matter and x['highest_weight_target_multiplicities']['T_b']>0)]
    if a.weight:block=[x for x in pre['blocks'] if x['doubled_highest_weight']==a.weight]
    block.sort(key=lambda x:x['Cartan_target_weight_dimension'])
    if a.skip_U:
        seen=0
        keep=[]
        for r in block:
            if r['highest_weight_target_multiplicities']['U']>0 and seen<a.skip_U:
                seen+=1
            else:
                keep.append(r)
        assert seen==a.skip_U
        block=keep
    rez=[]
    for rec in block[a.skip:a.skip+a.limit]:
        w=tuple(rec['doubled_highest_weight'])
        N=len(Q.coords(w)); proj=Q.projection(w,geo)
        Y=source_cols(w,W,H1,R,p,4+shift);Z=source_cols(w,W,H,R,p,5+shift)
        assert [len(Y),len(Z)]==rec['Cartan_H1_H3_source_dimensions']
        samples=[]
        for X,st,miss in ((Y,P1,4+shift),(Z,P3,5+shift)):
            if len(X):
                cut=min(len(X),max(128,6*rec['highest_weight_joint_target_ceiling']))
                rng=np.random.default_rng(224791)
                choices=sorted(rng.choice(len(X),cut,replace=False).tolist())
                samples.append(native([X[i] for i in choices],st,proj,N,p,miss,a.native))
        raw=np.concatenate(samples,axis=0).T.copy(order='C')
        if a.cuda_stage is not None:
            where=a.cuda_stage/('w-'+'_'.join(map(str,w)))
            where.mkdir(parents=True,exist_ok=True)
            inp=where/'input.bin'
            graph=where/'plan.bin'
            raw.tofile(inp)
            gl=write_plan(Q,w,N,raw.shape[1],graph)
            rez.append({**rec,'raw_target_with_redundant_U':N,'sampled_source_count':raw.shape[1],
                        'graph_count':gl,'input_sha256':sha(inp),'plan_sha256':sha(graph)})
            publish(a.output,{'schema':'11d-frozen-null-literal-spin9-highest-CUDA-stage-v1','prime':p,
                              'source_grade':a.grade,
                              'inputs':{k:sha(v) for k,v in fs.items()},'blocks':rez})
            print(w,raw.shape,'GPU stage',gl,flush=True)
            continue
        B=Q.project(w,raw)
        take=rk(B.ctypes.data,*B.shape,p)
        head=rec['highest_weight_target_multiplicities']
        cap=rec['highest_weight_joint_target_ceiling']
        assert 0<=take<=cap,(w,take,cap)
        index=[i for i,(j,_,_,_) in enumerate(Q.coords(w)) if Q.packets[j][0]!=1]
        X=np.ascontiguousarray(B[index])
        nonu=rk(X.ctypes.data,*X.shape,p)
        assert nonu<=head['head']+head['T_b']
        rez.append({**rec,'raw_target_with_redundant_U':N,'sampled_source_count':raw.shape[1],
                    'joint_rank_lower_bound':take,'rank_omitting_U':nonu,
                    'actual_U_conditioned_rank_lower_bound':max(0,take-head['head']-head['T_b']),
                    'raw_residue_sha256':hashlib.sha256(memoryview(raw)).hexdigest(),
                    'projected_i32_sha256':hashlib.sha256(memoryview(B)).hexdigest(),
                    'all_simple_raising_residuals_verified':True})
        publish(a.output,{'schema':'11d-frozen-null-literal-spin9-highest-probes-v1','prime':p,'source_grade':a.grade,
                  'inputs':{k:sha(v) for k,v in fs.items()},'blocks':rez})
        print(w,raw.shape,'highest rank',take,'/',cap,'without U',nonu,flush=True)


if __name__=='__main__':
    main()
