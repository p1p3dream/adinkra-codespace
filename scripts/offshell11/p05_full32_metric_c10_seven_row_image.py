#!/usr/bin/env python3
"""C10 character widths and one bounded exact seven-row image family."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
import numpy as np

import p05_full32_metric_theta_nine_discriminator as D
import p05_full32_nonminimal_metric_filtration_characters as F

B,W=D.B,D.W
TOR="a1c9f8f5499761af0e909602b4fe4c2b964ebe11bf62d4ce626e3cfa4c7689d6"
SEAL="7edd27f27f070b7abd4f9fcc92743f9ca8ec41a68f18ba694e241ec180caa5bb"
TYPES=((1,0,0,0,0),(2,1,0,0,0),(3,0,0,0,0),(3,2,0,0,0))
ETA=np.array([-1]+[1]*10,dtype=np.int64)
KEY=lambda t:"".join(map(str,t))
# Exact phase-normalized functional on the sealed seven rows.
H_COEFF={6:Q(1),0:Q(134775,21497),2:Q(-64250,21497),4:Q(-7004,3071)}
H_PHASE=(0,1,1,0,0,1,1)


def characters():
    s=Counter(F.SIGNS)
    v=Counter({(0,)*5:1})
    for j in range(5):
        for a in (-2,2):
            v[tuple(a if i==j else 0 for i in range(5))]=1
    r3=F.subtract(F.symmetric(F.SIGNS,3),F.tensor(v,s))
    tail=[Counter({(0,)*5:1}),s,F.subtract(F.symmetric(F.SIGNS,2),v),r3]
    assert [sum(x.values()) for x in tail]==[1,32,517,5632]
    levels=[]
    for j,rj in enumerate(tail):
        # Internal degree 13 has no Tor anywhere, in particular none
        # before this domain. Self-dual spectator carried in every term.
        panel=F.mul(F.exterior(F.SIGNS,13-j),F.tensor(rj,s),j+1)
        levels.append({KEY(t):F.mult(panel,t) for t in TYPES})
        del panel
    counts={t:dict(domain=levels[3][t],
                   q0_kernel=levels[2][t]-levels[1][t]+levels[0][t],
                   q0_image=levels[3][t]-levels[2][t]+levels[1][t]-levels[0][t])
            for t in levels[3]}
    return dict(levels_lambda_0_to_3=levels,counts=counts,
                totals={c:sum(d[c] for d in counts.values()) for c in ("domain","q0_kernel","q0_image")})


def axis(A,L,j):
    # L^a_b on upper external indices.
    T=np.moveaxis(A,j,0)
    return np.moveaxis((L@T.reshape(11,-1)).reshape(T.shape),0,j)


def generator(i,j):
    L=np.zeros((11,11),dtype=np.int64)
    L[i,j]=ETA[j];L[j,i]=-ETA[i]
    return L


def X(A):
    Z=np.zeros_like(A)
    for i,j in combinations(range(11),2):
        L=generator(i,j)
        LA=axis(A,L,0)
        Z-=int(ETA[i]*ETA[j])*sum(axis(LA,L,h) for h in (1,2,3,4))
    return Z


def polarizations():
    k=np.array([1,-1]+[0]*9,dtype=np.int64)
    gL=np.diag(ETA*np.array([1,1]+[0]*9))
    gT=np.diag(ETA)-gL
    f=lambda g,h:np.einsum("ik,jl->ijkl",g,h)-np.einsum("il,jk->ijkl",g,h)
    R=36*f(gL,gL)-4*(f(gL,gT)+f(gT,gL))+f(gT,gT)
    assert not np.einsum("i,ijil->jl",ETA,R).any()
    assert np.array_equal(R,-R.swapaxes(0,1)) and np.array_equal(R,R.transpose(2,3,0,1))
    assert not (R+R.transpose(0,2,3,1)+R.transpose(0,3,1,2)).any()
    A=np.einsum("i,jkmn->ijkmn",k,R)
    Y32=X(A)+10*A
    Y21=2*A-X(A)
    out={}
    for t,Y,e in (("32000",Y32,2),("21000",Y21,-10)):
        assert Y.any() and np.array_equal(X(Y),e*Y)
        assert np.array_equal(sum(axis(Y,-generator(0,1),h) for h in range(5)),Y)
        for i,j in combinations(range(2,11),2):
            assert not sum(axis(Y,generator(i,j),h) for h in range(5)).any()
        out[t]=Y
    return out


class Clifford:
    def __init__(self,s):
        self.G,self.C=s.G,s.C
        K=self.two(())
        K2=W.wedge(K,K)
        self.kpower={3:W.wedge(K2,K),4:W.wedge(K2,K2)}

    @lru_cache(None)
    def gamma(self,I):
        if len(I)!=len(set(I)):
            return np.zeros((32,32),dtype=np.int64)
        if tuple(sorted(I))!=I:
            return (-1)**sum(i>j for i,j in combinations(I,2))*self.gamma(tuple(sorted(I)))
        G=np.eye(32,dtype=np.int64)
        for j in I:G=G@self.G[j]
        return self.C@G

    @lru_cache(None)
    def aa(self,I):
        G=self.gamma(I)
        return int(G[16,16]-G[18,18]),int(G[16,18]+G[18,16])

    @lru_cache(None)
    def av(self,I):
        G=self.gamma(I)
        return W.lin([(int(G[16,j]),int(G[18,j])) for j in range(32)])

    @lru_cache(None)
    def v(self,I):
        return W.lin([W.one(x) for x in self.gamma(I)[B.V]])

    @lru_cache(None)
    def two(self,I):
        G=self.gamma(I)
        assert np.array_equal(G.T,-G)
        return {W.mask((i,j)):W.one(G[i,j]) for i,j in combinations(range(32),2) if G[i,j]}

    def generator(self,packet,pairs,vs,ls,ts):
        z={}
        for I,c in packet:
            X=lambda x:tuple(I[j] for j in x)
            f=W.sm(c,self.aa(X(pairs)))
            if not W.nz(f):continue
            J=W.wedge(self.v(X(vs)),self.av(X(ls)))
            if ts:J=W.wedge(J,self.two(X(ts)))
            for m,v in J.items():W.push(z,m,W.mul(f,v))
        return z

    def read(self,word,theta,k):
        w=W.mask(word)
        count=0
        val=W.ZERO
        for a,ell in ((16,W.ONE),(18,W.II)):
            assert not w&(1<<a)
            u=w|(1<<a)
            phase=(-1)**((u&((1<<a)-1)).bit_count())
            for m,c in theta.items():
                if u&m!=m:continue
                b=self.kpower[k].get(u^m,W.ZERO)
                if not W.nz(b):continue
                v=W.mul(W.mul(b,c),ell)
                val=W.add(val,W.sm(phase*D.phase(u^m,m),v))
                count+=1
        return val,count


def phase_strip(x,i):
    a,b=x
    assert not x[1-H_PHASE[i]]
    return Q(x[H_PHASE[i]])


def eval_h(v):
    return sum(c*phase_strip(v[i],i) for i,c in H_COEFF.items())


def reduction(A,target):
    # Literal Gaussian phase stripped from each row, common to every column.
    n=len(A)
    m=len(target)
    M=[[phase_strip(A[j][i],i) for j in range(n)]+[phase_strip(target[i],i)] for i in range(m)]
    rows=list(range(m));cols=[]
    k=0
    determinant=Q(1)
    for j in range(n):
        i=next((i for i in range(k,m) if M[i][j]),None)
        if i is None: continue
        M[i],M[k]=M[k],M[i]
        rows[i],rows[k]=rows[k],rows[i]
        d=M[k][j]
        determinant*=d
        M[k]=[x/d for x in M[k]]
        for i in range(m):
            if i!=k:
                a=M[i][j]
                M[i]=[x-a*y for x,y in zip(M[i],M[k])]
        cols.append(j)
        k+=1
        if k==m:break
    consistent=not any(M[i][-1] for i in range(k,m))
    a=[Q(0)]*n
    if consistent:
        for i,j in enumerate(cols): a[j]=M[i][-1]
        assert all(D.dot([c[i] for c in A],a)==target[i] for i in range(m))
    return dict(rank=k,augmented_rank=k+int(not consistent),rows=rows[:k],cols=cols,
                phase_removed_det=str(determinant),
                exact_combination=list(map(str,a)) if consistent else None)


def inputs():
    d=B.S.D.R.DIR
    f=d/"p05_full32_metric_theta_nine_discriminator-20261203.json"
    p=d/"p05_full32_metric_theta_nine_block-20261203.json"
    assert sha256(f.read_bytes()).hexdigest()==SEAL
    assert sha256(p.read_bytes()).hexdigest()==D.PRIOR
    q=json.loads(f.read_text())
    z=json.loads(p.read_text())
    labels=[tuple(x["word"]) for x in z["rows"]]+[tuple(q["holdout"]["word"])]
    y=list(map(D.gaussian,[x["prescribed"] for x in z["rows"]]+[q["holdout"]["prescribed"]]))
    cols=[[D.gaussian(x[c]) for x in z["rows"]] for c in ("C22","C013")]
    cols.extend([list(map(D.gaussian,c["full"])) for c in q["candidates"]])
    for c,x in zip(cols,q["holdout"]["primitive_columns"]):c.append(D.gaussian(x))
    assert all(not eval_h(c) for c in cols)
    assert eval_h(y)==Q(18538,64491)
    return labels,y,cols


def maps():
    for pair in combinations(range(5),2):
        rem=tuple(i for i in range(5) if i not in pair)
        for d in (1,2,0,3):
            for v in combinations(rem,d):
                yield 4,pair,v,tuple(i for i in rem if i not in v),()
        yield 3,pair,(),(),rem


def main():
    p=B.A.ROOT/"docs/adynkra-11d-source-pairing-degree-gate-20260913.md"
    assert sha256(p.read_bytes()).hexdigest()==TOR
    B.S.bind()
    counts=characters()
    labels,y,cols=inputs()
    R=polarizations()
    s=B.S.Source()
    C=Clifford(s)
    tried=[]
    gains=[]
    state=reduction(cols,y)
    assert (state["rank"],state["augmented_rank"])==(4,5)
    selected=["C22","C013","L_eta","L_PiT"]
    terms=0
    for typ,Y in R.items():
        packet=[(tuple(map(int,i)),int(Y[tuple(i)])) for i in np.argwhere(Y)]
        for k,p,v,a,t in maps():
            if len(tried)>=180: raise RuntimeError("bounded partition cap")
            z=C.generator(packet,p,v,a,t)
            key=f"{typ}:K{k}:slots-{p}-{v}-{a}-{t}"
            single={}
            for i in H_COEFF:
                single[i],n=C.read(labels[i],z,k);terms+=n
            H=sum(H_COEFF[i]*phase_strip(x,i) for i,x in single.items())
            tried.append(dict(id=key,H=str(H),evaluated_theta_terms=len(z)))
            if not H:continue
            cc=[]
            for i,w in enumerate(labels):
                if i in single:cc.append(single[i]);continue
                c,n=C.read(w,z,k);terms+=n;cc.append(c)
            result=reduction([*cols,cc],y)
            gain=result["rank"]>state["rank"]
            if gain:
                selected.append(key)
                cols.append(cc);state=result
                gains.append(dict(id=key,full=[B.stringify(c) for c in cc],H=str(H)))
            if state["exact_combination"] is not None:break
        if state["exact_combination"] is not None:break
    assert len(tried)==180 and all(t["H"]=="0" for t in tried) and not gains
    print(json.dumps(dict(schema="p05-c10-seven-row-image-v1",prior=SEAL,prior_source=D.PRIOR,
         count=counts,projection_packet_nonzeros={t:int(np.count_nonzero(Y)) for t,Y in R.items()},
         tested_split_maps=tried,nonzero_rank_gains=gains,selected=selected,
         H_source=str(eval_h(y)),read_contributions=terms,sealed_prefix_reduction=state,
         source_in_enlarged_tested_span=False,enlarged_span_test="exact H annihilator",
         scope="Exact seven-row comparison; literal bounded Clifford contraction generators do not enumerate all copies."
    ),indent=2))


if __name__=="__main__":
    main()
