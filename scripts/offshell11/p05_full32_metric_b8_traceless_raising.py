#!/usr/bin/env python3
"""Use exact projected raising minors instead of ambient candidate Gram elimination."""
from collections import defaultdict
import json
import hashlib

import numpy as np

import p05_full32_metric_b8_traceless_weyl as W
from p05_full32_metric_b8_traceless_shapovalov import Plan, bind, FractionMod, unpack
from p05_full32_metric_b8_traceless_block import ROOTS, ew, weight_multiplicity

P=W.P


class ProjectedPlan(Plan):
    def __init__(self,F,H,targets,work_cap=15_000_000):
        self.F=F;self.H=H;self.work=0;self.path=[];self.G={};self.Gi={};self.nodes={}
        self.targets={w for w in targets if weight_multiplicity(H,w)}
        size={w:weight_multiplicity(H,w) for w in self.targets}
        stack=list(size)
        for w in stack:
            for rt in ROOTS:
                p=w+rt
                n=weight_multiplicity(H,p)
                if n and p not in size:size[p]=n;stack.append(p)
        self.sizes=size
        rs,ts=self.root_norm=bind(F)
        self.largest_gram=1;self.max_module_weight_dim=1
        self.projection_minors=[];self.by_phase=defaultdict(int);self.probes=0
        hi=ew(tuple(2*x for x in H))
        def depth(w):
            z=unpack(hi-w)
            return sum(sum(z[:i+1])//2 for i in range(5))
        if not size:return
        assert hi in size
        up={};down={}
        def meter(k,n):
            self.work+=int(n);self.by_phase[k]+=int(n)
            if self.work>work_cap:
                raise RuntimeError(("projected raising work cap",H,self.work,k,unpack(w)))
        def mul(A,B,k):
            assert A.shape[1]==B.shape[0]
            a=np.zeros((A.shape[0],B.shape[1]),dtype=np.int64)
            for j in range(B.shape[0]):
                u=np.flatnonzero(A[:,j]);v=np.flatnonzero(B[j,:])
                if len(u) and len(v):
                    meter(k,len(u)*len(v))
                    ix=np.ix_(u,v)
                    a[ix]=(a[ix]+A[u,j,None]*B[j,v][None,:])%P
            return a
        for w in sorted(size,key=lambda k:(depth(k),k)):
            m=size[w]
            self.max_module_weight_dim=max(m,self.max_module_weight_dim)
            if w==hi:
                self.G[w]=self.Gi[w]=np.ones((1,1),dtype=np.int64)
                self.nodes[w]=[0]
                self.path.append((w,-1,-1));continue
            parents=[(j,w+rt) for j,rt in enumerate(ROOTS) if w+rt in size]
            slots=[];iv={}
            for j,p in parents:
                a=len(slots)
                slots.extend((j,k) for k in self.nodes[p])
                iv[j]=slice(a,len(slots))
            n=len(slots)
            assert n>=m
            if n>1200:raise RuntimeError(("raising candidate width cap",H,n))
            self.largest_gram=max(self.largest_gram,m)
            def line(i,p,u):
                """One deterministic projected raising row, on demand."""
                row=np.zeros(n,dtype=np.int64)
                for j,q in parents:
                    a,b=up.get((i,q)),down.get((j,p))
                    if a is not None and b is not None:
                        for t in np.flatnonzero(b[u]):
                            ids=np.flatnonzero(a[t])+iv[j].start
                            meter("raise_probe",len(ids))
                            row[ids]=(row[ids]+b[u,t]*a[t,ids-iv[j].start])%P
                    if i==j:
                        z=unpack(q)
                        h=(z[-1] if i==4 else FractionMod(z[i]-z[i+1]))*ts[i]%P
                        j0=iv[j].start+u
                        row[j0]=(row[j0]+h)%P
                return row
            piv={};rows=[];pids=[];det=1
            probes=0
            for i,p in parents:
                for u in range(size[p]):
                    probes+=1
                    a0=line(i,p,u)
                    r={int(k):int(a0[k]) for k in np.flatnonzero(a0)}
                    while r:
                        a=min(r);c=r[a]
                        if a not in piv:
                            ci=pow(c,-1,P);det=det*c%P
                            meter("projection_pivot",len(r))
                            piv[a]={k:v*ci%P for k,v in r.items()}
                            rows.append(iv[i].start+u);pids.append(a)
                            break
                        t=piv[a]
                        meter("projection_pivot",len(t))
                        for k,z in t.items():W.B.push(r,k,-c*z)
                    if len(piv)==m:break
                if len(piv)==m:break
            self.probes+=probes
            assert len(piv)==m and det,("projected raising rank drop",H,unpack(w),len(piv),m)
            # Echelon rows in pivot order give an upper triangular selected
            # column block. Solve only that block for every candidate.
            pos={a:j for j,a in enumerate(pids)}
            ch=np.zeros((m,n),dtype=np.int64)
            for a in sorted(pids,reverse=True):
                row=ch[pos[a]]
                t=piv[a]
                for k,v in t.items():row[k]=v
                for k,v in t.items():
                    if k!=a and k in pos:
                        u=ch[pos[k]]
                        ids=np.flatnonzero(u)
                        meter("projection_solve",len(ids))
                        row[ids]=(row[ids]-v*u[ids])%P
            assert np.array_equal(ch[:,pids],np.eye(m,dtype=np.int64))
            # Literal right-column coordinates are valid by the unit minor
            # and the already certified character upper bound m.
            self.nodes[w]=list(range(len(self.path),len(self.path)+m))
            self.path.extend((w,slots[a][1],slots[a][0]) for a in pids)
            self.projection_minors.append((unpack(w),n,m,rows,pids,det))
            G=np.zeros((m,m),dtype=np.int64)
            offsets={k:{j:i for i,j in enumerate(self.nodes[p])} for k,p in parents}
            psel={j:[(k,a-iv[j].start) for k,a in enumerate(pids) if iv[j].start<=a<iv[j].stop]
                  for j,_ in parents}
            for k,p in parents:
                u=np.zeros((size[p],m),dtype=np.int64)
                for j,q in parents:
                    picked=psel[j]
                    if not picked:continue
                    pos=[a for a,b in picked];ids=[b for a,b in picked]
                    a,b=up.get((k,q)),down.get((j,p))
                    if a is not None and b is not None:
                        u[:,pos]=mul(b,a[:,ids],"raise_selected")
                    if j==k:
                        z=unpack(p)
                        h=(z[-1] if k==4 else FractionMod(z[k]-z[k+1]))*ts[k]%P
                        u[ids,pos]=(u[ids,pos]+h)%P
                up[k,w]=u
                down[k,w]=ch[:,iv[k]]
                sel=[i for i,a in enumerate(pids) if slots[a][0]==k]
                if sel:
                    idx=[offsets[k][slots[pids[i]][1]] for i in sel]
                    G[sel]=rs[k]*mul(self.G[p][idx],u,"selected_gram")%P
            assert np.array_equal(G,G.T),("projected Gram symmetry",H,unpack(w))
            self.G[w]=G
            if w in self.targets:
                meter("target_inverse",m*m*m)
                self.Gi[w]=W.T.inverse(G)
                assert np.array_equal(G@self.Gi[w]%P,np.eye(m,dtype=np.int64))

    def stats(self):
        d=super().stats()
        a=json.dumps(self.projection_minors,separators=(",",":"))
        d.update(selector="projected-raising-coordinate-minors",
                 projection_minor_sha256=hashlib.sha256(a.encode()).hexdigest(),
                 projection_minor_count=len(self.projection_minors),lazy_rows_probed=self.probes,
                 work_by_phase=dict(self.by_phase),
                 selected_word_tree=[(unpack(w),p,g) for w,p,g in self.path],
                 projected_unit_minors=self.projection_minors)
        return d


if __name__=="__main__":
    W.Plan=ProjectedPlan
    W.main()
