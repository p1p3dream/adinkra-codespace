#!/usr/bin/env python3
"""Factor selected true target Grams, solving only independent literal packet RHSs."""
from collections import defaultdict
from math import prod
import json
import hashlib

import numpy as np

import p05_full32_metric_b8_traceless_weyl as W
from p05_full32_metric_b8_traceless_shapovalov import Plan, bind, FractionMod, unpack
from p05_full32_metric_b8_traceless_block import ROOTS, ew, weight_multiplicity

P=W.P
B=W.B


class FactoredPlan(Plan):
    def __init__(self,F,H,targets,work_cap=15_000_000):
        self.F=F;self.H=H;self.work=0;self.path=[];self.G={};self.Gi={};self.nodes={}
        self.work_cap=work_cap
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
        self.projection_minors=[];self.by_phase=defaultdict(int);self.probes=0;self.rhs_checks=[]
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
                self.Gi[w]=GramFactor(G,meter)

    def stats(self):
        d=super().stats()
        a=json.dumps(self.projection_minors,separators=(",",":"))
        d.update(selector="projected-raising-with-sparse-gram-factor",
                 gram_factor_pivots=[(unpack(w),self.Gi[w].pivots) for w in sorted(self.targets)],
                 rhs_solve_checks=getattr(self,"rhs_checks",[]),
                 projection_minor_sha256=hashlib.sha256(a.encode()).hexdigest(),
                 projection_minor_count=len(self.projection_minors),lazy_rows_probed=self.probes,
                 work_by_phase=dict(self.by_phase),
                 selected_word_tree=[(unpack(w),p,g) for w,p,g in self.path],
                 projected_unit_minors=self.projection_minors)
        return d



    def solve_packets(self,w,B):
        if not hasattr(self,"rhs_checks"):self.rhs_checks=[]
        def meter(k,n):
            self.work+=int(n);self.by_phase[k]+=int(n)
            if self.work>self.work_cap:
                raise RuntimeError(("factored packet work cap",self.H,self.work,k,unpack(w)))
        val,checks=self.Gi[w].solve_span(B,meter)
        checks["weight"]=unpack(w)
        self.rhs_checks.append(checks)
        return val


class GramFactor:
    """Sparse pivoted LD L^t, including two-by-two pivots with zero diagonal."""
    def __init__(self,G,meter):
        self.G=G.copy()
        X=G.copy()
        assert np.array_equal(X,X.T)
        m=len(X)
        self.order=list(range(m));self.L=np.eye(m,dtype=np.int64);self.pivots=[]
        self.di=[]
        def swap(a,b,k):
            if a==b:return
            X[[a,b],:]=X[[b,a],:];X[:,[a,b]]=X[:,[b,a]]
            self.L[[a,b],:k]=self.L[[b,a],:k]
            self.order[a],self.order[b]=self.order[b],self.order[a]
        k=0
        while k<m:
            t=next((j for j in range(k,m) if X[j,j]),None)
            if t is not None:
                swap(k,t,k);q=1
            else:
                a,b=next((a,b) for a in range(k,m) for b in range(a+1,m) if X[a,b])
                swap(k,a,k);swap(k+1,b,k);q=2
            D=X[k:k+q,k:k+q].copy()
            Dinv=W.T.inverse(D)
            self.di.append((k,Dinv))
            self.pivots.append((k,D.tolist()))
            if k+q<m:
                V=X[k+q:,k:k+q]
                E=np.zeros_like(V)
                for a in range(q):
                    ix=np.flatnonzero(V[:,a]); jx=np.flatnonzero(Dinv[a])
                    if len(ix) and len(jx):
                        meter("gram_factor",len(ix)*len(jx))
                        j=np.ix_(ix,jx)
                        E[j]=(E[j]+V[ix,a,None]*Dinv[a,jx][None,:])%P
                self.L[k+q:,k:k+q]=E
                # Update a single triangle; exact raw symmetric permutation
                # and unit 1x1/2x2 blocks carry the factorization proof.
                for i,z in enumerate(E):
                    x=k+q+i
                    for a,c in enumerate(z):
                        if not c:continue
                        ii=np.flatnonzero(V[:i+1,a])
                        meter("gram_factor",len(ii))
                        xy=ii+k+q
                        X[x,xy]=(X[x,xy]-c*V[ii,a])%P
                        X[xy,x]=X[x,xy]
            k+=q
        self.inv_order=np.argsort(self.order)

    def solve_span(self,B,meter):
        """Sparse rank selection on literal columns, then one checked solve."""
        B=np.asarray(B,dtype=np.int64)
        m,n=B.shape
        if not B.any():
            return np.zeros_like(B),dict(packet_count=n,rhs_rank=0,unit=[],
                                         independent_rhs=[],all_equal=True)
        piv={};rep={};pidx=[];units=[]
        co=[]
        for j in range(n):
            u={int(i):int(B[i,j]) for i in np.flatnonzero(B[:,j])}
            coord={}
            while u:
                k=min(u);c=u[k]
                if k not in piv:
                    q=pow(c,-1,P)
                    meter("rhs_rank",len(u)+len(coord))
                    piv[k]={a:x*q%P for a,x in u.items()}
                    z={a:-x*q%P for a,x in coord.items()}
                    z[len(pidx)]=q
                    rep[k]=z
                    units.append((k,j,c))
                    coord={len(pidx):1}
                    pidx.append(j)
                    break
                row=piv[k];seq=rep[k]
                meter("rhs_rank",len(row)+len(seq))
                for a,x in row.items():W.B.push(u,a,-c*x)
                for a,x in seq.items():W.B.push(coord,a,c*x)
            co.append(coord)
        r=len(pidx)
        shape=np.array(B[:,pidx],dtype=np.int64)
        C=np.zeros((r,n),dtype=np.int64)
        for j,a in enumerate(co):
            for i,z in a.items():C[i,j]=z
        # Check the packet span in original coordinates before factoring any
        # right-hand side. Count products actually used for the checks.
        def mul(A,B,k):
            out=np.zeros((A.shape[0],B.shape[1]),dtype=np.int64)
            for j in range(B.shape[0]):
                u=np.flatnonzero(A[:,j]);v=np.flatnonzero(B[j])
                if len(u) and len(v):
                    meter(k,len(u)*len(v));k0=np.ix_(u,v)
                    out[k0]=(out[k0]+A[u,j,None]*B[j,v][None,:])%P
            return out
        assert np.array_equal(mul(shape,C,"rhs_span_verify"),B)
        Y=shape[self.order].copy()
        # triangular forward solve, diagonal blocks, triangular transpose.
        for j in range(m):
            loc=np.flatnonzero(self.L[j,:j])
            for i in loc:
                ids=np.flatnonzero(Y[i]);meter("rhs_solve",len(ids))
                Y[j,ids]=(Y[j,ids]-self.L[j,i]*Y[i,ids])%P
        for j,Dinv in self.di:
            z=len(Dinv)
            Y[j:j+z]=mul(Dinv,Y[j:j+z],"rhs_solve")
        for j in range(m-1,-1,-1):
            loc=np.flatnonzero(self.L[j+1:,j])+j+1
            for i in loc:
                ids=np.flatnonzero(Y[i]);meter("rhs_solve",len(ids))
                Y[j,ids]=(Y[j,ids]-self.L[i,j]*Y[i,ids])%P
        ans=Y[self.inv_order]
        assert np.array_equal(mul(self.G,ans,"rhs_Gx_verify"),shape)
        out=mul(ans,C,"rhs_reconstruct")
        return out,dict(packet_count=n,rhs_rank=r,unit=units,independent_rhs=pidx,
                        solve_sha256=hashlib.sha256(ans.astype("<i8").tobytes()).hexdigest(),
                        all_equal=True)


def factored_read_right(F,plan,rv,packets,limit,*,normalization=None,weyl_form=None):
    # Apply transverse reversal for the contravariant form, after applying
    # the transport to the packet. At the last boost cut, the fixed U is
    # contracted into the literal right word exactly as in the old read.
    by=defaultdict(dict)
    for k,(_,_,w,q,_,_) in enumerate(packets):
        if w not in plan.targets:continue
        out={}
        for s,c in q.items():
            g=[F.geo["weyl_spin"][i] for i in s]
            t=(*sorted(x for x,d in g[:3]),g[3][0])
            B.push(out,t,c*prod(d for x,d in g))
        by[w][k]=out
    needed={n for w in by for n in plan.nodes[w]}
    for j in list(needed):
        while plan.path[j][1]>=0:
            j=plan.path[j][1];needed.add(j)
    child=defaultdict(list)
    for j in sorted(needed):child[plan.path[j][1]].append(j)
    vals=defaultdict(dict)
    moves=peak=cuts=0
    maxcut=(0,0)
    def visit(j,v,held,low):
        nonlocal moves,peak,cuts,maxcut
        w=plan.path[j][0]
        assert (w%32==4)==low
        held+=len(v)
        peak=max(peak,held)
        if held>W.ENTRY_CAP:raise RuntimeError(("transport right entries cap",plan.H,held,j))
        for k,q in by.get(w,{}).items():
            val=0
            for s,c in q.items():
                t,d=F.F.Rdual(s)
                val+=c*d*v.get(t,0)
            if val%P:vals[k][j]=val%P
        for n in child[j]:
            w1,_,r=plan.path[n]
            rt=-ROOTS[r]
            out={}
            for a,c in v.items():
                s=B.B.sym_act(a,F.spin_terms[rt]) if low else F.act(a,rt)
                moves+=len(s)
                if moves>limit:raise RuntimeError(("transport right work cap",plan.H,moves,n))
                for z,d in s.items():B.push(out,z,c*d)
            if not low and w1%32==4:
                assert r==0
                clip={}
                for t,c in out.items():
                    moves+=1
                    if moves>limit:raise RuntimeError(("transport right boost cut cap",plan.H,moves,n))
                    if min(t[:4])>=16:
                        u,d=F.geo["vd"][t[4]]
                        B.push(clip,t[:4],c*d*F.polar.get(u,0))
                cuts+=1;maxcut=max(maxcut,(len(out),len(clip)))
                out=clip
            if out:visit(n,out,held,w1%32==4)
    assert plan.H[0]>2
    from p05_full32_metric_b8_traceless_shapovalov import projection_form,weyl
    norm=(projection_form(F,rv,(weyl_form or weyl)(F,rv))
          if normalization is None else normalization)
    assert norm
    for j in child[-1]:visit(j,rv,0,False)
    ni=pow(norm,-1,P)
    rhs=defaultdict(dict)
    start_checks=len(plan.rhs_checks)
    for w,Tq in by.items():
        basis=plan.nodes[w]
        qids=list(Tq)
        a=np.array([[vals[k].get(j,0)*ni%P for k in qids] for j in basis],dtype=np.int64)
        X=plan.solve_packets(w,a)
        for j,v in zip(basis,X):
            for k,c in zip(qids,v):
                if c:rhs[j][k]=int(c)
    return rhs,dict(moves=moves,peak=peak,paths=len(needed),boost_cuts=cuts,largest_cut=maxcut,full_highest_norm=norm,
                    gram_rhs_checks=plan.rhs_checks[start_checks:],total_abstract_work=plan.work,
                    work_by_phase=dict(plan.by_phase))



if __name__=="__main__":
    W.Plan=FactoredPlan
    W.read_right=factored_read_right
    W.main()
