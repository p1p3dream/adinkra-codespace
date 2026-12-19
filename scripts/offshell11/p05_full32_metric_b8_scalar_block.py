#!/usr/bin/env python3
"""Highest-weight and sparse matrix-coefficient route for the scalar B8 block."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations,combinations_with_replacement,product
from math import factorial,prod
from pathlib import Path
import json,subprocess

import numpy as np

import p05_full32_metric_closed_source as S
import p05_full32_nonminimal_metric_filtration_characters as W

T,D,P,I=S.T,S.D,S.P,S.I
WEIGHTS=[(z,*w) for z in (-1,1) for w in T.SIGN]
RAD=list(range(16));ACT=list(range(16,32));DEG=5
BASE=32
def ew(v):return sum(int(x)*BASE**j for j,x in enumerate(v))
WW=list(map(ew,WEIGHTS))
ROOTS=[ew(tuple(2*(j==i)-2*(j==i+1) for j in range(5))) for i in range(4)]+[ew((0,0,0,0,2))]
MASK=(1<<32)-1


def dim(h):
    w=[Fraction(2*(a+b)+1,2) for a,b in zip(h,range(len(h)-1,-1,-1))]
    r=[Fraction(2*j+1,2) for j in reversed(range(len(h)))]
    f=prod(wj/rj for wj,rj in zip(w,r))*prod((w[i]**2-w[j]**2)/(r[i]**2-r[j]**2)
                for i,j in combinations(range(len(w)),2))
    assert f.denominator==1
    return int(f)


def inventory():
    s=Counter(W.SIGNS)
    v=Counter({(0,)*5:1})
    for j in range(5):
        for u in (-2,2):
            v[tuple(u if i==j else 0 for i in range(5))]=1
    g=W.subtract(W.symmetric(W.SIGNS,3),W.tensor(v,s))
    assert sum(g.values())==5632
    target=W.tensor(g,s)
    ir=np.zeros((5,)*5,dtype=np.int64)
    for z,n in target.items():ir[tuple((a+4)//2 for a in z)]=n
    ex=W.exterior(W.SIGNS,8)
    out=[]
    for h in combinations_with_replacement(range(2,-1,-1),5):
        n=W.mult(ir,h);m=W.mult(ex,h)
        if n:
            d=tuple(2*x for x in h)
            out.append(dict(highest_weight=h,polynomial_spectator_multiplicity=n,exterior_multiplicity=m,
                            matched_pairs=m*n,exterior_weight_slice=W.coefficient(ex,d),
                            polynomial_spectator_weight_slice=W.coefficient(ir,d),
                            dimension_B5=dim(h),extremal_Levi_dimension_B4=dim(h[1:])))
    assert sum(x["matched_pairs"] for x in out)==12
    assert sum(x["dimension_B5"]*x["polynomial_spectator_multiplicity"] for x in out)==sum(target.values())
    assert sum(x["extremal_Levi_dimension_B4"]*x["polynomial_spectator_multiplicity"]
               for x in out if x["highest_weight"][0]==2)==12800
    return out


def push(out,k,v):
    w=(out.get(k,0)+int(v))%P
    if w:out[k]=w
    elif k in out:del out[k]


def ext_act(w,L):
    out={}
    for j in T.subsets(w):
        r=w^(1<<j)
        s=T.sign_insert(r,j)
        for i,c in L[j]:
            if r>>i&1:continue
            push(out,r|(1<<i),s*T.sign_insert(r,i)*c)
    return out


def sym_act(k,L):
    a,b,c,v=k
    l=(a,b,c)
    out={}
    for j,t in enumerate(l):
        for p,z in L[t]:
            push(out,(*sorted((*l[:j],p,*l[j+1:])),v),z)
    for p,z in L[v]:push(out,(*l,p),z)
    return out


def mat_list(a):
    return T.signs_dense(a.T)


class Frame:
    def __init__(self,boost=4):
        S.bind()
        s=S.Source()
        G,C=s.G,s.C
        E,Ei,proj=T.adapted(G)
        X=S.block_basis(E);Xi=S.block_basis(Ei)
        I0=G[0]@G[1]
        assert np.array_equal(I0@X%P,np.asarray([(-1 if i<16 else 1)*X[:,i]%P for i in range(32)]).T)
        self.X=X;self.Xi=Xi;self.a=Xi@(np.eye(32,dtype=np.int64)[:,16]+I*np.eye(32,dtype=np.int64)[:,18])%P
        self.C=X.T@C@X%P
        assert np.all(np.count_nonzero(self.C,axis=0)==1)
        self.boost=boost
        assert np.array_equal(C@G[0],np.eye(32,dtype=np.int64))
        self.Q=X.T@X%P
        assert np.all(np.count_nonzero(self.Q,axis=0)==1)
        assert np.array_equal((C@G[0])[16:,16:],np.eye(16,dtype=np.int64))
        assert np.array_equal((C@G[1])[16:,16:],-np.eye(16,dtype=np.int64))
        assert not any((C@g)[16:,16:].any() for g in G[2:])
        self.Qgamma=X.T@(C@G)@X%P
        self.qp=list(map(int,np.argmax(abs(self.Q),axis=0)))
        self.qs=[int(self.Q[self.qp[i],i]) for i in range(32)]
        self.roots={}
        for r in ROOTS+[-x for x in ROOTS]:
            for i,j in combinations(range(11),2):
                K=Xi@(G[i]@G[j])@X%P
                mat=np.array([[int(K[i,j]) if WW[i]-WW[j]==r else 0
                              for j in range(32)] for i in range(32)],dtype=np.int64)
                if mat.any():
                    u=int(mat[mat!=0][0])
                    self.roots[r]=mat*pow(u,-1,P)%P
                    break
            else:raise AssertionError(r)
        self.up=[mat_list(self.roots[r]) for r in ROOTS]
        self.down=[mat_list(self.roots[-r]) for r in ROOTS]
        # The generators are nonzero Fourier components of literal Lie
        # matrices under the archived Cartan, so their variance is fixed.
        self.E_bywt=defaultdict(list)
        nlo=(8-boost)//2
        lo=[(sum(1<<j for j in q),sum(WW[j] for j in q)) for q in combinations(RAD,nlo)]
        hi=[(sum(1<<j for j in q),sum(WW[j] for j in q)) for q in combinations(ACT,8-nlo)]
        for a,wa in lo:
            for b,wb in hi:
                self.E_bywt[wa+wb].append(a|b)
        self.R_bywt=defaultdict(list)
        for a,b,c in combinations_with_replacement(ACT if boost==4 else range(32),3):
            w=WW[a]+WW[b]+WW[c]
            sub=sum(1 if k>=16 else -1 for k in (a,b,c))
            for v in (ACT if boost-sub==1 else RAD if boost-sub==-1 else []):
                self.R_bywt[w+WW[v]].append((a,b,c,v))

    def trace(self,k):
        a,b,c,v=k
        t=(a,b,c)
        out={}
        for i,j in combinations(range(3),2):
            if self.boost==4:
                push(out,(0,t[3-i-j],v),self.Q[t[i],t[j]])
            else:
                for mu in range(11):push(out,(mu,t[3-i-j],v),self.Qgamma[mu,t[i],t[j]])
        return out

    def Rdual(self,k):
        l=k[:3]
        a,b,c=(self.qp[i] for i in l)
        j=k[-1];v=self.qp[j]
        f=prod(self.qs[i] for i in k)
        n=Counter(l)
        scale=f*prod(factorial(x) for x in n.values())*pow(6,-1,P)%P
        return (*sorted((a,b,c)),v),scale

    @lru_cache(None)
    def Ra(self,v):
        a=T.signs_dense(self.Xi.T)[v]
        b=[(i,int(x)) for i,x in enumerate(self.a) if x]
        out={}
        for x,y,z in product(b,repeat=3):
            l=tuple(sorted(w[0] for w in (x,y,z)))
            scale=x[1]*y[1]*z[1]
            for j,c in a:push(out,(*l,j),scale*c)
        return out

    @lru_cache(80)
    def Eadj(self,W):
        cols=T.signs_dense(self.Xi.T)
        # q0 at a is insertion of a before the seven theta test arguments.
        acc={1<<j:int(x) for j,x in enumerate(self.a) if x}
        for f in W:
            z={}
            for w,c in acc.items():
                for j,a in cols[f]:
                    if w>>j&1:continue
                    push(z,w|(1<<j),c*a*T.sign_insert(w,j))
            acc=z
        # Apply the exterior C pairing to the evaluation covector.
        tp=list(map(int,np.argmax(abs(self.C),axis=0)))
        ts=[int(self.C[tp[i],i]) for i in range(32)]
        ret={}
        for w,val in acc.items():
            u=0
            for i in T.subsets(w):
                j=tp[i];val=val*ts[i]%P*T.sign_insert(u,j);u|=1<<j
            push(ret,u,val)
        return ret


def highest(F, h, mult, right, root):
    w=ew(tuple(2*x for x in h))
    inds=(F.R_bywt if right else F.E_bywt)[w]
    act=sym_act if right else ext_act
    rows=defaultdict(dict)
    for i,k in enumerate(inds):
        for j,A in enumerate(F.up):
            for y,c in act(k,A).items():rows[j,y][i]=c
        if right:
            for y,c in F.trace(k).items():rows[5,y][i]=c
    name=("R" if right else "E")+"-"+"".join(map(str,h))
    src=root/f"{name}-highest.in"
    with src.open("w") as f:
        f.write(f"{len(inds)} {len(rows)} {mult}\n")
        for row in rows.values():
            f.write(f"{len(row)} "+" ".join(f"{i} {c}" for i,c in row.items())+"\n")
    sink=root/f"{name}-highest.out"
    with src.open("r") as f,sink.open("w") as g:
        subprocess.run([str(root/"solve")],stdin=f,stdout=g,text=True,check=True)
    h0,m,*sol=sink.read_text().splitlines()
    n,r,rank,entries,live,ops,largest,det=map(int,h0.split())
    assert n==len(inds) and r==len(rows) and n-rank==len(sol)==mult and det
    v=[list(map(int,k.split()))[1:] for k in sol]
    assert all(sum(x[i]*a for i,a in r.items())%P==0 for x in v for r in rows.values())
    vals=[{k:a for k,a in zip(inds,z) if a} for z in v]
    return vals,dict(weight_size=n,highest_multiplicity=mult,row_count=r,
                     rank=rank,minor=det,sparse_entries=entries,work=ops,
                     input_sha256=D.T.hfile(src),output_sha256=D.T.hfile(sink),
                     highest_supports=[len(x) for x in vals])


def descent(F,h,R,maxdim):
    w=ew(tuple(2*x for x in h))
    piv={}
    work=0;states=[];seen=defaultdict(list)
    def admit(w,r,parent,gen):
        nonlocal work
        if not r:return
        a=r.copy()
        pivs=piv.setdefault(w,{})
        while a:
            k=min(a);c=a[k]
            if k not in pivs:
                q=pow(c,-1,P)
                pivs[k]={k:a*q%P for k,a in a.items()}
                v=len(states);states.append((w,r,parent,gen))
                seen[w].append(v)
                if len(states)>maxdim:raise RuntimeError("R descendant dimension cap")
                return
            row=pivs[k]
            work+=len(row)
            if work>15000000:raise RuntimeError("R descendant elimination cap")
            for j,z in row.items():push(a,j,-c*z)
    admit(w,R,-1,-1)
    for j,(w,r,_,_) in enumerate(states):
        for gen in range(1,5):
            L=F.down[gen]
            q={}
            for k,v in r.items():
                for n,c in sym_act(k,L).items():push(q,n,c*v)
            admit(w-ROOTS[gen],q,j,gen)
    return states,seen,work


def block(F,info,root,labels,custom=None,collect=False):
    h=info["highest_weight"]
    mR,mE=info["polynomial_spectator_multiplicity"],info["exterior_multiplicity"]
    rr,rc=highest(F,h,mR,True,root)
    ee,ec=highest(F,h,mE,False,root)
    dimR=info["extremal_Levi_dimension_B4"]
    R=[];by=defaultdict(list);wcount=0;which=[]
    for i,vec in enumerate(rr):
        V,local,work=descent(F,h,vec,dimR)
        assert len(V)==dimR
        off=len(R)
        which.extend([i]*dimR)
        for w,ids in local.items():by[w].extend(k+off for k in ids)
        R.extend((w,f,parent+off if parent>=0 else -1,g) for w,f,parent,g in V)
        wcount+=work
    assert len(R)==mR*dimR
    work=0;ecmax=0;entry_peak=0;per_control=[]
    w0=F.boost
    assert all(sum(1 if i>=16 else -1 for i in k)==w0 for _,r,_,_ in R for k in r)
    def dual(w):return 2*w0-w
    @lru_cache(None)
    def inverse_pair(w):
        u=by[w];v=by[dual(w)]
        A=np.zeros((len(u),len(v)),dtype=np.int64)
        for i,a in enumerate(u):
            for k,c in R[a][1].items():
                g,d=F.Rdual(k)
                for j,b in enumerate(v):A[i,j]=(A[i,j]+c*d*R[b][1].get(g,0))%P
        q=T.inverse(A)
        return q.T
    @lru_cache(None)
    def reduce_R(v):
        q=F.Ra(v)
        res={}
        for w,u in by.items():
            A=[]
            for vj in by[dual(w)]:
                z=0
                for k,c in R[vj][1].items():
                    j,d=F.Rdual(k);z+=c*d*q.get(j,0)
                A.append(z%P)
            if any(A):
                val=inverse_pair(w)@np.asarray(A,dtype=np.int64)%P
                for j,z in zip(u,val):
                    if z:res[j]=int(z)
        return res
    # One visit per needed node in the lowering tree. A DFS retains only
    # ancestors of the current node, rather than memoizing every sibling.
    plan=[defaultdict(dict) for _ in range(mR)]
    data=custom if custom is not None else [((*word,u+16),((16,1),(18,I)) if v is None else ((v+16,1),))
                                            for word,u,v in labels]
    test=[F.Eadj(w) for w,_ in data]
    for k,(_,vlist) in enumerate(data):
        for v,c in vlist:
            for j,d in reduce_R(v).items():push(plan[which[j]][j],k,c*d)
    cols=[];support_witness=[]
    ca=F.C@F.a%P
    active_c=[(int(j),int(ca[j])) for j in np.flatnonzero(ca)]
    for i in range(mE):
        for r in range(mR):
            requested=plan[r]
            Rproject=defaultdict(dict)
            if collect:
                for v in (RAD if F.boost==2 else ACT):
                    for j,d in reduce_R(v).items():
                        if which[j]==r:Rproject[j][v]=d
            need=set(requested)
            need.update(Rproject)
            for j in list(need):
                while R[j][2]>=0:
                    j=R[j][2];need.add(j)
            tree=defaultdict(list)
            for j in sorted(need):tree[R[j][2]].append(j)
            col=[0]*len(data);visits=0;peak=0;largest=0
            image_read=defaultdict(dict)
            def visit(j,a,path):
                nonlocal work,visits,peak,largest
                assert a
                path+=len(a)
                if path>2000000:raise RuntimeError("E sparse retained entries cap")
                visits+=1;peak=max(peak,path);largest=max(largest,len(a))
                for k,c in requested.get(j,{}).items():
                    vee=test[k]
                    col[k]=(col[k]+c*sum(v*vee.get(q,0) for q,v in a.items()))%P
                if collect and j in Rproject:
                    q={}
                    for word,v in a.items():
                        for k,c in active_c:
                            if word>>k&1:
                                rest=word^(1<<k)
                                push(q,rest,v*c*T.sign_insert(rest,k))
                    for spec,z in Rproject[j].items():
                        rr=image_read[spec]
                        for k,c in q.items():push(rr,k,c*z)
                for n in tree[j]:
                    q={}
                    L=F.down[R[n][3]]
                    for word,v in a.items():
                        zz=ext_act(word,L)
                        work+=len(zz)
                        if work>15000000:
                            raise RuntimeError(f"E work cap: weight {h}, pair {(i,r)}, "
                                               f"visited {visits} of {len(need)} with {work} moves")
                        for u,z in zz.items():push(q,u,v*z)
                    visit(n,q,path)
            for j in tree[-1]:visit(j,ee[i],0)
            assert visits==len(need)
            ecmax=max(ecmax,visits);entry_peak=max(entry_peak,peak)
            per_control.append(dict(left_copy=i,right_copy=r,nonzero_chart_coordinates=sum(bool(x) for x in col),
                                    peak_path_entries=peak,image_descendants=visits,max_single_support=largest))
            cols.append(col)
            if collect:
                wit=None
                for v,rho in sorted(image_read.items()):
                    if rho:
                        k,z=sorted(rho.items())[0]
                        # A residual exterior coefficient in the C-dual
                        # chart gives a literal argument word with unit factors.
                        l=[]
                        for t in T.subsets(k):
                            opts=np.flatnonzero(F.C[t])
                            assert len(opts)==1
                            l.append(int(opts[0]))
                        sc=(-1)**sum(a>b for a,b in combinations(l,2))*prod(
                            int(F.C[t,u]) for t,u in zip(T.subsets(k),l))
                        wit=dict(spectator_raw_label=v,exterior_word_in_adapted_arguments=sorted(l),
                                 residual_in_paired_exterior_basis=z,literal_q0_value=z*sc%P)
                        assert wit["literal_q0_value"]
                        break
                support_witness.append(dict(nonzero_q0=wit is not None,witness=wit,
                    projected_spectators=sum(bool(v) for v in image_read.values()),
                    literal_contraction_entries=sum(len(v) for v in image_read.values())))
    return cols,dict(highest_exterior=ec,highest_polynomial_spectator=rc,
                    certified_B4_dimension=len(R),distinct_R_weight_slices=len(by),
                    R_descendant_elimination_work=wcount,computed_E_descendants_max=ecmax,
                    E_descendant_work=work,E_retained_sparse_entries_peak=entry_peak,
                    block_pair_checks=per_control,exhaustive_component_contraction_witness=support_witness)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--workdir",type=Path,required=True)
    ap.add_argument("--pilot",type=Path)
    ap.add_argument("--invisible",action="store_true")
    x=ap.parse_args()
    root=x.workdir;root.mkdir(parents=True,exist_ok=False)
    c=D.R.DIR/"p05_full32_metric_top_chart-20261203.json"
    assert D.T.hfile(c)==S.CHART
    b=inventory()
    print(json.dumps(b),file=__import__("sys").stderr,flush=True)
    labels=json.loads(c.read_text())["chart_rows"]
    F=Frame(2 if x.invisible else 4)
    subprocess.run(["clang++","-O3","-std=c++17",str(Path(__file__).with_name(
          "p05_full32_metric_top_chart.cpp")),"-o",str(root/"solve")],check=True)
    p=next(m for m in b if m["highest_weight"]==(2,2,0,0,0))
    out=dict(schema="p05-metric-B8-scalar-highest-block-v1",prime=P,sqrt_minus_one=I,
             bound_chart_sha256=S.CHART,common_inventory=b,matched_multiplicity_sum=12,
             zero_top_from_nonextremal_matches=2)
    if x.invisible:
        inv=[]
        for h0 in ((1,1,1,1,0),(1,1,1,0,0)):
            h=next(m for m in b if m["highest_weight"]==h0)
            cols,st=block(F,h,root,[],custom=[],collect=True)
            assert len(cols)==1
            inv.append(dict(weight=h0,stats=st))
            if st["exhaustive_component_contraction_witness"][0]["nonzero_q0"]:break
        out.update(invisible_q0_tests=inv,
                   zero_top_reason="Highest first weight 1 cannot act on the all-active lambda3 and spectator input of boost +4.")
        assert inv[-1]["stats"]["exhaustive_component_contraction_witness"][0]["nonzero_q0"],"No q0 image witness on the two lower types at this slice"
    elif not x.pilot:
        cols,stats=block(F,p,root,labels)
        assert len(cols)==1
        out.update(pilot_weight=p["highest_weight"],pilot_stats=stats,pilot_chart_column=cols[0])
    else:
        pi=json.loads(x.pilot.read_text())
        assert pi["pilot_weight"]==list(p["highest_weight"])
        assert pi["bound_chart_sha256"]==S.CHART and len(pi["pilot_chart_column"])==42
        out.update(bound_pilot_sha256=D.T.hfile(x.pilot),scalar_top_blocks=[])
        for j in b:
            h=j["highest_weight"]
            if not j["matched_pairs"] or h[0]!=2:continue
            if h==p["highest_weight"]:cols,stat=[pi["pilot_chart_column"]],pi["pilot_stats"]
            else:cols,stat=block(F,j,root,labels)
            out["scalar_top_blocks"].append(dict(highest_weight=h,columns=cols,stats=stat))
            D.T.report(f"matched block {h} sealed: {stat}")
            (root/"progress.json").write_text(json.dumps(out,indent=2)+"\n")
        mat=np.asarray([c for x in out["scalar_top_blocks"] for c in x["columns"]],dtype=np.int64).T
        assert mat.shape==(42,10)
        def minor(z):
            r,rs,cs,d=T.minor(z)
            return dict(rank=r,rows=rs,cols=cs,determinant=d)
        out["complete_scalar_top_minor"]=minor(mat)
        out["complete_scalar_J_minor"]=minor(mat[:7,:])
        known=D.R.DIR/"p05_full32_metric_b8_fierz_family-20261203.json"
        assert D.T.hfile(known)=="23921ab1bce32324377718cef38b473aca463696c1e2ccceed0c17756d664c82"
        fam=json.loads(known.read_text())
        B=np.asarray(fam["chart_M"],dtype=np.int64)
        r=np.asarray(fam["corrected_r"],dtype=np.int64)
        joint=np.column_stack((mat,B))
        from p05_full32_metric_b8_fierz_family import kernel_mod
        K=kernel_mod(joint[:7,:])
        L=joint@K%P
        out.update(bound_fierz_family_sha256=D.T.hfile(known),
            scalar_plus_trace_family_mod_minor=minor(np.column_stack((mat,B[:,:3]))),
            scalar_plus_family_mod_minor=minor(joint),scalar_plus_family_J_mod_minor=minor(joint[:7,:]),
            scalar_plus_family_augmented_mod_minor=minor(np.column_stack((joint,r))),
            scalar_plus_family_mod_joint_kernel=K.tolist(),
            scalar_plus_family_diagonal_preserving_mod_minor=minor(L),
            scalar_plus_family_diagonal_preserving_mod_augmented_minor=minor(np.column_stack((L,r))),
            characteristic_zero_scalar_top_upper_bound=8,
            characteristic_zero_combined_upper_bound=10,
            corrected_r=r.tolist(),scope="Full scalar isotype modulo a good prime; characteristic-zero conclusions require the stated independent upper bounds.")
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    main()
