#!/usr/bin/env python3
"""Open-orbit coordinates for the genuine one-quadric closed metric top."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from random import Random
import json
import subprocess

import numpy as np

import p05_full32_nonminimal_metric_n33_ind as D

P,I = 65521,24297
TORUS=((3,9),(4,6),(5,7),(8,10))
SIGN=list(product((1,-1),repeat=4))
WGT=[(a+b,a-c,d) for a,b,c,d in SIGN]
WITNESS=((1,2,3,4,7,14),15,0)
FILES={
    "filtration_characters":"4c4de4b1184baaf9cfbfa3a3e8a3179770290acf80c586610d79d6bee3b7e1c2",
    "global_top_two_seeds":"a5a0c4db53793c66c2825d665a1825a0e089e6e018d22a36f2981199eab1e776",
}


def unit(v):
    return v.numerator*pow(v.denominator,-1,P)%P


def mod(v):
    x,y=v
    return (unit(x)+I*unit(y))%P


def exact_kernel(a):
    def mul(x,y):
        u,v=x;c,d=y
        return u*c-v*d,u*d+v*c
    def sub(x,y):
        return x[0]-y[0],x[1]-y[1]
    z=(Fraction(0),Fraction(0))
    one=(Fraction(1),Fraction(0))
    A=[[tuple(map(Fraction,x)) for x in r] for r in a]
    r=0;piv=[]
    for j in range(len(A[0])):
        k=next((k for k in range(r,len(A)) if A[k][j]!=z),None)
        if k is None:continue
        A[k],A[r]=A[r],A[k]
        u,v=A[r][j]
        norm=u*u+v*v
        A[r]=[mul(t,(u/norm,-v/norm)) for t in A[r]]
        for k in range(len(A)):
            if k==r or A[k][j]==z:continue
            c=A[k][j]
            A[k]=[sub(x,mul(c,y)) for x,y in zip(A[k],A[r])]
        r+=1;piv.append(j)
        if r==len(A):break
    out=[]
    for j in range(len(A[0])):
        if j in piv:continue
        v=[z]*len(A[0]);v[j]=one
        for i,k in enumerate(piv):v[k]=sub(z,A[i][j])
        for row in a:
            s=z
            for x,y in zip(row,v):s=sub(s,mul(x,y))
            assert s==z
        out.append(v)
    return out


def minor(X):
    A=np.asarray(X,dtype=np.int64).copy()%P
    r=0
    idx=list(range(A.shape[0])); cols=[]
    det=1
    for j in range(A.shape[1]):
        piv=np.flatnonzero(A[r:,j])
        if not len(piv):
            continue
        k=r+int(piv[0])
        A[[r,k]]=A[[k,r]];idx[r],idx[k]=idx[k],idx[r]
        v=int(A[r,j]);det=det*v%P
        A[r]=A[r]*pow(v,-1,P)%P
        A[r+1:]=(A[r+1:]-A[r+1:,j,None]*A[r])%P
        r+=1;cols.append(j)
        if r==len(A):
            break
    return r,idx[:r],cols,det


def inverse(X):
    n=len(X)
    A=np.column_stack([X,np.eye(n,dtype=np.int64)])%P
    for j in range(n):
        k=j+int(np.flatnonzero(A[j:,j])[0]);A[[j,k]]=A[[k,j]]
        u=pow(int(A[j,j]),-1,P);A[j]=A[j]*u%P
        c=A[:,j].copy();c[j]=0
        A=(A-c[:,None]*A[j])%P
    y=A[:,n:]
    assert np.array_equal(X@y%P,np.eye(n,dtype=int))
    return y


def adapted(G):
    generators=[G[i]@G[j] for i,j in TORUS]
    eyes=np.eye(16,dtype=np.int64)
    src=[]; inv=[]; columns=[]
    for b in (0,16):
        J=[M[b:b+16,b:b+16] for M in generators]
        e=[]; where=[]
        for eps in SIGN:
            M=eyes.copy()
            for h,X in zip(eps,J):
                M=((eyes-I*h*X)@M)%P
            j=next(i for i in range(16) if M[:,i].any())
            col=M[:,j]
            assert all(np.array_equal(X@col%P,(I*h)*col%P) for X,h in zip(J,eps))
            e.append(col);where.append(j)
        E=np.array(e).T
        src.append(E);inv.append(inverse(E));columns.append(where)
    return src,inv,columns


def stab(G,a):
    pairs=list(combinations(range(2,11),2))
    X=np.array([G[i]@G[j] for i,j in pairs])
    A=X[:,16:,16:]@a
    r,rr,cc,det=minor(A.T)
    assert r==15
    # Q(i)-literal stabilizer. Its Gaussian coefficients have unit reduction.
    B=[[(int(X[j,16+k,16]),int(X[j,16+k,18]))
                 for j in range(36)] for k in range(16)]
    ns=exact_kernel(B)
    assert len(ns)==21
    S=np.array([[mod(q) for q in row] for row in ns],dtype=np.int64)
    M=(S@X.reshape(36,-1)).reshape(21,32,32)%P
    assert not (M[:,16:,16:]@a%P).any()
    # The three line torus generators would preserve the phase e^{4i theta}.
    J=[G[i]@G[j] for i,j in TORUS]
    for Z,t in zip((J[0]+J[1],J[0]-J[2],J[3]),(0,0,-I)):
        assert np.array_equal(Z[16:,16:]@a%P,t*a%P)
    return M,dict(generator_pairs=pairs,stabilizer_coefficients_gaussian=[[[str(x),str(y)] for x,y in q] for q in ns],
                  orbit_tangent_rank=r,tangent_row_indices=rr,tangent_column_indices=cc,tangent_minor=det)


def subsets(m):
    while m:
        b=m&-m
        yield b.bit_length()-1
        m^=b


def sign_insert(m,j):
    return -1 if (m>>j).bit_count()%2 else 1


def signs_dense(x):
    return [[(i,int(v)) for i,v in enumerate(l) if v] for l in x]


def chart_space():
    by=defaultdict(list)
    for u,v in product(range(16),repeat=2):
        a,b,c=WGT[u];d,e,f=WGT[v]
        by[-a-d,-b-e,4-c-f].append((u,v))
    idx=[]
    for word in combinations(range(16),6):
        w=tuple(sum(WGT[j][i] for j in word) for i in range(3))
        mask=sum(1<<j for j in word)
        idx.extend((mask,u,v) for u,v in by[w])
    assert len(idx)==11176
    return idx


def relative_stab(stabs,Es,Einv):
    g=defaultdict(list)
    for X in stabs:
        parts=defaultdict(lambda:np.zeros((2,16,16),dtype=np.int64))
        for k in range(2):
            s=16*k
            c=Einv[k]@X[s:s+16,s:s+16]@Es[k]%P
            for i,j in zip(*np.nonzero(c)):
                w=tuple(x-y for x,y in zip(WGT[i],WGT[j]))
                parts[w][k,i,j]=c[i,j]
        for w,v in parts.items():g[w].append(v)
    selected=[];dims={}
    for w,cols in sorted(g.items()):
        span=[]
        for v in sorted(cols,key=np.count_nonzero):
            row=v.ravel()
            if minor([*span,row])[0]>len(span):
                span.append(row);selected.append(v)
        dims[str(w)]=len(span)
    assert len(selected)==21
    return selected,dims


def emit(root, basis, stabs, Es, Einv, a):
    aval=Einv[1]@a%P
    marker=root/"sparse-rows.txt"
    nrows=0
    nentries=0
    counters=[]
    with marker.open("w") as out:
        def write(rows):
            nonlocal nrows,nentries
            for k in sorted(rows):
                u=[(i,x%P) for i,x in sorted(rows[k].items()) if x%P]
                if u:
                    out.write(f"{len(u)} "+" ".join(f"{i} {c}" for i,c in u)+"\n")
                    nrows+=1;nentries+=len(u)

        cl=defaultdict(lambda:defaultdict(int))
        for i,(m,u,v) in enumerate(basis):
            if aval[u]:cl[m,v][i]=int(aval[u])
        write(cl)
        nclosure=nrows
        stabs,rel_dims=relative_stab(stabs,Es,Einv)
        for X in stabs:
            last=nrows
            # Source coefficient j contributes to evaluation on input i with matrix X[j,i].
            rad=signs_dense(X[0])
            act=signs_dense(X[1])
            rows=defaultdict(lambda:defaultdict(int))
            @lru_cache(None)
            def ext(m):
                a=defaultdict(int)
                for j in subsets(m):
                    rest=m^(1<<j)
                    s=sign_insert(rest,j)
                    for k,v in rad[j]:
                        b=1<<k
                        if rest&b:continue
                        a[rest|b]+=s*sign_insert(rest,k)*v
                return [(k,x%P) for k,x in a.items() if x%P]
            for i,(m,u,v) in enumerate(basis):
                for q,x in ext(m):rows[q,u,v][i]+=x
                for q,x in act[u]:rows[m,q,v][i]+=x
                for q,x in act[v]:rows[m,u,q][i]+=x
            write(rows)
            counters.append(nrows-last)
            ext.cache_clear()
    return marker, nrows, dict(number_of_rows=nrows,sparse_entries=nentries,closure_rows=nclosure,
                               stabilizer_row_counts=counters,stabilizer_relative_weight_dimensions=rel_dims)


def solve(root, marker, nrows, n, reuse=None):
    exe=root/"solve"
    if reuse is None:
        subprocess.run(["clang++","-O3","-std=c++17",str(Path(__file__).with_suffix(".cpp")),
                        "-o",str(exe)],check=True)
    raw=root/"elimination-input.txt"
    with raw.open("wb") as f,marker.open("rb") as g:
        f.write(f"{n} {nrows} 42\n".encode())
        import shutil
        shutil.copyfileobj(g,f)
    std=root/"kernel.txt"
    if reuse is None:
        with raw.open("r") as f,std.open("w") as g:
            subprocess.run([str(exe)],stdin=f,stdout=g,text=True,check=True)
    else:
        assert D.T.hfile(raw)==D.T.hfile(reuse/"elimination-input.txt")=="261a26d23179843416aae615c0c1f868adef7bee9c6dfd3aee3f9e045ccda6a0"
        assert D.T.hfile(reuse/"kernel.txt")=="07873a865d472d61a51b8aeea25f2ae50e2a725682a7e3a37d27fd72ff51ebaa"
        std.write_bytes((reuse/"kernel.txt").read_bytes())
    h, mm,*rows=std.read_text().splitlines()
    dim,m,rk,entries,live,work,largest,det=map(int,h.split())
    assert dim==n and m==nrows and dim-rk==len(rows)==42 and det
    zz=np.array([list(map(int,x.split())) for x in rows],dtype=np.int64)
    free=zz[:,0]
    K=zz[:,1:].T.copy()
    assert np.array_equal(K[free,:],np.eye(42,dtype=np.int64))
    # Verify every literal constrained row on all 42 independently returned columns.
    with marker.open() as f:
        for row in f:
            s=np.fromstring(row,sep=" ",dtype=np.int64)
            assert len(s)==1+2*s[0]
            assert not ((s[2::2]@K[s[1::2],:])%P).any()
    piv=np.fromstring(mm,sep=" ",dtype=np.int64).reshape(-1,2)
    assert len(piv)==rk and len(set(piv[:,0]))==len(set(piv[:,1]))==rk
    return K,dict(rank=rk,nullity=42,input_sha256=D.T.hfile(raw),kernel_sha256=D.T.hfile(std),
                  minor_determinant_mod_prime=det,
                  pivot_row_column_table_sha256=D.sha256(mm.encode()).hexdigest(),
                  free_indices=free.tolist(),sparse_entries=entries,
                  stored_pivot_entries=live,elimination_work=work,max_intermediate_row=largest)


def coordinate_rows(idx,K,Einv,a):
    where={x:i for i,x in enumerate(idx)}
    axes=[signs_dense(E.T) for E in Einv]
    vdiag=[(i,int(x)) for i,x in enumerate(Einv[1]@a%P) if x]
    @lru_cache(512)
    def ext(word):
        z={0:1}
        for j in word:
            u=defaultdict(int)
            for m,x in z.items():
                for b,y in axes[0][j]:
                    if not (m>>b&1):u[m|1<<b]+=sign_insert(m,b)*x*y
            z={k:c%P for k,c in u.items() if c%P}
        return z

    def raw(label):
        word,u,v=label
        which=vdiag if v is None else axes[1][v]
        coords=[];coefs=[]
        for m,x in ext(word).items():
            for k,y in axes[1][u]:
                for l,z in which:
                    j=where.get((m,k,l))
                    if j is not None:
                        coords.append(j);coefs.append(x*y*z%P)
        if not coords:return np.zeros(42,dtype=np.int64)
        return np.asarray(coefs,dtype=np.int64)@K[coords,:]%P

    J=defaultdict(lambda:np.zeros(42,dtype=np.int64))
    for j,(m,u,v) in enumerate(idx):
        J[m,u]+=int((Einv[1]@a%P)[v])*K[j]
    diag_rank=minor(np.array(list(J.values())))[0]
    assert diag_rank==7
    rng=Random(529)
    labels=[];m=[]

    def add(k):
        v=raw(k)
        if v.any() and minor([*m,v])[0]>len(m):
            labels.append(k);m.append(v)

    add((WITNESS[0],WITNESS[1],None))
    for _ in range(4000):
        if len(m)==7:break
        add((tuple(sorted(rng.sample(range(16),6))),rng.randrange(16),None))
    assert len(m)==7
    add(WITNESS)
    assert len(m)==8
    for _ in range(6000):
        if len(m)==42:break
        add((tuple(sorted(rng.sample(range(16),6))),rng.randrange(16),rng.randrange(16)))
    r,rr,cc,d=minor(m)
    assert r==42 and len(rr)==len(cc)==42
    return labels,np.asarray(m,dtype=np.int64),dict(diagonal_rank=diag_rank,chart_rank=r,chart_pivot_determinant=d,
                                                    chart_row_pivots=rr,chart_column_pivots=cc)


def source_rows(root,labels,C):
    from p05_full32_nonminimal_metric_frame_contraction import evaluator as reference
    lam={16:1,18:I}
    lp=[[(w,pow(I,w.count(18),P)) for w in combinations_with_replacement(lam,k)] for k in (3,4)]
    channels=[]
    def push(out,k,c):
        out[k]=(out[k]+c)%P
    for word,u,v in labels:
        top=(*word,u+16)
        f,b=defaultdict(int),defaultdict(int)
        for spec,sc in (lam.items() if v is None else [(v+16,1)]):
            for i,j in enumerate(top):
                w=top[:i]+top[i+1:]
                for l,q in lp[1]:
                    push(f,(w,l),-sc*((-1)**i)*int(C[spec,j])*q)
            for j,av in lam.items():
                if j in top:continue
                aug=tuple(sorted((*top,j)));pos=aug.index(j)
                for h,k in enumerate(aug):
                    for ll,t in enumerate(aug[h+1:],h+1):
                        z=int(C[k,t])
                        if not z:continue
                        w=tuple(y for y in aug if y not in (k,t))
                        si=sc*av*(-1)**(pos+h+ll-1)*z
                        for l,q in lp[0]:
                            push(b,(w,tuple(sorted((*l,spec)))),si*q*(1+l.count(spec)))
        channels.append(({k:v for k,v in f.items() if v},{k:v for k,v in b.items() if v}))
    # Independent check isolating the underlying raw q0F contraction on the
    # only K pair that contributes to the eventual discrepant diagonal row.
    bad_word=(1,4,5,12,15)
    q0_reads=[{((*bad_word,j),l):q for l,q in lp[1]} for j in lam]
    req=sorted(set().union(*(q for c in channels for q in c),*q0_reads),
               key=lambda k:D.T.enc(k[0]+k[1]))
    s=root/"source-cofactor-input.bin"
    s.write_bytes(b"".join(D.T.ITEM.pack(D.T.enc(w+l),1) for w,l in req))
    exe=Path("/tmp/p05_n42_reversal_20261203/cofactor")
    mat=Path("/tmp/p05_n31_stream_20261203/cofactor-matrices.txt")
    assert D.T.hfile(mat)==D.MATRIX_HASH
    y=subprocess.run([str(exe),str(mat),str(s),"1"],capture_output=True,text=True,check=True).stdout
    lines=y.splitlines()
    val={}
    n=0
    for line,(w,l) in zip(lines[:-1],req):
        tag,k,j,lo,hi,z,c=line.split()
        k,j,lo,hi,z=map(int,(k,j,lo,hi,z))
        assert tag=="range" and (k,j)==(n,n+1) and lo==hi==D.T.enc(w+l)
        val[w,l]=z;n+=1
    assert n==len(req) and int(lines[-1].split()[1])==n
    def val_r(q):return sum(c*val[k] for k,c in q.items())%P
    triples=[]
    for f,b in channels:
        x,y=val_r(f),-val_r(b)*pow(4,-1,P)%P
        triples.append([x,y,(x-y)%P])
    assert triples[7]==[11126,20726,55921],triples[7]
    assert labels[6]==((1,4,5,8,12,15),9,None)
    top=(*labels[6][0],labels[6][1]+16)
    pairs=[(i,j) for i,j in combinations(top,2) if C[i,j]]
    assert pairs==[(8,25)] and C[8,25]==1
    check=reference()
    vv=[val_r(q) for q in q0_reads]
    assert [int(check(q)[0][1]) for q in q0_reads]==vv==[24069,32374]
    q0F=(vv[0]+I*vv[1])%P
    assert q0F==35542 and triples[6][2]==(-q0F)%P==29979
    # For v=e17 the wedge Θ(v) adds theta 0. Pick another literal partner
    # if the frame changes; here C labels are pinned by the source receipt.
    col=next(j for j in range(16) if all(C[j+16,k]==0 for k in bad_word))
    j=next(k for k in range(32) if C[col+16,k])
    assert j<16 and j not in bad_word
    q0r=(-1)**sum(k<j for k in bad_word)*int(C[col+16,j])*q0F%P
    assert q0r
    return triples,dict(requests=n,input_sha256=D.T.hfile(s),
                        archived_metric_scale_mod_prime=(-pow(16,-1,P))%P,
                        q0F_obstruction=dict(five_radical_word=bad_word,
                           F_with_theta_16_18=vv,value_raw=q0F,independent_integer_reference_agrees=True,
                           bad_diagonal_row=6,diagonal_value_raw=triples[6][2],
                           q0r_spectator_label=col+16,q0r_six_radical_word=sorted((*bad_word,j)),
                           q0r_raw=q0r))


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--workdir",required=True,type=Path)
    ap.add_argument("--reuse-kernel",type=Path)
    opt=ap.parse_args()
    root=opt.workdir
    root.mkdir(parents=True,exist_ok=False)
    path=D.R.DIR/"p05_full32_nonminimal_metric_filtration_characters-20261203.json"
    assert D.T.hfile(path)==FILES["filtration_characters"]
    assert D.T.hfile(D.R.DIR/"p05_full32_nonminimal_metric_global_top_two_seeds-20261203.json")==FILES["global_top_two_seeds"]
    b=json.loads(path.read_text())
    assert b["active_q0_closed_compact_top_size"]==42
    folder,fn="h_spinor_1760_physical_join_v1","device_report.json.basis.bin"
    A=D.A
    assert D.T.hfile(A.R/folder/fn)==A.BINDS[f"{folder}/{fn}"]
    for k,h in A.BINDS.items():
        if "susy_euler_polynomial" not in k:assert D.T.hfile(A.R/k)==h
    G=A.load(folder,16392,(11,32,32),"i1",b"H1760MJ1",fn).astype(np.int64)
    C=A.load(folder,16392+11264,(32,32),"i1",b"H1760MJ1",fn).astype(np.int64)
    a=np.eye(16,dtype=np.int64)[:,0]+I*np.eye(16,dtype=np.int64)[:,2]
    assert np.array_equal((C@(G[0]-G[1]))[16:,16:],2*np.eye(16,dtype=int))
    assert int(a@a)%P==0 and I*I%P==P-1
    E,Einv,piv=adapted(G)
    L,orbit=stab(G,a)
    idx=chart_space()
    marker,n,profiles=emit(root,idx,L,E,Einv,a)
    D.T.report(str(profiles))
    K,rank=solve(root,marker,n,len(idx),opt.reuse_kernel)
    D.T.report(str(rank))
    labels,M,chart=coordinate_rows(idx,K,Einv,a)
    triples,evaluator=source_rows(root,labels,C)
    print(json.dumps(dict(schema="p05-full32-metric-closed-top-open-orbit-chart-v1",
           characteristic_zero_dimension=42,character_certificate_sha256=FILES["filtration_characters"],
           prime=P,sqrt_minus_1=I,open_point="e16+i e18",torus_pairs=TORUS,
           basis_projector_columns=piv,adapted_to_literal_mod_prime=[m.tolist() for m in E],
           orbit=orbit,profile=profiles,rank_certificate=rank,chart_certificate=chart,
           chart_label_convention="(six 0-based radical labels, active theta label minus 16, spectator label minus 16 or null for a)",
           chart_rows=labels,chart_on_free_basis=M.tolist(),
           raw_target_diagonal_candidate_residual=triples,
           raw_literal_residual_not_closed=True,raw_literal_residual_J_nonzero=True,
           archived_metric_scale_residual=[t[2]*evaluator["archived_metric_scale_mod_prime"]%P
                                           for t in triples],
           literal_cofactor_control=evaluator),indent=2))


if __name__=="__main__":
    main()
