#!/usr/bin/env python3
"""Exact unreduced S0 highest-coefficient residuals across the whole normal line."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import lcm,prod
from pathlib import Path
from hashlib import sha256
import json
import numpy as np

from stage_selected_normal_spin9_frames import plus,neg,add,exterior_step,coords,mod,sh,P
from solve_selected_normal_spin9_highest import decode
from stage_frozen_Maxwell_top_intertwiners import gamma_matrices
from stage_frozen_Maxwell_B5_endpoint import dual
from evaluate_frozen_null_next_frame_potentials import action
from seal_frozen_null_right_charge_bridges import rref
from reconstruct_frozen_Maxwell_degree31 import gaussian_solve
from sparse_exact_kernel import sparse_eliminate


def labels(m):
    m=int(m)
    while m:
        b=m&-m;yield b.bit_length()-1;m^=b


def qpair(x):
    u=complex(x)
    return (Q(u.real),Q(u.imag))


def gpairs(m):
    return [qpair(x) for x in m]


def sg(m,a):
    return (-1)**((m&((1<<a)-1)).bit_count())


def wedge(A,B):
    out={}
    for a,x in A.items():
        for b,y in B.items():
            if a&b:continue
            s=(-1)**sum((b&((1<<j)-1)).bit_count() for j in labels(a))
            add(out,a|b,x*y*s)
    return out


def ext_step(x,S):
    out={}
    for m,z in x.items():
        for n,c in exterior_step(m,S):
            add(out,n,c*z)
    return out


def scaled_roots(sr,hr,vr):
    SS=[];HH=[];VV=[]
    for a,b,c in zip(sr,hr,vr,strict=True):
        rr=[x[1] for x in (a,b,c)]
        d=lcm(*(v.denominator for u in rr for q in u for v in q.values()))
        for t,w in zip((SS,HH,VV),rr,strict=True):
            t.append([{i:int(v*d) for i,v in col.items()} for col in w])
    return SS,HH,VV


def donor(k,vw,vr,V):
    allm=[sum(1<<j for j in q) for q in combinations(range(9),k)]
    weights={m:tuple(map(sum,zip(*(vw[j] for j in labels(m)),strict=True))) for m in allm}
    high=sum(1<<(2*i+1) for i in range(k))
    bases=[{high:1}]; edges=[None]
    group=defaultdict(list);group[weights[high]].append(0)
    done=0
    while done<len(bases):
        for i,E in enumerate(vr):
            B=ext_step(bases[done],E)
            if not B:continue
            w=weights[next(iter(B))]
            assert all(weights[m]==w for m in B)
            sel=group[w]
            vals=[bases[j] for j in sel]+[B]
            ids=sorted(set().union(*(v.keys() for v in vals)))
            vec=np.array([[v.get(j,0)%P for j in ids] for v in vals],dtype=np.int64)
            if len(rref(vec,P)[1])!=len(vals):continue
            sel.append(len(bases));bases.append(B);edges.append((done,i))
        done+=1
    assert len(bases)==len(allm)
    # Dual exterior form basis via literal invariant (not Hermitian) metric.
    QV=V.T@V
    mate=[]
    for z in QV:
        j,=np.flatnonzero(z)
        assert z[j] in (1,2)
        mate.append((int(j),int(z[j].real)))
    res={}
    for m in allm:
        j=[mate[i] for i in labels(m)]
        us=[i for i,_ in j];p=sum(1<<v for v in us)
        scale=(-1)**sum(a>b for a,b in combinations(us,2))*prod(v for i,v in j)
        sel=group[weights[p]]
        a=np.array([[bases[h].get(n,0) for h in sel] for n in allm],dtype=np.complex128)
        # Solve for the single coefficient at p, scale by the exterior metric.
        coeff=coords([a[:,u] for u in range(len(sel))],np.array([int(n==p) for n in allm]))
        res[m]=[(u,c/scale) for u,c in zip(sel,coeff,strict=True) if c]
    d=lcm(*(p.denominator for c in res.values() for _,p in c))
    return edges,{k:[(i,int(x*d)) for i,x in v] for k,v in res.items()},d


def receiver(x,S,H):
    z={}
    for (m,h),v in x.items():
        for r,c in exterior_step(m,S):add(z,(r,h),v*c)
        for f,c in H[h].items():add(z,(m,f),v*c)
    return z


def action_bank(SA,H,sw,hw):
    op=[]
    for i in range(16):
        dst,re,im=action((i,));u=np.empty_like(H)
        u[dst]=((re+1j*im)[:,None])*H
        op.append(u)
    slot=defaultdict(list)
    for i,w in enumerate(hw):slot[w].append(i)
    left={}
    for w,jj in slot.items():
        X=H[:,jj]; pp=rref(mod(X).T,P)[1]
        assert len(pp)==len(jj)
        S=[gpairs(X[u]) for u in pp]
        I=np.empty((len(jj),len(jj)),dtype=object)
        for i in range(len(jj)):
            x=matrix_col(gaussian_solve(S,[(1 if j==i else 0,0) for j in range(len(jj))]))
            I[:,i]=x
        left[w]=(jj,pp,I)
    res=[]
    for a in range(16):
        Y=sum(SA[i,a]*op[i] for i in range(16) if SA[i,a])
        z=[]
        for h,w in enumerate(hw):
            v=Y[:,h]
            if not v.any():z.append([]); continue
            ww=plus(w,sw[a]);jj,pp,I=left[ww]
            c=[(sum((qpair(v[u])[0]*t[0]-qpair(v[u])[1]*t[1] for u,t in zip(pp,I[j],strict=True)),Q(0)),
                sum((qpair(v[u])[0]*t[1]+qpair(v[u])[1]*t[0] for u,t in zip(pp,I[j],strict=True)),Q(0)))
               for j in range(len(jj))]
            d=lcm(*(u.denominator for x in c for u in x))
            a0=np.array([int(x*d)+1j*int(y*d) for x,y in c])
            assert np.max(np.abs(a0),initial=0)*len(jj)*np.max(np.abs(H),initial=0)<2**50
            assert np.array_equal(H[:,jj]@a0,d*v)
            z.append([(j,x,y) for j,(x,y) in zip(jj,c,strict=True) if x or y])
        res.append(z)
    d=lcm(*(u.denominator for zz in res for ss in zz for _,x,y in ss for u in (x,y)))
    return [[[(j,int(x*d),int(y*d)) for j,x,y in v] for v in u] for u in res],d


def matrix_col(v):
    c=np.empty(len(v),dtype=object)
    for j,x in enumerate(v):c[j]=x
    return c


def route_bank(G,C,SA,S,V,sw,all_components=False):
    A=np.block([[SA,np.zeros_like(S)],[np.zeros_like(S),S]])
    assert np.array_equal(dual(A)@A,np.eye(32))
    dualA=dual(A); s=sw.index((1,1,1,1))
    output_rows=list(range(32)) if all_components else [s,s+16]
    B={2:{},3:{}}
    powG={}
    Vcols=[{1<<(i+2):V[i,j] for i in np.flatnonzero(V[:,j])} for j in range(9)]
    PZ=[{1:1,2:1},{1:1,2:-1}]
    for k in (2,3):
        for q in combinations(range(9),k):
            m=sum(1<<j for j in q)
            X={0:1}
            for j in q:X=wedge(X,Vcols[j])
            if k==2:X=wedge(PZ[1],X)
            info=[]
            for i,p in enumerate(PZ):
                Y=wedge(p,X)
                T=np.zeros((32,32),dtype=np.complex128)
                for h,z in Y.items():
                    assert h.bit_count()==4
                    if h not in powG:
                        P0=np.eye(32,dtype=np.complex128)
                        for j in labels(h):P0=P0@G[j]
                        powG[h]=P0@C
                    T+=z*powG[h]
                R=dualA@T@dualA.T
                for t,k0 in enumerate(output_rows):
                    for a in np.flatnonzero(R[k0]):
                        x,y=qpair(R[k0,a])
                        info.append((i,t,int(a),x,y))
            B[k][m]=info
    d=lcm(*(u.denominator for by in B.values() for row in by.values() for i,t,a,x,y in row for u in (x,y)))
    return {k:{m:[(i,t,a,int(x*d),int(y*d)) for i,t,a,x,y in xs] for m,xs in g.items()} for k,g in B.items()},d


def run(results,root,out,verify_from=None):
    from verify_frozen_physical_A3_socle_head import paths
    f=paths(results)['clifford']
    cl=json.loads(f.read_text());G=gamma_matrices(cl)
    C=np.zeros((32,32),dtype=np.int64)
    for j,(i,z) in enumerate(cl['C_inverse_columns']):C[i,j]=z
    D=json.loads((root/'literal-bases.json').read_text())
    q=root/'normal-bases.npz';assert sh(q)==D['bases_sha256']
    x=np.load(q); H,S,V=(x[k] for k in ('H','S','V'))
    SA=G[0,:16,16:]@S
    sw,vw,hw=([tuple(map(int,w)) for w in x[k]] for k in ('sw','vw','hw'))
    sr,hr,vr=(decode(D,k) for k in ('radical','active','vector'))
    rs,hs,vs=scaled_roots(sr,hr,vr)
    donor_data={k:donor(k,vw,vs,V) for k in (2,3)}
    active,ad=action_bank(SA,H,sw,hw)
    W0={}
    if verify_from:
        J0=json.loads(verify_from.read_text())
        assert J0['character_frame_sha256']==sh(root/'literal-bases.json')
        assert J0['fixture_sha256']==sh(f)
        W0={i:(Q(a),Q(b)) for i,a,b in J0['witness']}
        assert W0[0]==(1,0)
        wd=lcm(*(v.denominator for x in W0.values() for v in x))
        W0={i:(int(a*wd),int(b*wd)) for i,(a,b) in W0.items()}
    route,rd=route_bank(G,C,SA,S,V,sw,all_components=bool(verify_from))
    assert np.array_equal(S.T@S,(S.T@S).round()) and not (S.T@S).imag.any()
    rdot=(S.T@S).real.astype(np.int64)
    rad=[]
    for a in range(16):
        j,=np.flatnonzero(rdot[a])
        rad.append((int(j),int(rdot[a,j])))
    # Each coefficient is an exact numerator. ad normalizes the active
    # action against the integral radical action.
    results_list=[]; bigrows=defaultdict(dict); stage=[]; full={}; coverage=set()
    for f0 in sorted((root/'highest').glob('*.json'),key=lambda x:(int(x.stem[1:]),x.stem[0])):
        y=json.loads(f0.read_text()); k=y['transverse_form_degree'];j=y['normal_degree'];r=y['radical']
        edges,forms,dd=donor_data[k]
        for q0,ker in enumerate(y['kernel']):
            den=lcm(*(b for m,h,a,b in ker))
            idx=len(results_list)
            results_list.append([j,k,r,q0,dd,den])
            if verify_from and idx not in W0:continue
            G0={(m,h):a*(den//b) for m,h,a,b in ker}
            mem=[G0]
            for a,b in edges[1:]:mem.append(receiver(mem[a],rs[b],hs[b]))
            assert all(mem)
            U={}
            for m,op in route[k].items():
                if not op:continue
                xx={}
                for ind,c in forms[m]:
                    for u,v in mem[ind].items():add(xx,u,c*v)
                for (mm,h),c in xx.items():
                    for i,t,a,b,im in op:
                        if a<16:
                            e= -c if r%2 else c
                            for hh,u,v in active[a][h]:
                                w=(j+i,t,mm,hh)
                                add(U,(0,w),e*(b*u-im*v))
                                add(U,(1,w),e*(b*v+im*u))
                        else:
                            a-=16;p,z=rad[a]
                            if not mm>>a&1:
                                w=(j+i,t,mm|(1<<a),h)
                                cc=c*sg(mm,a)*ad
                                add(U,(0,w),cc*b);add(U,(1,w),cc*im)
                            if mm>>p&1:
                                w=(j+i+1,t,mm^(1<<p),h)
                                cc=c*z*sg(mm,p)*ad
                                add(U,(0,w),cc*b);add(U,(1,w),cc*im)
            if verify_from:
                re,im=W0[idx]
                for (phase,w),c in U.items():
                    coverage.add(w)
                    add(full,(phase,w),re*c)
                    add(full,(1-phase,w),(im if phase==0 else -im)*c)
            else:
                for (phase,w),c in U.items():
                    bigrows[phase,w][idx]=c
            stage.append(dict(label=[j,k,r,q0],entries=len(U),max_numerator=max(map(abs,U.values()),default=0)))
        print(f0.stem,len(y['kernel']),flush=True)
    n=len(results_list)
    assert n==81 and results_list[0][:4]==[0,3,16,0]
    if verify_from:
        assert results_list==J0['basis_map']
        ys=sorted(set(w[1] for w in coverage))
        assert ys==list(range(32)), ys
        assert not full, f'nonzero full spinor residuals: {len(full)}'
        out.mkdir(parents=True,exist_ok=True)
        J=dict(schema='11d-selected-S0-full-spinor-residual-v1',witness_sha256=sh(verify_from),
            witness_terms=len(W0),spinor_components=len(ys),union_gaussian_rows=len(coverage),
            orders=sorted(set(w[0] for w in coverage)),exact_nonzero_rows=len(full),
            highest_frame_sha256={p.name:sh(p) for p in sorted((root/'highest').glob('*.json'))})
        (out/'full-spinor-residual.json').write_text(json.dumps(J,sort_keys=True,indent=2)+'\n')
        print('all 32 spinor components verified',J['union_gaussian_rows'],J['orders'],flush=True)
        return
    keys=sorted(set(w for typ,w in bigrows))
    rows=[]
    shell_rows=0
    for w in keys:
        a=bigrows.get((0,w),{});b=bigrows.get((1,w),{})
        if w[0]==0:shell_rows+=bool(a or b)
        rows.append({i:Q(z) for i,z in a.items()}|{n+i:Q(-z) for i,z in b.items()})
        rows.append({i:Q(z) for i,z in b.items()}|{n+i:Q(z) for i,z in a.items()})
    assert not shell_rows
    rank,fs,K=sparse_eliminate(rows,2*n)
    S=[k for k in fs if K[0].get(k)]
    assert S,'No full S0 lift'
    choice=S[0];d=K[0][choice]
    W=[K[j].get(choice,Q(0))/d for j in range(2*n)]
    assert W[0]==1
    for row in rows:assert sum(x*W[j] for j,x in row.items())==0
    out.mkdir(parents=True,exist_ok=True)
    J=dict(schema='11d-selected-S0-all-normal-orders-exact-v1',rank=rank,rank_complex=rank//2,
        raw_indexed_rows=len(rows),basis_map=results_list,invariant_source_coordinates=stage,
        first_coefficient_normalized=True,witness=[[i,str(W[i]),str(W[n+i])] for i in range(n) if W[i] or W[i+n]],
        expression_convention='Each exported input is scaled by the common donor inverse denominator and the common highest numerator denominator in basis_map. The auxiliary active and Clifford row scales are common.',
        character_frame_sha256=sh(root/'literal-bases.json'),fixture_sha256=sh(f),
        exact_full_row_residual=0)
    (out/'full-normal-S0.json').write_text(json.dumps(J,sort_keys=True,indent=2)+'\n')
    print('exact full normal solution',rank,len(rows),J['witness'],flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('results','root','out'):a.add_argument(k,type=Path)
    a.add_argument('--verify-from',type=Path)
    run(**vars(a.parse_args()))
