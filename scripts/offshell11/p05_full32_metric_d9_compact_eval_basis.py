#!/usr/bin/env python3
"""Compact-only exterior/cubic evaluation basis, never a genuine B8-domain assertion."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement
from pathlib import Path
from time import monotonic
import hashlib
import json
import subprocess

import numpy as np

import p05_full32_metric_d9_momentum_scalar_gauges as Q
import p05_full32_nonminimal_metric_filtration_characters as C
from p05_full32_metric_d9_momentum_transpose_d2 import left_transpose

B,T,W,P=Q.B,Q.T,Q.W,Q.P
CAP=15_000_000


def inventory():
    s=C.spin(4)
    spin=Counter(s)
    right=np.zeros((5,)*4,dtype=np.int64)
    r3=C.subtract(C.symmetric(s,3),spin)
    for w,c in C.tensor(r3,spin).items():
        right[tuple((x+4)//2 for x in w)]=c
    left=C.mul(C.exterior(s,6),C.exterior2_character(s),2)
    out={}
    for h in combinations_with_replacement((2,1,0),4):
        r=C.mult(right,h)
        if r:out[(2,*h)]=(C.mult(left,h),r)
    assert len(out)==11 and sum(l*r for l,r in out.values())==128
    return out


def solver(work):
    source=Path(__file__).with_name('p05_full32_metric_top_chart.cpp')
    path=work/'compact.cpp'
    data=source.read_text()
    for orig,repl in [('1500000000','15000000'),('10000000','2000000'),('12000000','2000000')]:
        assert data.count(orig)==1
        data=data.replace(orig,repl)
    path.write_text(data)
    exe=work/'compact'
    subprocess.run(['clang++','-O3','-std=c++17',str(path),'-o',str(exe)],check=True)
    return exe


def high(F,h,side,count,exe):
    w=B.ew(tuple(2*x for x in h))
    right=side=='R'
    inds=(F.F.R_bywt if right else F.F.E_bywt)[w]
    action=B.B.sym_act if right else B.B.ext_act
    arcs=defaultdict(dict)
    for i,u in enumerate(inds):
        # Only the four compact roots. In particular, do not impose the
        # ambient longitudinal raising equation on the unrestricted panel.
        for k,op in enumerate(F.F.up[1:],1):
            for j,x in action(u,op).items():B.push(arcs[k,j],i,x)
        if right:
            for j,x in F.F.trace(u).items():B.push(arcs[5,j],i,x)
    rows=[r for _,r in sorted(arcs.items()) if r]
    data=f'{len(inds)} {len(rows)} {count}\n'
    data+='\n'.join(f'{len(r)} '+' '.join(f'{i} {c}' for i,c in sorted(r.items())) for r in rows)+'\n'
    ans=subprocess.run([exe],input=data,text=True,capture_output=True)
    if ans.returncode:
        raise RuntimeError((h,side,ans.returncode,ans.stderr.strip(),len(inds),len(rows)))
    head,_,*sol=ans.stdout.splitlines()
    n,nrow,rank,entries,live,work,largest,unit=map(int,head.split())
    assert n==len(inds) and nrow==len(rows) and n-rank==count==len(sol) and unit
    out=[]
    for line in sol:
        i,*v=map(int,line.split())
        assert len(v)==n and v[i]==1
        assert all(not sum(v[j]*x for j,x in r.items())%P for r in rows)
        out.append({k:c for k,c in zip(inds,v,strict=True) if c})
    return out,dict(side=side,highest=h,slice=n,equations=nrow,rank=rank,unit=unit,
                    moves=work,live=live,input_terms=entries,largest=largest,
                    input_sha256=hashlib.sha256(data.encode()).hexdigest(),
                    normalized_output_sha256=hashlib.sha256(ans.stdout.encode()).hexdigest())


def packets(F,words):
    act=W.LiteralWeyl(F)
    axes=T.signs_dense(F.F.Xi.T)
    C0=F.F.C
    cp=list(map(int,np.argmax(abs(C0),axis=0)))
    cs=[int(C0[cp[i],i]) for i in range(32)]
    q=defaultdict(dict)
    for a,c in F.F.Ra(20).items():q[sum(Q.WW[i] for i in a)][a]=c
    out=[]
    for row,word in enumerate(words):
        d={0:1}
        for j in word:
            v={}
            for m,c in d.items():
                for k,b in axes[j]:
                    i=cp[k]
                    if not m>>i&1:B.push(v,m|1<<i,c*b*cs[k]*T.sign_insert(m,i))
            d=v
        e=defaultdict(dict)
        for m,c in d.items():e[sum(Q.WW[i] for i in T.subsets(m))][m]=c
        for w in sorted(q.keys()&e.keys()):
            h,gs,U,_=act.transport(w)
            out.append((row,w,h,act.poly(q[w],U),act.exterior_covector(e[w],U),gs))
    return out


def evaluate(F,h,E,R,pp,n,plan,limit):
    rhs,pf=Q.scalar_right(F,plan,R,pp,limit)
    work=pf['moves']
    by_row=defaultdict(dict)
    for j,d in rhs.items():
        tmp=defaultdict(dict)
        for k,c in d.items():tmp[pp[k][0]][k]=c
        for row,v in tmp.items():by_row[row][j]=v
    read=[];stats=[]
    for k in range(n):
        v,l=left_transpose(F,plan,E,pp,by_row[k],limit-work)
        work+=l['moves']
        read.append(v)
        stats.append(l)
    return list(map(list,zip(*read,strict=True))),dict(right=pf,left=stats,moves=work)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('work',type=Path)
    ap.add_argument('words',type=Path)
    ap.add_argument('--shapes',nargs='+',default=['22222','22221','22211','22111'])
    a=ap.parse_args()
    st=monotonic()
    w=[tuple(q) for q in json.loads(a.words.read_bytes())]
    assert len(w)==len(set(w)) and len(w)<=24 and all(len(q)==8 for q in w)
    a.work.mkdir(exist_ok=False)
    exe=solver(a.work)
    F=B.Frame()
    pp=packets(F,w)
    bounds=inventory()
    out=dict(schema='p05-compact-only-panel-evaluation-v1',prime=P,words=w,blocks=[],packet_count=len(pp),
             compact_character_width=128,Lorentz_type_filter_imposed=False, source_information_used=False)
    allcols=[]
    for lab in a.shapes:
        h=tuple(map(int,lab))
        er,rr=bounds[h]
        try:
            E,e=high(F,h,'E',er,exe)
            R,r=high(F,h,'R',rr,exe)
            plan=Q.FactoredPlan(F,h,{z[2] for z in pp})
            used=0
            rec=dict(h=h,left=e,right=r,reads=[])
            out['blocks'].append(rec)
            for j,b in enumerate(R):
                v,s=evaluate(F,h,E,b,pp,len(w),plan,CAP-used)
                used+=s['moves']
                rec['reads'].append(dict(right_copy=j,columns=v,work=s))
                allcols.extend(v)
            rec['work']=used
        except RuntimeError as e:
            out['blocks'].append(dict(h=h,blocker=repr(e)))
        if allcols:
            out.update(modular_row_pivots=B.minor(np.array(allcols).T),columns=len(allcols),
                       certified_column_values=allcols)
        out['seconds']=monotonic()-st
        (a.work/'receipt.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        print(lab,len(allcols),out.get('modular_row_pivots'),out['blocks'][-1].get('blocker'),flush=True)


if __name__=='__main__':
    main()
