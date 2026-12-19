#!/usr/bin/env python3
"""Preserve the sealed 52 rows while finding a compact joint evaluation basis."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from time import monotonic
import gzip
import hashlib
import json

import numpy as np

import p05_full32_metric_d9_compact_eval_basis as E
import p05_full32_metric_d9_nongauge_schur as N
import p05_full32_metric_d9_momentum_orbits as O

Q,B,W,A=E.Q,E.B,E.W,O.A
P=Q.P
D=O.D
ATLAS='ec04795719fe89d6cfc2c70ca1023a2956cdb527d7d36f5749783d44afc8c752'
SEALED='73f2a820d0e680da5d86928f0cb2d85383a6456c7cf2935c370329fd905b9047'


def rows(orbit,gauge,pool):
    w,_,_=N.row_system(orbit,gauge)
    assert len(w)==10
    seal=D/'p05_full32_metric_d9_genuine_final_schur-20261203.json'
    assert O.W.digest(seal)==SEALED
    top=D/'p05_full32_metric_top_chart-20261203.json'
    labs=A.load(top)['chart_rows']
    assert len(labs)==42
    ap=D/'p05_full32_metric_d9_momentum_orbits-20261203-atlas.json.gz'
    assert O.W.digest(ap)==ATLAS
    manifest=json.loads(gzip.decompress(ap.read_bytes()))['blocks']
    excluded={tuple(v[:6]) for v in w}
    sets={0:[],1:[]}
    for ib,b in enumerate(manifest):
        rad=tuple(b['representative'])
        if excluded.intersection({tuple(r[0]) for r in b['rad_transports']}):
            continue
        eligible=[(i,c) for i,c in enumerate(b['orbits']) if c['labels']=='unjoined']
        if not eligible:
            continue
        def key(i):
            return hashlib.sha256(json.dumps(i,separators=(',',':')).encode()).hexdigest()
        ordered=sorted(eligible,key=lambda j:key([rad,j[1]['pair']]))
        # Stable stratification: consume one representative per radical
        # orbit before returning for a second, independently of targets.
        for tier,(i,c) in enumerate(ordered):
            v=(*rad,*c['pair'])
            sets[int(5 in rad)].append((tier,key(v),[ib,i],v))
    for k in sets:sets[k].sort()
    tail=[]
    for j in range(pool):
        _,_,k,w0=sets[j%2][j//2]
        tail.append(dict(kind='quotient',atlas_id=k,word=w0))
    return [dict(kind='top',old_index=i,chart=l) for i,l in enumerate(labs)]+[
        dict(kind='quotient',old_index=42+i,word=v) for i,v in enumerate(w)]+tail


def packets(F,rows):
    p0,_=W.LiteralWeyl(F).packets([r['chart'] for r in rows[:42]],range(42))
    p1=[]
    for j,w,h,q,e,g in E.packets(F,[r['word'] for r in rows[42:]]):
        p1.append((j+42,w,h,q,e,g))
    pp=p0+p1
    assert set(r[0] for r in pp)==set(range(len(rows)))
    return pp


def compact_columns(F,plan,left,pp,right_sets,n,limit):
    # Share each left descendant across rows and right multiplicity copies.
    by=defaultdict(lambda:defaultdict(list))
    for k,rhs in enumerate(right_sets):
        for j,d in rhs.items():
            for p,c in d.items():
                by[j][p].append((k,c))
    needed=set(by)
    for j in list(needed):
        while plan.path[j][1]>=0:
            j=plan.path[j][1]
            needed.add(j)
    ch=defaultdict(list)
    for j in sorted(needed):ch[plan.path[j][1]].append(j)
    cols=[[0]*n for _ in right_sets]
    moves=peak=dots=dterms=0
    def visit(j,v,active):
        nonlocal moves,peak,dots,dterms
        active+=len(v)
        peak=max(peak,active)
        if active>2000000:raise RuntimeError(('compact left live-entry cap',plan.H,active,j))
        for p,coeffs in by.get(j,{}).items():
            row,_,_,_,x,_=pp[p]
            a,b=(x,v) if len(x)<len(v) else (v,x)
            c=sum(x*b.get(m,0) for m,x in a.items())%P
            dots+=1;dterms+=len(a)
            for k,z in coeffs:cols[k][row]=(cols[k][row]+z*c)%P
        for k in ch[j]:
            root=F.F.down[plan.path[k][2]]
            q={}
            for a,b in v.items():
                d=B.B.ext_act(a,root)
                moves+=len(d)
                if moves>limit:raise RuntimeError(('compact left move cap',plan.H,moves,limit,k))
                for m,c in d.items():B.push(q,m,b*c)
            if q:visit(k,q,active)
    for k in ch[-1]:
        visit(k,left,0)
    return cols,dict(moves=moves,peak=peak,dots=dots,dot_terms=dterms,nodes=len(needed))


def select(M):
    # Rank by rows in the predeclared order, so every established old
    # pivot is retained before any newly tested row may enter.
    rank,cols,rids,det=Q.T.minor(M.T)
    if rank:
        mat=M[np.ix_(rids,cols)]
        from p05_full32_metric_b8_scalar_seal import determinant
        d=determinant(mat,P)
        assert d%P
    else:d=1
    return dict(rank=rank,rows=rids,cols=cols,unit=d,retained_sealed=sum(j<52 for j in rids))


def main():
    a=ArgumentParser(description=__doc__)
    a.add_argument('work',type=Path)
    a.add_argument('orbit',type=Path)
    a.add_argument('gauge',type=Path)
    a.add_argument('--pool',type=int,default=120)
    a.add_argument('--shapes',nargs='+')
    u=a.parse_args()
    st=monotonic()
    assert 1<=u.pool<=192
    selected=rows(u.orbit,u.gauge,u.pool)
    u.work.mkdir(exist_ok=False)
    exe=E.solver(u.work)
    F=B.Frame()
    pp=packets(F,selected)
    terms=sum(len(t[3])+len(t[4]) for t in pp)
    if terms>2000000:
        raise RuntimeError(('joint compact packet entry cap',terms,len(pp),len(selected)))
    inv=E.inventory()
    plan_target={t[2] for t in pp}
    out=dict(schema='p05-full-compact-joint-evaluation-v1',
             sealed_52=SEALED,atlas=ATLAS,upper=104,all_old_rows_immutable=True,
             rows=selected,columns=[],blocks=[],packet_count=len(pp),packet_terms=terms,
             no_source_or_genuine_top_replay=True)
    allcols=[]
    print('preflight rows',len(selected),'packets',len(pp),'terms',terms,flush=True)
    order=[tuple(map(int,h)) for h in u.shapes] if u.shapes else list(inv)
    for h in order:
        lab=''.join(map(str,h))
        records=dict(h=h)
        out['blocks'].append(records)
        used=0
        try:
            L,e=E.high(F,h,'E',inv[h][0],exe)
            R,r=E.high(F,h,'R',inv[h][1],exe)
            records.update(E=e,R=r)
            raw=dict(E=[sorted(v.items()) for v in L],R=[sorted(v.items()) for v in R])
            hio=u.work/(lab+'-highest.json.gz')
            hio.write_bytes(gzip.compress((json.dumps(raw,separators=(',',':'))+'\n').encode(),mtime=0))
            records['highest_sha256']=O.W.digest(hio)
            plan=Q.FactoredPlan(F,h,plan_target)
            rr=[]
            records['right']=[]
            for rj,v in enumerate(R):
                q,pf=Q.scalar_right(F,plan,v,pp,Q.CAP-used)
                used+=pf['moves']
                rr.append(q)
                records['right'].append(pf)
            records['left']=[]
            for li,v in enumerate(L):
                c,lf=compact_columns(F,plan,v,pp,rr,len(selected),Q.CAP-used)
                used+=lf['moves']
                records['left'].append(lf)
                allcols.extend(c)
                out['columns'].extend(dict(highest=h,left=li,right=rj) for rj in range(len(c)))
        except RuntimeError as e:
            records['blocker']=repr(e)
        if allcols:
            M=np.array(allcols,dtype=np.int64).T
            out.update(rank_certificate=select(M),cols_mod_prime=allcols)
            # The successive shape streams are deterministic; archive all
            # processed columns, even if a later shape hits a work cap.
            print(lab,len(allcols),out['rank_certificate']['rank'],out['rank_certificate']['retained_sealed'],
                  'moves',used,records.get('blocker',''),flush=True)
        records['moves']=used
        out['seconds']=monotonic()-st
        path=u.work/'receipt.json'
        tmp=path.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,sort_keys=True,separators=(',',':'))+'\n')
        tmp.replace(path)
        if allcols and out['rank_certificate']['rank']==104 and out['rank_certificate']['retained_sealed']==52:
            break


if __name__=='__main__':
    main()
