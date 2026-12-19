#!/usr/bin/env python3
"""Exact checkpointed low Laurent block of the 125-column 85 augmentation."""
from argparse import ArgumentParser
from array import array
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
from math import gcd, isqrt, lcm
import gzip
import json
import resource
import subprocess

import p05_full32_cartan_85_joint_poles as J
S,C,W,L,B,cl,ct,M,E=J.S,J.C,J.W,J.L,J.B,J.cl,J.ct,J.M,J.S.E
P=J.P
CAP=15_000_000
PARAM='2a61f21733508b47f904b8ddb6daf6f9485aaeb9d3a816b95befa7fa838fee04'
POLE='d76f12c095b8871dd9118f72779bf43f1519d94def15adfb8f69015926112582'
put,accum=M.put,M.accum

def sha(p):
    return sha256(p.read_bytes()).hexdigest()

def small_recon(v,mod):
    lim=isqrt(mod//2)
    u,w=mod,v
    a,b=0,1
    while w>lim:
        q=u//w
        u,w=w,u-q*w
        a,b=b,a-q*b
    if not b or abs(b)>lim or (w-v*b)%mod or gcd(w,b)!=1:
        raise ValueError
    return F(w,b)

def modker(rows,dim,exe,p):
    v=array('i',[p,dim,len(rows)])
    assert v.itemsize==4
    for row in rows:
        x=[(i,c%p) for i,c in sorted(row.items()) if c%p]
        v.append(len(x))
        for s in x:
            v.extend(s)
    z=array('i')
    z.frombytes(subprocess.check_output([exe],input=v.tobytes(),timeout=90))
    n=z[0]
    free=tuple(z[1:n+1])
    i=n+1
    result=[]
    for j in free:
        k=z[i]
        result.append(dict(zip(z[i+1:i+2*k+1:2],z[i+2:i+2*k+1:2])))
        i+=2*k+1
    assert i==len(z)
    return free,result

def dim(g,n,r):
    Z=S.chars
    q=min(r,g-r)
    s=Z.tensor(Z.spin,Z.power(Z.U,min(n-r,16-n+r),True))
    a=Z.sing(Z.grav(g,r),s)
    b=sum((-1)**i*Z.mult(Z.tensor(s,Z.symV(q-i)),tuple(g+2*(k<i) for k in range(4))) for i in range(q+1))
    return a,b

def global_values(g,n,r,exe,meter):
    meter.stage=('ambient basis',g,n,r)
    a=g-r
    nword=16-n+r
    WW={cl.sum_weight(x+y) for x in combinations_with_replacement((24,31),a)
                          for y in combinations_with_replacement((0,7),r)}
    words=cl.radical_masks(nword)
    keys=sorted({(u,m) for u in range(256) if u.bit_count()%2==(g-nword)%2 for w in WW
                 for m in words.get(tuple(x+y for x,y in zip(w,L.weights[u])),())})
    rows=defaultdict(dict)
    for z,(rr,ss,sa,sr) in enumerate(L.acts):
        step={m:B.exterior(m,rr) for u,m in keys}
        meter.inc(sum(len(ss[u])+len(step[m])+bool(a*sa+r*sr) for u,m in keys))
        for i,(u,m) in enumerate(keys):
            for v,c in ss[u].items():
                put(rows[z,v,m],i,int(c))
            for v,c in step[m].items():
                put(rows[z,u,v],i,2*c)
            if a*sa+r*sr:
                put(rows[z,u,m],i,int(2*(a*sa+r*sr)))
    vals=sorted((v for v in rows.values() if v),key=len)
    mod=65521
    free,ms=modker(vals,len(keys),exe,mod)
    flat=sum(map(len,vals))
    for p in (65537,65497,65479,None):
        try:
            qq=[{i:small_recon(c,mod) for i,c in v.items()} for v in ms]
            for v in qq:
                # Check Integer dot products on every literal row; counts
                # are tracked separately from root/coordinate transitions.
                h=lcm(*(c.denominator for c in v.values()))
                vi={i:int(c*h) for i,c in v.items()}
                if any(sum(c*vi.get(i,0) for i,c in row.items()) for row in vals):
                    raise ValueError
            break
        except ValueError:
            if p is None:
                raise S.Bound(dict(stage=meter.stage,reason='rational reconstruction',basis=len(keys),
                                   modular_nullity=len(free),stabilizer_rows=len(vals)))
            bb,rr=modker(vals,len(keys),exe,p)
            assert bb==free
            f0=pow(mod,-1,p)
            ms=[{i:x.get(i,0)+mod*((y.get(i,0)-x.get(i,0))*f0%p)
                 for i in x.keys()|y.keys()} for x,y in zip(ms,rr)]
            mod*=p
    enc=[{(r,*keys[i],None):c for i,c in v.items()} for v in qq]
    d0,d1=dim(g,n,r)
    for g0,op in L.products:
        if len(enc)==d0:
            break
        t=a*any(sum(g0.get((i,j),0) for j in (8,15)) for i in range(16))+r*any(
                sum(g0.get((i,j),0) for j in (0,7)) for i in range(16))
        if not t:
            continue
        bank=[]
        for x in enc:
            for _ in range(t+1):
                z={}
                for (r0,u,m,e),v in x.items():
                    q=tuple(L.ac(op,u,m,e))
                    meter.inc(len(q))
                    for y,b in q:
                        put(z,(r0,*y),v*b)
                x=z
            bank.append(x)
        rk,ker=cl.exact_kernel(B.matrix(bank),len(enc))
        if rk:
            enc=[L.lin(c,enc) for c in ker]
    assert len(enc)==d0,(g,n,r,len(enc),d0)
    full=[L.clean_x(x) for x in enc]
    rk,ker=cl.exact_kernel(B.matrix([L.spec(g,v) for v in full]),len(full))
    assert rk==d1 and len(ker)==d0-d1
    return [L.lin(c,full) for c in ker],dict(ghost=g,count=n,r=r,ambient=d0,ideal=d0-d1,
        raw_weight_coordinates=len(keys),stabilizer_rows=len(vals),stabilizer_nonzero_entries=flat,
        exact_stabilizer_vectors=len(free),rational_modulus=mod,basis_work=meter.work)

def kernel_block(bank,r,con,nodes,meter):
    meter.stage=('literal contraction on leading field block',r)
    R=J.Reader(nodes,bank)
    stop=4 if r==1 else 9
    piv=M.Echelon()
    lit=[]
    for k,u,m,rr,ev in J.rows(con,5,r):
        x=R.ev(ev,u,m,rr)
        J.pivot_save(lit,piv,x,(k,u,m))
        if len(lit)==stop:
            break
    meter.inc(R.work)
    mat={i:{j:F(c) for j,c in enumerate(v) if F(c)} for i,(k,v) in enumerate(lit)}
    k,ker=cl.exact_kernel(mat,len(bank))
    assert k==stop and len(ker)==len(bank)-stop
    return [L.lin(v,bank) for v in ker],dict(rank=k,checked_pivot_rows=lit,
                     provenance='exact rank and full ideal contraction character upper bound')

def actual_h_functionals(f,cw,orb):
    h={}
    pt=dict(ct.OLD_POINT)
    for ab in f.pairs:
        for j in range(32):
            tag=(*ab,j)
            x=C.section(f,f.project({tag:F(1)}))
            pol=f.polynomial(x)
            r,w=cw[tag]
            if pol:
                assert all(sum(i<16 for i in lam)==r+2 for lam in pol)
                v=sum(c*pt.get(a,0)*pt.get(b,0)*pt.get(d,0) for (a,b,d),c in pol.items())
                if v:
                    h.setdefault((r,w),{})[tag]=v
    return {k:orb.read(v) for k,v in h.items()}

def compiler(meter):
    p,full,tan=S.tangent()
    src,_=E.matrix()
    data=[]
    for a,b,vals,ts,norm in src:
        if b!=9:
            continue
        V={(i,j):-v for k,i,j,v in vals if k==0}
        v=S.act_vec(V,p)
        x=tan.read(v)
        C0=S.combine(full,x)
        dif=S.act_vec(V,v)
        accum(dif,-1,S.act_vec(C0,v))
        dx=tan.read(dif)
        assert S.act_vec(S.combine(full,x),p)==v
        assert S.act_vec(S.combine(full,dx),p)==dif
        data.append((a,norm,tuple(sorted(x.items())),tuple(sorted(dx.items())),ts))
    @lru_cache(maxsize=32000)
    def th(c,u,m,r):
        T=S.combine(L.gs,{i:v for i,v in c if i<36})
        a=[{} for _ in range(16)]
        for (i,j),v in T.items():
            a[j][i]=v
        out={}
        for v in range(256):
            x=cl.pc.spinlift(a,v).get(u,0)
            if x:
                put(out,(v,m),x)
        for n,c0 in B.exterior(C.mask_word(m),cl.pc.transpose(a)).items():
            put(out,(u,sum(1<<j for j in n)),c0)
        x=dict(c)
        put(out,(u,m),(4-r)*x.get(36,0)+r*x.get(37,0))
        meter.inc(len(out))
        return out
    @lru_cache(maxsize=32000)
    def rr(a,u,m):
        out={}
        for (r,i,j),v in data[a][-1].items():
            for p,b,n,c in E.r_pre(i,u,m):
                for q,d,t,e in E.r_pre(j,b,n):
                    if r+p+q==0:
                        put(out,(d,t),c*e*v)
                    meter.inc()
        return out
    def row(u,mask,rout):
        out={}
        m=sum(1<<i for i in mask)
        for r in range(rout,min(4,rout+2)+1):
            for a,n,x,dx,_ in data:
                sc=-F(4,n)
                for (b,s),v in th(dx,u,m,r).items():
                    put(out,(r,b,s),sc*v)
                u0=th(x,u,m,r)
                r0=rr(a,u,m)
                for T in (u0,r0):
                    for (b,s),v in T.items():
                        for (w,t),c in th(x,b,s,r).items():
                            put(out,(r,w,t),sc*v*c)
                        for (w,t),c in rr(a,b,s).items():
                            put(out,(r,w,t),sc*v*c)
        # y0 is grade 5. Retain only its actual grade and active parity.
        return {k:c for k,c in out.items() if k[0]+16-k[2].bit_count()==5
                and k[1].bit_count()%2==(4-k[2].bit_count())%2}
    return row

def d0row(y):
    # Transpose d0 at the open gravitational point; no derivative of lambda.
    out={}
    for (r,u,m),c in y.items():
        for i,x in ct.OLD_POINT:
            for q,v,n,d in E.r_pre(i,u,m):
                if q==0 and 0<=r-int(i<16)<=3:
                    put(out,(r-int(i<16),v,C.mask_word(n)),c*x*d)
    return out

def pstore(path,cols,binding):
    raw=json.dumps(dict(binding=binding,columns=[M.packed(c) for c in cols]),
                   separators=(',',':')).encode()
    data=gzip.compress(raw,mtime=0)
    p=path.with_suffix('.tmp')
    p.write_bytes(data)
    p.replace(path)
    return sha(path)

def commit(out,doc):
    p=out.with_suffix('.tmp')
    p.write_text(json.dumps(doc,sort_keys=True,indent=2)+'\n')
    p.replace(out)

def kernel_ids(m,labels):
    t={i:{j:F(x) for j,x in enumerate(r) if F(x)} for i,r in enumerate(m)}
    a={i:{j:c for j,c in r.items() if j<len(labels)} for i,r in t.items()}
    rank,k=cl.exact_kernel(a,len(labels))
    s,ker=cl.exact_kernel(t,len(labels)+1)
    v=next((x for x in ker if x[-1]),None)
    return dict(rank=rank,augmented_rank=s,particular=([str(-F(c,v[-1])) for c in v[:-1]]
        if v is not None else None),homogeneous_kernel_sparse=[
        [(labels[j],c) for j,c in enumerate(x) if c] for x in k])

def run(out):
    j=E.hash_check('p05_full32_cartan_85_joint_parameterization-20261204.json',PARAM)
    po=E.hash_check('p05_full32_cartan_85_joint_poles-20261204.json',POLE)
    ids=[(a['count'],a['radical_lambda_degree'],i)
         for a in j['literal_regular_blocks'] for i in range(a['plus_free'])]+[('pole',0),('pole',1)]
    assert len(ids)==125
    doc=dict(schema='p05-85-AD-Ay-exact-low-augmentation-v1',parameter_receipt=PARAM,
             pole_basis_receipt=POLE,column_ids=ids,completed_blocks=[],basis_checkpoints={},
             rows=[],gate_decided=False)
    commit(out,doc)
    mb,mc=S.Meter(),S.Meter()
    ts=monotonic()
    try:
        with TemporaryDirectory(prefix='p05-85-q-low-') as p:
            exe=str(Path(p)/'kernel')
            subprocess.run(['c++','-O3','-std=c++17',str(
                Path(__file__).with_name('p05_cartan_sparse_mod_kernel.cpp')),'-o',exe],check=True)

            f=M.Coefficients()
            cw,nodes,orb=W.orbit(f)
            con=W.target_rows(f,cw,orb)[1]
            train={}
            w,wbind=C.stored_wave()
            P1,P3,_=J.poles()
            t1=[L.lin(v,P3) for v in po['exact_negative_parameter_kernel']]
            # These are a reuse of saved pole-column labels, not a pole fit.
            jets=[w,*t1]
            hrows=actual_h_functionals(f,cw,orb)
            hr=J.Reader(nodes,jets)
            normals=list(map(W.normal,jets))
            op=compiler(mc)
            doc['physical_binding']=wbind
            commit(out,doc)

            # Launch only the complete low block with smallest leading-field support.
            # Lower r=1,0 can reuse r=1,2; add r=0 only if budget permits.
            for rtarget in (2,1,0):
                supp=[r for r in range(3) if rtarget-1<=r<=rtarget+2]
                for r in supp:
                    if r in train:
                        continue
                    cols,meta=global_values(3,5,r,exe,mb)
                    if r:
                        cols,cr=kernel_block(cols,r,con,nodes,mc)
                        meta['contraction']=cr
                    assert len(cols)=={0:11,1:17,2:6}[r]
                    train[r]=cols
                    route=out.with_name(out.stem+f'-source-r{r}.json.gz')
                    doc['basis_checkpoints'][f'count5_r{r}']=dict(file=route.name,
                        sha256=pstore(route,cols,meta),metadata=meta)
                    doc['basis_work']=mb.work
                    doc['contraction_work']=mc.work
                    commit(out,doc)

                Z,meta=global_values(4,3,rtarget,exe,mb)
                assert len(Z)=={2:6,1:11,0:7}[rtarget]
                zbase=M.Echelon()
                sites=[]
                for k,v in B.matrix(Z).items():
                    if zbase.insert(v,len(sites)) is None:
                        sites.append(k)
                    if len(sites)==len(Z):
                        break
                assert len(sites)==len(Z)
                oldlen=len(doc['rows'])
                for rr,uu,mask in sites:
                    yv=op(uu,mask,rtarget)
                    src=d0row(yv)
                    field=[]
                    for r in supp:
                        field.extend(((5,r,i),sum(c*z.get(k,0)
                                     for k,c in src.items())) for i,z in enumerate(train[r]))
                    # h(w) and the two h(i_b*t1) corrections: read the same
                    # three cochains in one traversal per needed coordinate.
                    hj=[F(0)]*3
                    for (r,u,m),c in src.items():
                        tt=tuple(x-y for x,y in zip(cl.sum_weight(m),L.weights[u]))
                        ev=hrows.get((r-2,tt),{})
                        for i,v in enumerate(hr.ev(ev,u,m,r-2)):
                            hj[i]+=c*v
                    nout=[sum(c*v.get((r,u,C.mask_word(m)),0) for (r,u,m),c in yv.items())
                          for v in normals]
                    # target y0=d1*w-d0*h; poles have d0*h-d1*t1.
                    target=nout[0]-hj[0]
                    field.extend((('pole',i),hj[i+1]-nout[i+1]) for i in range(2))
                    row=dict(field)
                    doc['rows'].append(dict(target_coordinate=(3,rr,uu,mask),
                        nonzero_left=[(ix,str(row[ix])) for ix in ids if row.get(ix)],
                        absent_by_proved_degree=[ix for ix in ids if ix not in row],
                        target=str(target),evaluated_left_columns=len(row)))
                    mm=[]
                    for R in doc['rows']:
                        z={tuple(ix):v for ix,v in R['nonzero_left']}
                        mm.append([z.get(ix,'0') for ix in ids]+[R['target']])
                    doc['linear_comparison']=kernel_ids(mm,ids)
                    doc['contraction_work']=mc.work+hr.work
                    if mb.work+mc.work+hr.work>CAP:
                        raise S.Bound(('total guard',mb.work,mc.work,hr.work))
                    commit(out,doc)
                    v=doc['linear_comparison']
                    if v['rank']<v['augmented_rank']:
                        lmat={i:{j:F(R[i]) for j,R in enumerate(mm) if F(R[i])}
                              for i in range(len(ids))}
                        _,lk=cl.exact_kernel(lmat,len(mm))
                        d=next(z for z in lk if sum(F(q)*F(row[-1]) for q,row in zip(z,mm)))
                        outv=[sum(F(q)*F(row[i]) for q,row in zip(d,mm)) for i in range(len(ids)+1)]
                        assert all(x==0 for x in outv[:-1]) and outv[-1]
                        doc.update(gate_decided=True,
                                   exact_left_separator=dict(coefficients=d,target=str(outv[-1]),
                                   checked_all_125_columns=True))
                        commit(out,doc)
                        break
                if len(doc['rows'])-oldlen==len(Z):
                    doc['completed_blocks'].append(dict(total_count=3,lambda_radical_degree=rtarget,
                                independent_rows=len(Z),target_basis_meta=meta))
                if doc['gate_decided']:
                    break
            if not doc['gate_decided']:
                doc['next_block']='constant-order count-five bidegrees; needs the count-seven sources and coefficient graph first jet'
                doc['all_poles_tested']=True
    except (S.Bound,C.Stop,subprocess.TimeoutExpired) as e:
        doc['measured_blocker']=list(e.args)
    doc.update(basis_work=mb.work,contraction_work=doc.get('contraction_work',mc.work),
               elapsed=monotonic()-ts,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
               no_pole_domain_or_order_zero_control_replayed=True)
    commit(out,doc)

if __name__=='__main__':
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    run(a.out)
