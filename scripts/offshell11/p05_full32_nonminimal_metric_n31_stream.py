#!/usr/bin/env python3
"""One hash-bound, externally merged continuation for the N[3,1] coefficient."""
from collections import Counter
from hashlib import file_digest, sha256
from heapq import merge
from itertools import combinations_with_replacement, groupby
from pathlib import Path
import argparse,json,struct,subprocess,sys,time
import numpy as np

import p05_full32_nonminimal_metric_adjoint_action as X
import p05_full32_nonminimal_metric_frame_contraction as F
import p05_full32_nonminimal_metric_mixed_t6h2 as R
import p05_full32_nonminimal_metric_five_radical_euler as A

P,DIR=F.P,F.DIR
CAP=450000
ITEM=struct.Struct('<QI')
INPUTS={**R.FILES,'p05_full32_nonminimal_metric_mixed_t6h2-20261203.json':
 '6fdd479bea4e6ea050a00e376ebb5d782bd47faff747d4af6ec9db54f4b63c19'}
SCRIPT=Path(__file__).resolve()


def hfile(p):
    with p.open('rb') as f:return file_digest(f,'sha256').hexdigest()


def report(msg):
    print(msg,file=sys.stderr,flush=True)


def atomic(p,x):
    z=p.with_suffix(p.suffix+'.tmp')
    z.write_text(json.dumps(x,indent=2)+'\n')
    z.replace(p)


def enc(seq):
    n=0
    for i in seq:n=n*32+i
    return n


def dec(n,k):
    return tuple((n>>(5*(k-1-j)))&31 for j in range(k))


def unpack(k):
    l=tuple((k>>(32+5*j))&31 for j in range(3))
    w=tuple(j for j in range(32) if (k>>j)&1)
    return l+w+((k>>47)&31,)


def push(d,k,v):
    v=(d.get(k,0)+v)%P
    if v:d[k]=v
    elif k in d:del d[k]


def spill(root,tag,idx,d):
    p=root/f'{tag}-{idx:04}.bin'
    with p.open('wb') as f:
        for k,c in sorted(d.items()): f.write(ITEM.pack(k,c))
    return p


def items(p):
    with p.open('rb') as f:
        while b:=f.read(ITEM.size*8192):
            yield from ITEM.iter_unpack(b)


def merged(paths):
    for k,it in groupby(merge(*(items(p) for p in paths)),key=lambda z:z[0]):
        c=sum(a for _,a in it)%P
        if c:yield k,c


def fold_once(root,G,pre):
    p=root/'folded-bra.txt'
    trace=root/'folded-input.json'
    if p.exists():
        d=json.loads(trace.read_text())
        assert d['sha256']==hfile(p) and d['input_sha256']==pre['gamma_merge_input_sha256']
        return p,d
    memo,*_=R.build(G)
    assert sha256(memo.encode()).hexdigest()==pre['gamma_merge_input_sha256']
    src=SCRIPT.with_name('p05_full32_nonminimal_metric_mixed_t6h2.cpp')
    exe=root/'fold'
    subprocess.run(['clang++','-O3','-std=c++17',str(src),'-o',str(exe)],check=True)
    tmp=p.with_suffix('.tmp')
    with tmp.open('w') as f:
        subprocess.run([str(exe),'2000000'],input=memo,stdout=f,text=True,check=True)
    with tmp.open() as f:
        head=f.readline().split()
        count=sum(1 for _ in f)
    assert head==['done',*map(str,pre['merge_status'][1:])]
    assert count==pre['bra_terms_after_folding']
    tmp.replace(p)
    d={'input_sha256':pre['gamma_merge_input_sha256'],'sha256':hfile(p),'terms':count,'head':head}
    atomic(trace,d)
    return p,d


def make_top(root,p):
    runs=[]
    d={}
    with p.open() as f:
        next(f)
        for line in f:
            k,c=map(int,line.split())
            lam=tuple(sorted((k>>(32+5*j))&31 for j in range(3)))
            v=(k>>47)&31
            w=k&0xffffffff
            assert min(lam)>=16 and v>=16
            assert (w&0xffff).bit_count()==6 and (w>>16).bit_count()==2
            rem=w>>16
            i=0
            while rem:
                x=(rem&-rem).bit_length()-1
                j=16+x
                b=w^(1<<j)
                push(d,(((b<<5)|v)<<20)|enc(sorted(lam+(j,))),c*(-1)**i)
                rem&=rem-1;i+=1
            if len(d)>=200000:
                runs.append(spill(root,'top',len(runs),d));d={}
    if d:runs.append(spill(root,'top',len(runs),d))
    return runs


def group_requests(C,G,lam):
    # G is the complete raw active lambda-four coefficient vector for
    # one theta-word/spectator group.
    w,v=G
    z={(l,w,v):a for l,a in lam.items()}
    hh=z.copy()
    lap=F.lap(z)
    for k,c in F.qmul(lap).items():push(hh,k,-c*pow(40,-1,P))
    for k,c in F.qmul(F.qmul(F.lap(lap))).items():push(hh,k,c*pow(2880,-1,P))
    assert not F.lap(hh)
    out={}
    for (l,w,v),c in hh.items():
        c*=F.fact(l)
        for i,j in enumerate(w):
            if C[v,j]:
                push(out,enc(w[:i]+w[i+1:]+l),-c*(-1)**i*int(C[v,j]))
        for j in set(l)-set(w):
            a=list(l);a.remove(j)
            t=tuple(sorted(w+(j,)))
            for (result_word,result_lambda),q in F.kval(C,tuple(a),t,v):
                push(out,enc(result_word+result_lambda),c*(-1)**t.index(j)*q*pow(4,-1,P))
    return out,len(hh)


def validate_direct(C,bra_small):
    a,shape=F.residual_read(C,bra_small)
    # Build the literal top for this same small test, then use streaming groups.
    ds={}
    out={}
    for key,c in bra_small.items():
        lam,w,v=key[:3],key[3:11],key[11]
        for i,j in enumerate(w):
            if j<16:continue
            group=(w[:i]+w[i+1:],v)
            push(ds.setdefault(group,{}),tuple(sorted(lam+(j,))),c*(-1)**i)
    for group,L in ds.items():
        got,_=group_requests(C,group,L)
        for j,c in got.items():push(out,j,c)
    assert out=={enc(word+lam):v for (word,lam),v in a.items()}
    return list(shape)


def requests_once(root,bra,C,pre=None):
    req=root/'requests.bin'
    meta=root/'request-manifest.json'
    if req.exists():
        m=json.loads(meta.read_text())
        assert m['bra_sha256']==hfile(bra) and m['sha256']==hfile(req)
        return req,m
    sample={}
    with bra.open() as f:
        next(f)
        for _ in range(8):
            k,v=map(int,next(f).split())
            sample[unpack(k)]=v
    validated=validate_direct(C,sample)
    tops=make_top(root,bra)
    report(f'top projection written as {len(tops)} sorted runs')
    acc={}
    runs=[]
    expected=None if pre is None else list(pre['raw_top_harmonic_request_counts'])
    raw_n=harm_n=group_n=0
    progress=root/'group-checkpoints.jsonl'
    start_group=None
    group_hash=sha256()
    ranges=[]
    with progress.open('w') as tf:
        def dump(last):
            nonlocal acc, start_group, group_hash
            if start_group is None:return
            p=spill(root,'requests',len(runs),acc)
            d={'start_group':start_group,'end_group':last,
               'group_count_end':group_n,'terms':len(acc),'request_run':p.name,
               'request_run_sha256':hfile(p),'input_group_sha256':group_hash.hexdigest()}
            tf.write(json.dumps(d)+'\n');tf.flush()
            ranges.append(d);runs.append(p);acc={}
            start_group=None;group_hash=sha256()
        last=None
        for key,entries in groupby(merged(tops),key=lambda kv:kv[0]>>20):
            w=tuple(i for i in range(32) if (key>>(5+i))&1)
            v=key&31
            lam={dec(z&((1<<20)-1),4):a for z,a in entries}
            adds,n=group_requests(C,(w,v),lam)
            assert len(adds)<=65892
            if len(acc)+len(adds)>320000:dump(last)
            assert len(acc)+len(adds)<=CAP
            if start_group is None:start_group=key
            for l,a in sorted(lam.items()):
                group_hash.update(ITEM.pack((key<<20)|enc(l),a))
            raw_n+=len(lam);harm_n+=n;group_n+=1;last=key
            for k,c in adds.items():push(acc,k,c)
            if group_n%5000==0:report(f'harmonic groups {group_n}; {len(runs)} request spills')
        dump(last)
    if expected is not None: assert (raw_n,harm_n)==tuple(expected[:2])
    assert all(a['end_group']<b['start_group'] for a,b in zip(ranges,ranges[1:]))
    tmp=req.with_suffix('.tmp')
    n=0
    with tmp.open('wb') as f:
        for k,c in merged(runs):
            f.write(ITEM.pack(k,c));n+=1
    if expected is not None: assert n==expected[2]
    tmp.replace(req)
    m={'bra_sha256':hfile(bra),'sha256':hfile(req),'raw_top_terms':raw_n,
       'harmonic_terms':harm_n,'requests':n,'group_count':group_n,
       'range_checkpoints_sha256':hfile(progress),'request_spills':len(runs),
       'small_direct_streaming_agreement':validated}
    atomic(meta,m)
    report(f'global modular request merge: {n} unique ordered keys, {group_n} groups')
    return req,m


def matrices(root):
    out=root/'cofactor-matrices.txt'
    if out.exists():return out
    QB=A.load('component_susy_gauge_polynomial_v1',32,(32,231,352),'<i4',b'QGAUGEP1')
    HB=A.load('component_boson_closure_gauge_homotopy_v1',32,(528,66,231),'<i8',b'BOSGAUH1')
    JJ=A.load('component_fermion_closure_euler_homotopy_v1',48+11*352**2*2,(528,352,352),'<i2',b'FERMEUH1')
    H2=A.load('component_reducibility_closure_homotopy_v1',64,(528,11,66),'<i4',b'GHSTHOM1')
    H3=A.load('component_reducibility_closure_homotopy_v1',64+528*11*66*4,(528,1,11),'<i8',b'GHSTHOM1')
    pair={z:i for i,z in enumerate(combinations_with_replacement(range(32),2))}
    sym=list(combinations_with_replacement(range(11),2))
    eta=[0]*231
    for j in range(2,11):eta[sym.index((j,j))]=4
    with out.open('w') as f:
        f.write('2112\n'+' '.join(map(str,eta))+'\n')
        for j in range(6):
            for t in range(32):
                for k in (range(16,32) if j not in (0,2) else (0,)):
                    if j in (0,2):m=QB[t].T if j==0 else QB[t]
                    else:m={1:JJ,3:HB,4:H2,5:H3}[j][pair[tuple(sorted((t,k)))]]
                    ii,jj=np.nonzero(m)
                    vv=m[ii,jj].astype(np.int64)
                    if j==3:vv=vv*np.where(ii<11,3,4)
                    if len(vv):assert np.max(abs(vv))*352*24*(P-1)<2**63
                    f.write(f'{j} {t} {k} {len(ii)}\n')
                    f.writelines(f'{a} {b} {c}\n' for a,b,c in zip(ii,jj,vv))
    return out


def validate_eval(root,exe,mat,req,meta):
    n=meta['requests']
    samples=[]
    with req.open('rb') as f:
        for j in range(12):
            i=j*(n-1)//11
            f.seek(i*ITEM.size)
            samples.append(ITEM.unpack(f.read(ITEM.size)))
    temporary=root/'eval-validation.bin'
    with temporary.open('wb') as f:
        for k,_ in samples:f.write(ITEM.pack(k,1))
    z=subprocess.run([str(exe),str(mat),str(temporary),'1'],text=True,
                     capture_output=True,check=True).stdout.splitlines()
    slow=F.evaluator()
    for (k,_),line in zip(samples,z[:-1]):
        key=dec(k,10)
        want=slow({(key[:6],key[6:]):1})[0][1]
        assert int(line.split()[5])==want
    return len(samples)


def evaluate(root,req,meta):
    exe=root/'cofactor'
    subprocess.run(['clang++','-O3','-std=c++17',str(SCRIPT.with_name(
        'p05_full32_nonminimal_metric_stream_cofactor.cpp')),'-o',str(exe)],check=True)
    mat=matrices(root)
    verified=validate_eval(root,exe,mat,req,meta)
    path=root/'cofactor-checkpoints.jsonl'
    boundaries=0
    total=0
    first=None
    with path.open('w') as f:
        with subprocess.Popen([str(exe),str(mat),str(req),'100000'],text=True,stdout=subprocess.PIPE) as p:
            for line in p.stdout:
                if line.startswith('range '):
                    _,a,b,x,y,z,acc=line.split()
                    a,b,x,y,z,acc=map(int,(a,b,x,y,z,acc))
                    assert a==boundaries and (first is None or first<x) and (total+z)%P==acc
                    with req.open('rb') as q:
                        q.seek(a*ITEM.size); assert ITEM.unpack(q.read(ITEM.size))[0]==x
                        q.seek((b-1)*ITEM.size); assert ITEM.unpack(q.read(ITEM.size))[0]==y
                    boundaries=b;first=y;total=acc
                    f.write(json.dumps({'requests_sha256':meta['sha256'],'range':[a,b],
                        'first_last_keys':[x,y],'partial':z,'sum':acc})+'\n');f.flush()
                    report(f'cofactor range {a}:{b} complete')
                else:
                    tag,count,s,*_=line.split()
                    assert tag=='done' and int(count)==boundaries and int(s)==total
            assert p.wait()==0
    assert boundaries==meta['requests']
    return total,verified,hfile(path),hfile(mat)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--workdir',required=True,type=Path)
    args=ap.parse_args()
    root=args.workdir.resolve();root.mkdir(parents=True,exist_ok=True)
    lock=root/'exclusive.lock'
    with lock.open('x') as f: f.write('one streaming continuation\n')
    try:
        rec={}
        for p,h in INPUTS.items():
            raw=(DIR/p).read_bytes();assert sha256(raw).hexdigest()==h
            rec[p]=json.loads(raw)
        for k,h in A.BINDS.items():
            if 'susy_euler_polynomial' not in k:assert hfile(A.R/k)==h
        prev,frame,switch,pre=rec.values()
        folder='h_spinor_1760_physical_join_v1';fname='device_report.json.basis.bin'
        G=A.load(folder,16392,(11,32,32),'i1',b'H1760MJ1',fname).astype(np.int64)
        C=A.load(folder,16392+11264,(32,32),'i1',b'H1760MJ1',fname).astype(np.int64)
        bra,bra_meta=fold_once(root,G,pre)
        req,meta=requests_once(root,bra,C,pre)
        raw,verified,ch,mat=evaluate(root,req,meta)
        normalized=-raw*pow(16*frame['finite_comparison_common_denominator'],-1,P)%P
        weights={tuple(x):y for x,y in zip(switch['exponents_in_t2_h2'],switch['weights_mod65521'])}
        print(json.dumps({'schema':'p05-full32-nonminimal-metric-n31-stream-v1',
            'bound_receipt_sha256':INPUTS,'prime':P,'live_request_cap':CAP,
            'bra':bra_meta,'request_manifest':meta,
            'cofactor_checkpoints_sha256':ch,'cofactor_matrices_sha256':mat,
            'integer_evaluator_checks':verified,'raw_numerator_t6h2':raw,
            'finite_comparison_numerator_t6h2':normalized,
            'switch_rule_partial_sum':(prev['switch_rule_partial_sum']+weights[3,1]*normalized)%P,
            'scope':'Completed full residual N[3,1] only. Not a projected scalar.'},indent=2))
    finally:
        lock.unlink()

if __name__=='__main__':main()
