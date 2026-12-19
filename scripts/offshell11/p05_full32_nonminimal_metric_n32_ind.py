#!/usr/bin/env python3
"""External angular merge and, if feasible, independent-axis N32 overlap."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import islice
from pathlib import Path
import argparse,json,shutil,subprocess,sys
import numpy as np

import p05_full32_nonminimal_metric_n32_preflight as A32
import p05_full32_nonminimal_metric_n31_stream as T
import p05_full32_nonminimal_metric_n22_stream as F
import p05_full32_nonminimal_metric_mixed_t6h2 as R
import p05_full32_nonminimal_metric_single_plane as S
import p05_full32_nonminimal_metric_five_radical_euler as A

P,DIR=T.P,T.DIR
SCRIPT=Path(__file__).resolve()
FILES={**A32.FILES,
 'p05_full32_nonminimal_metric_n32_preflight-20261203.json':'7c434c6cac00470a086d3f113441ed5422c8df6a0269514e52592bf2d55cb665',
 'p05_full32_nonminimal_metric_frame_contraction-20261203.json':'9e3c49b94747d8c6c1362dc553e5705b0b022c0216ee62f637d724eff2ffce04',
 'p05_full32_nonminimal_metric_frame_contraction-20261203.json':'9e3c49b94747d8c6c1362dc553e5705b0b022c0216ee62f637d724eff2ffce04',
}


def pack(seed):
    l,w,v=seed[:3],seed[3:11],seed[11]
    return sum(1<<x for x in w)+sum(x<<(32+5*i) for i,x in enumerate(l))+(v<<47)


def limit_distance(k):
    a=R.R.unpack(k)
    return sum(a[j]<16 for j in (0,1,2,11))+abs(sum(j<16 for j in a[3:11])-6)


def combine(root,tag,paths,quota):
    generation=0
    while len(paths)>24:
        next_paths=[]
        for i in range(0,len(paths),24):
            spec=paths[i:i+24]
            # Scratch is bounded by the sum of the already materialized runs.
            if disk(root)+sum(p.stat().st_size for p in spec)>quota:
                raise Resource('external merge scratch guard')
            p=root/f'{tag}-merge{generation}-{i//24:05}.bin'
            with p.open('wb') as f:
                for k,a in T.merged(spec):f.write(T.ITEM.pack(k,a))
            next_paths.append(p)
            for r in spec:r.unlink()
        paths=next_paths;generation+=1
    if disk(root)+sum(p.stat().st_size for p in paths)>quota:
        raise Resource('final merge scratch guard')
    p=root/f'{tag}.bin'
    count=0
    with p.open('wb') as f:
        for k,a in T.merged(paths):
            f.write(T.ITEM.pack(k,a));count+=1
    for q in paths:q.unlink()
    return p,count


def disk(root):
    return sum(p.stat().st_size for p in root.iterdir() if p.is_file())


class Resource(RuntimeError):
    pass


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--workdir',required=True,type=Path)
    ap.add_argument('--disk-cap',type=int,default=6*1024**3)
    ap.add_argument('--pair-work-cap',type=int,default=2500000000)
    args=ap.parse_args()
    root=args.workdir.resolve();root.mkdir(parents=True,exist_ok=False)
    assert shutil.disk_usage(root).free>args.disk_cap+1024**3
    rec={}
    for f,h in FILES.items():
        z=(DIR/f).read_bytes()
        assert sha256(z).hexdigest()==h;rec[f]=json.loads(z)
    folder='h_spinor_1760_physical_join_v1';fn='device_report.json.basis.bin'
    assert T.hfile(A.R/folder/fn)==A.BINDS[f'{folder}/{fn}']
    G=A.load(folder,16392,(11,32,32),'i1',b'H1760MJ1',fn).astype(np.int64)
    C=A.load(folder,16392+11264,(32,32),'i1',b'H1760MJ1',fn).astype(np.int64)
    full,counts=A32.build(G)
    lines=full.splitlines()
    group_count,ker_count=map(int,lines[0].split())
    end=1+32*group_count+ker_count+2+sum(counts)
    tab='\n'.join(lines[:end])+'\n'
    assert int(lines[end])==4
    seed=root/'seed.bin'
    with seed.open('wb') as f:
        data=[]
        for row in lines[end+1:end+5]:
            *a,c=map(int,row.split())
            data.append((pack(a),c))
        for k,c in sorted(data):f.write(T.ITEM.pack(k,c))
    native=root/'angular'
    subprocess.run(['clang++','-O3','-std=c++17',str(SCRIPT.with_suffix('.cpp')),
                    '-o',str(native)],check=True)
    record=[]
    out={'schema':'p05-full32-nonminimal-metric-n32-ind-v1','prime':P,
         'bound_receipt_sha256':FILES,'request_cap':T.CAP,'angular_disk_cap':args.disk_cap,
         'per_power_pair_work_cap':args.pair_work_cap,'angular_table_sha256':sha256(tab.encode()).hexdigest()}
    try:
        cur=seed
        for heading,degree,fn in ((1,2,A32.coefficient_poly_order2),(0,3,A32.coefficient_poly_order3)):
            powers=[cur]
            for j in range(1,degree+1):
                reach=2*(degree-j+(3 if heading==1 else 0))
                pref=root/f'ar-{heading}-{j}'
                offered=powers[-1].stat().st_size//12
                T.report(f'axis {heading} power {j}: {offered} input terms, worst-case unmerged bytes <= {offered*595*12}')
                remaining=args.disk_cap-disk(root)
                if remaining<=0:raise Resource('angular disk guard')
                ret=subprocess.run([str(native),str(powers[-1]),str(pref),str(heading),
                    str(reach),str(remaining),str(args.pair_work_cap)],
                    input=tab,text=True,capture_output=True,check=True)
                msg,*nums=ret.stdout.split()
                d={'axis':heading,'power':j,'flips_left':reach,'status':msg,
                   **dict(zip(('processed','pair_words','runs','run_bytes','raw_chunk_peak','folded_chunk_peak'),
                              map(int,nums)))}
                record.append(d)
                T.report(str(d))
                if msg!='done':raise Resource(f'angular {msg} at axis {heading} power {j}')
                parts=sorted(root.glob(pref.name+'-*.bin'))
                assert len(parts)==d['runs']
                p,n=combine(root,f'power-{heading}-{j}',parts,args.disk_cap)
                powers.append(p)
                d.update(count=n,sha256=T.hfile(p))
                T.report(f'merged axis {heading} power {j}: {n}')
            polys=[]
            for j,(p,c) in enumerate(zip(powers,fn())):
                r=root/f'poly-{heading}-{j}.bin'
                coef=A32.rp(c)
                with r.open('wb') as f:
                    for k,a in T.items(p):
                        if limit_distance(k)<=(6 if heading==1 else 0) and (b:=a*coef%P):
                            f.write(T.ITEM.pack(k,b))
                polys.append(r)
                p.unlink()
            cur,n=combine(root,f'axis-{heading}',polys,args.disk_cap)
            record.append({'axis_completed':heading,'count':n,'sha256':T.hfile(cur)})
            T.report(f'completed heading {heading}: {n}')
        if n>8000000 or disk(root)+212*n>args.disk_cap:
            raise Resource(f'post-angular input guard: {n} terms; streaming scratch forecast {212*n} bytes')
        bra=root/'angular-bra.txt'
        with bra.open('w') as f:
            f.write('done independent axis Casimir polynomial\n')
            for k,c in T.items(cur):f.write(f'{k} {c}\n')
        oldmat=Path('/tmp/p05_n31_stream_20261203/cofactor-matrices.txt')
        exp=rec[next(iter(FILES))]['cofactor_matrices_sha256']
        if oldmat.exists() and T.hfile(oldmat)==exp:
            (root/'cofactor-matrices.txt').hardlink_to(oldmat)
        req,m=T.requests_once(root,bra,C)
        raw,verified,check,mat=T.evaluate(root,req,m)
        denom=rec['p05_full32_nonminimal_metric_frame_contraction-20261203.json']['finite_comparison_common_denominator']
        out.update(raw_independent_N32=raw,finite_comparison_independent_N32=-raw*pow(16*denom,-1,P)%P,
                   request_manifest=m,cofactor_checkpoints_sha256=check,integer_checks=verified,
                   cofactor_matrices_sha256=mat,
                   scope='Independent-axis coefficient only; conversion to full orthogonal frame is separate.')
    except Resource as e:
        out.update(bottleneck=str(e),scope='No independent-axis coefficient yet; no cofactor run if angular guard fired.')
    out['angular_stage_trace']=record
    print(json.dumps(out,indent=2))

if __name__=='__main__':main()
