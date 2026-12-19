#!/usr/bin/env python3
"""N42-only independent-axis continuation using exact rank-one reversal."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import argparse,json,math,subprocess
import numpy as np

import p05_full32_nonminimal_metric_n32_online as O
import p05_full32_nonminimal_metric_n32_ind as I
import p05_full32_nonminimal_metric_n32_preflight as V
import p05_full32_nonminimal_metric_n32_native as Native
import p05_full32_nonminimal_metric_n31_stream as T
import p05_full32_nonminimal_metric_n32_prefix_check as Prefix
import p05_full32_nonminimal_metric_five_radical_euler as A

P,DIR=T.P,T.DIR
SCRIPT=Path(__file__).resolve()
FILES={
 'p05_full32_nonminimal_metric_n32_prefix_check-20261203.json':'74e734381aca2173f8ceb3e7db908a18fc22c3c80dc4924ef94a5540994b133d',
 'p05_full32_nonminimal_metric_n32_native-20261203.json':'26d3d88203c2698f9d079094016e483a85a2515474f908b7ca896c98799fd075',
 'p05_full32_metric_independent_axis_transfer-20261203.json':'16e47bf28df5eecc624ee24034321a0c6183667c2cfd3856c51ccf8ef3439e72',
 'p05_full32_nonminimal_metric_frame_contraction-20261203.json':'9e3c49b94747d8c6c1362dc553e5705b0b022c0216ee62f637d724eff2ffce04',
}


def eigen_checks():
    # S^9 zonal ODE gives f^(j)(1) as the falling Laplace polynomial.
    rows=[]
    for l in range(7):
        c=l*(l+8)
        ds=[Q(1)]
        for j in range(4):ds.append(ds[-1]*Q(c-j*(j+8),9+2*j))
        def coeff(k):
            return sum(Q((-2)**j*math.comb(6-j,k-j),math.factorial(j))*ds[j] for j in range(k+1))
        a,b=coeff(2),coeff(4)
        assert b==(-1)**l*a
        rows.append([l,str(a),str(b)])
    return rows


def keys(k):
    return (tuple((k>>(32+5*j))&31 for j in range(3))
            +tuple(j for j in range(32) if (k>>j)&1)+((k>>47)&31,))


def flipped_distance(s):
    return sum(s[j]>=16 for j in (0,1,2,11))+abs(sum(x<16 for x in s[3:11])-2)


def make_b(prefix,root):
    assert T.hfile(prefix)==Prefix.PREVIOUS_AXIS1_HASH
    f=root/'B-opposite.bin'
    count=0
    with f.open('wb') as w:
        for k,c in T.items(prefix):
            if flipped_distance(keys(k))<=4:
                w.write(T.ITEM.pack(k,c));count+=1
    return f,count


def flip_final(inp,root,W,cap):
    cols=np.argmax(abs(W),axis=1)
    sg=np.array([W[i,j] for i,j in enumerate(cols)])
    assert np.count_nonzero(W)==32 and all((i<16)!=(j<16) for i,j in enumerate(cols))
    buf={}
    runs=[]
    n=0
    fac=2*pow(99,-1,P)%P
    for k,c in T.items(inp):
        old=keys(k)
        assert flipped_distance(old)==0
        mov=tuple(int(cols[i]) for i in old)
        sgn=math.prod(int(sg[i]) for i in old)
        th=mov[3:11]
        sgn*=(-1)**sum(i>j for q,i in enumerate(th) for j in th[q+1:])
        lam=sorted(mov[:3])
        assert lam[0]>=16 and mov[-1]>=16 and sum(x<16 for x in th)==6
        key=sum(1<<i for i in th)+sum(v<<(32+5*j) for j,v in enumerate(lam))+(mov[-1]<<47)
        assert key not in buf
        buf[key]=c*sgn*fac%P
        n+=1
        if len(buf)>=210000:
            if I.disk(root)+len(buf)*12>cap:raise I.Resource('flip run disk guard')
            runs.append(T.spill(root,'flip',len(runs),buf));buf={}
    if buf:
        if I.disk(root)+len(buf)*12>cap:raise I.Resource('flip tail disk guard')
        runs.append(T.spill(root,'flip',len(runs),buf))
    result,counts=I.combine(root,'angular-N42',runs,cap)
    assert counts==n
    return result,n


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--old-n32',type=Path,required=True)
    ap.add_argument('--workdir',type=Path,required=True)
    args=ap.parse_args()
    root=args.workdir.resolve()
    root.mkdir(parents=True,exist_ok=False)
    with (root/'exclusive.lock').open('x') as f:f.write('one N42 run\n')
    try:
        receipts={}
        for f,h in FILES.items():
            raw=(DIR/f).read_bytes();assert sha256(raw).hexdigest()==h
            receipts[f]=json.loads(raw)
        assert receipts[next(iter(FILES))]['exact_termwise_canonical_equality']
        n32=receipts['p05_full32_nonminimal_metric_n32_native-20261203.json']
        assert n32['switch_rule_partial_sum']==42444
        for k,h in A.BINDS.items():
            if 'susy_euler_polynomial' not in k:assert T.hfile(A.R/k)==h
        fn='device_report.json.basis.bin';folder='h_spinor_1760_physical_join_v1'
        G=A.load(folder,16392,(11,32,32),'i1',b'H1760MJ1',fn).astype(np.int64)
        C=A.load(folder,16392+11264,(32,32),'i1',b'H1760MJ1',fn).astype(np.int64)
        assert np.array_equal((C@(G[0]-G[1]))[16:,16:],2*np.eye(16,dtype=int))
        w=G[0]@G[2]
        assert np.array_equal(w@w,np.eye(32,dtype=int))
        full,counts=V.build(G)
        lines=full.splitlines()
        q,r=map(int,lines[0].split())
        tab='\n'.join(lines[:1+32*q+r+2+sum(counts)])+'\n'
        old=args.old_n32/'Bpoly.bin'
        b,kept=make_b(old,root)
        assert kept>0
        exe=root/'online'
        subprocess.run(['clang++','-O3','-std=c++17',str(SCRIPT.with_name(
            'p05_full32_nonminimal_metric_n32_online.cpp')),'-o',str(exe)],check=True)
        out={'schema':'p05-full32-nonminimal-metric-n42-reversal-v1','prime':P,
             'bound_receipt_sha256':FILES,'disk_cap':O.DISK_CAP,'live_request_cap':450000,
             'rank_one_reversal_modes':eigen_checks(),
             'Bpoly_source_sha256':T.hfile(old),'Bpoly_flipped_eligible_terms':kept,
             'Bpoly_flipped_eligible_sha256':T.hfile(b),'powers':[]}
        try:
            for j,reach in ((1,-3),(2,-1)):
                st=root/f'flipped-A{j}'
                budget=O.DISK_CAP-O.outside_bytes(root,st)-16*1024**2
                assert budget>0
                a,d=O.invoke(exe,b,st,tab,0,reach,budget)
                d.update(power=j,flipped_distance_remaining=-reach-1,stage_quota=budget)
                out['powers'].append(d)
                T.report(str(d))
                if a is None:
                    out['scope']='Flipped angular stage stopped at its committed checkpoint; no coefficient.'
                    print(json.dumps(out,indent=2));return
                b=a
            ang,n=flip_final(b,root,w,O.DISK_CAP-16*1024**2)
            out.update(flipped_angular_terms=n,flipped_angular_sha256=T.hfile(ang))
        except I.Resource as e:
            out.update(bottleneck=str(e),scope='Bounded angular stop; no coefficient.')
            print(json.dumps(out,indent=2));return
        terminal=root/'native'
        subprocess.run(['clang++','-O3','-std=c++17',str(SCRIPT.with_name(
            'p05_full32_nonminimal_metric_n32_native.cpp')),'-o',str(terminal)],check=True)
        p=ang
        out['native_stages']=[]
        for mode in ('top','requests'):
            st=root/mode
            budget=O.DISK_CAP-O.outside_bytes(root,st)-16*1024**2
            assert budget>0
            r,d=Native.run(terminal,mode,p,st,Native.env(C),budget)
            d.update(mode=mode,stage_quota=budget)
            out['native_stages'].append(d)
            T.report(str(d))
            if r is None:
                out['scope']='Native guard stopped at a committed checkpoint; no coefficient.'
                print(json.dumps(out,indent=2));return
            p=r
        mat=Path('/tmp/p05_n31_stream_20261203/cofactor-matrices.txt')
        if mat.exists() and T.hfile(mat)=='2ad5cdec759e564687d3426c350766bdc16389214e61e0a5db64ec5e82971ff8':
            (root/'cofactor-matrices.txt').hardlink_to(mat)
        m={'sha256':T.hfile(p),'requests':p.stat().st_size//12}
        z,checks,ch,matsha=T.evaluate(root,p,m)
        denom=receipts['p05_full32_nonminimal_metric_frame_contraction-20261203.json']['finite_comparison_common_denominator']
        ind=-z*pow(16*denom,-1,P)%P
        orth=49961*(ind-40996)%P
        out.update(request_manifest=m,raw_independent_N42=z,independent_N42=ind,
                   orthogonal_N42=orth,switch_rule_partial_sum=(42444+16197*orth)%P,
                   integer_reference_checks=checks,cofactor_checkpoints_sha256=ch,
                   cofactor_matrices_sha256=matsha,
                   scope='Completed independent and orthogonal N[4,2] only, not the projected scalar.')
        print(json.dumps(out,indent=2))
    finally:
        (root/'exclusive.lock').unlink()

if __name__=='__main__':main()
