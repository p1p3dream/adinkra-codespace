#!/usr/bin/env python3
"""Resume independent N32 at verified A1 using bounded online angular merging."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import argparse,json,os,shutil,subprocess
import numpy as np

import p05_full32_nonminimal_metric_n32_ind as I
import p05_full32_nonminimal_metric_n32_preflight as Q
import p05_full32_nonminimal_metric_n31_stream as T
import p05_full32_nonminimal_metric_five_radical_euler as A

P,DIR=T.P,T.DIR
SCRIPT=Path(__file__).resolve()
DISK_CAP=6*1024**3
WORK_CAP=2500000000
CHUNK=180000
FILES={
 'p05_full32_nonminimal_metric_n32_ind-20261203.json':'2a6e53f73cb71da380a9972a9776214dc05c3218b43b740ee88b1381ae1135f5',
 'p05_full32_nonminimal_metric_n32_prefix_check-20261203.json':'74e734381aca2173f8ceb3e7db908a18fc22c3c80dc4924ef94a5540994b133d',
 'p05_full32_metric_independent_axis_transfer-20261203.json':'16e47bf28df5eecc624ee24034321a0c6183667c2cfd3856c51ccf8ef3439e72',
 'p05_full32_nonminimal_metric_frame_contraction-20261203.json':'9e3c49b94747d8c6c1362dc553e5705b0b022c0216ee62f637d724eff2ffce04',
}
EXPECTED_A1='ca5b5a3f5abbfafa629e2842225d4770da4537574b37fe7c2365416ef2d69496'
EXPECTED_B='7dacf4509b6e333ed3e9cbe9786aefa2864429e7bf35c2d68e53f2f02ec6a62e'


def outside_bytes(root,excluded):
    seen=set();acc=0
    for p in root.rglob('*'):
        if not p.is_file() or excluded in p.parents:continue
        s=p.stat()
        key=(s.st_dev,s.st_ino)
        if key in seen:continue
        seen.add(key);acc+=s.st_size
    return acc


def invoke(exe,p,folder,tab,axis,reach,bytes_cap,stop=0,chunk=CHUNK):
    token=sha256((T.hfile(p)+sha256(tab.encode()).hexdigest()+f':{axis}:{reach}').encode()).hexdigest()
    z=subprocess.run([str(exe),str(p),str(folder),str(axis),str(reach),str(bytes_cap),
                      str(WORK_CAP),token,str(stop),str(chunk)],input=tab,
                     stdout=subprocess.PIPE,text=True,check=True).stdout.split()
    d={'status':z[0], 'input_sha256':T.hfile(p),'manifest_binding':token,
       'manifest_sha256':T.hfile(folder/'manifest'),
       **dict(zip(('committed_inputs','committed_pair_words','flush_commits','peak_stage_disk_bytes','runs'),map(int,z[1:6])))}
    if z[0]=='done':
        out=folder/z[6]
        assert out.stat().st_size==12*int(z[7])
        d.update(final_terms=int(z[7]),final_sha256=T.hfile(out))
        return out,d
    return None,d


def test_resume(exe,p,root,tab):
    source=root/'resume-sample.bin'
    with p.open('rb') as f:source.write_bytes(f.read(12*1024))
    f,a=invoke(exe,source,root/'sample-uninterrupted',tab,0,2,2**26,chunk=2000)
    _,prefix=invoke(exe,source,root/'sample-resumed',tab,0,2,2**26,stop=399,chunk=2000)
    g,b=invoke(exe,source,root/'sample-resumed',tab,0,2,2**26,chunk=2000)
    assert prefix['status']=='paused' and prefix['committed_inputs']==399
    assert a['committed_inputs']==b['committed_inputs']==1024
    assert f.read_bytes()==g.read_bytes()
    return {'inputs':1024,'first_committed_prefix':399,'final_terms':a['final_terms'],
            'uninterrupted_and_resumed_final_sha256':a['final_sha256']}


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--old',required=True,type=Path)
    ap.add_argument('--workdir',required=True,type=Path)
    args=ap.parse_args()
    root=args.workdir.resolve()
    root.mkdir(parents=True,exist_ok=True)
    lock=root/'exclusive.lock'
    with lock.open('x') as f:f.write('one independent N32 online continuation\n')
    try:
        records={}
        for f,h in FILES.items():
            raw=(DIR/f).read_bytes()
            if sha256(raw).hexdigest()!=h:
                raise RuntimeError(f'input hash mismatch: {f}')
            records[f]=json.loads(raw)
        old,prefix,affine,frame=records.values()
        b,a=(args.old/'axis-1.bin'),(args.old/'power-0-1.bin')
        assert T.hfile(a)==EXPECTED_A1 and T.hfile(b)==EXPECTED_B
        assert prefix['exact_termwise_canonical_equality']
        for orig,alias in ((b,'Bpoly.bin'),(a,'A1.bin')):
            p=root/alias
            if not p.exists():p.hardlink_to(orig)
            assert T.hfile(p)==T.hfile(orig)
        b,a=root/'Bpoly.bin',root/'A1.bin'
        for k,h in A.BINDS.items():
            if 'susy_euler_polynomial' not in k:assert T.hfile(A.R/k)==h
        folder='h_spinor_1760_physical_join_v1';fn='device_report.json.basis.bin'
        G=A.load(folder,16392,(11,32,32),'i1',b'H1760MJ1',fn).astype(np.int64)
        C=A.load(folder,16392+11264,(32,32),'i1',b'H1760MJ1',fn).astype(np.int64)
        full,counts=Q.build(G)
        rows=full.splitlines();u,v=map(int,rows[0].split())
        tab='\n'.join(rows[:1+32*u+v+2+sum(counts)])+'\n'
        exe=root/'online'
        subprocess.run(['clang++','-O3','-std=c++17',str(SCRIPT.with_suffix('.cpp')),'-o',str(exe)],check=True)
        report={'schema':'p05-full32-nonminimal-metric-n32-online-v1','prime':P,
                'bound_receipt_sha256':FILES,'disk_cap':DISK_CAP,'request_cap':450000,
                'angular_chunk':CHUNK,'A1_terms':a.stat().st_size//12,
                'angular_table_sha256':sha256(tab.encode()).hexdigest(),
                'small_resume_validation':test_resume(exe,a,root,tab),'powers':[]}
        p=a
        for power in (2,3):
            stage=root/f'A{power}'
            cap=DISK_CAP-outside_bytes(root,stage)-16*1024*1024
            assert cap>0 and shutil.disk_usage(root).free>cap+1024**3
            q,d=invoke(exe,p,stage,tab,0,2*(3-power),cap)
            d.update(power=power,stage_cap=cap)
            report['powers'].append(d)
            T.report(str(d))
            if q is None:
                report['scope']='Bounded online angular continuation stopped. No independent-axis coefficient.'
                print(json.dumps(report,indent=2));return
            p=q
        powers=[b,a]+[root/f'A{j}'/next(
            f.name for f in (root/f'A{j}').iterdir() if f.name.startswith('run-'))
            for j in (2,3)]
        assert all(T.hfile(powers[i])==report['powers'][i-2]['final_sha256'] for i in (2,3))
        polys=[]
        for j,(p,c) in enumerate(zip(powers,Q.coefficient_poly_order3())):
            a=root/f'poly-{j}.bin'
            if outside_bytes(root,a)+p.stat().st_size>DISK_CAP-16*1024*1024:
                report['scope']='Angular polynomial disk forecast stopped before cofactors.'
                print(json.dumps(report,indent=2));return
            with a.open('wb') as f:
                for k,y in T.items(p):
                    if I.limit_distance(k)==0 and (b:=(Q.rp(c)*y)%P):
                        f.write(T.ITEM.pack(k,b))
            polys.append(a)
        projected,n=I.combine(root,'angular-poly',polys,DISK_CAP-16*1024*1024)
        report.update(angular_poly_terms=n,angular_poly_sha256=T.hfile(projected))
        if n>8000000 or outside_bytes(root,root/'unused')+212*n>DISK_CAP:
            report['scope']='Completed angular polynomial, stopped on cofactor input forecast; no coefficient.'
            print(json.dumps(report,indent=2));return
        bra=root/'angular-bra.txt'
        with bra.open('w') as f:
            f.write('done independent axis Casimir polynomial\n')
            for k,y in T.items(projected):f.write(f'{k} {y}\n')
        oldmat=Path('/tmp/p05_n31_stream_20261203/cofactor-matrices.txt')
        if oldmat.exists() and T.hfile(oldmat)=='2ad5cdec759e564687d3426c350766bdc16389214e61e0a5db64ec5e82971ff8':
            q=root/'cofactor-matrices.txt'
            if not q.exists():q.hardlink_to(oldmat)
        req,m=T.requests_once(root,bra,C)
        raw,checks,ch,ma=T.evaluate(root,req,m)
        independent=-raw*pow(16*frame['finite_comparison_common_denominator'],-1,P)%P
        orth=49961*(independent-8011)%P
        report.update(request_manifest=m,raw_independent_N32=raw,
                      independent_N32=independent,orthogonal_N32=orth,
                      switch_rule_partial_sum=(14564+16322*orth)%P,
                      cofactor_checks=checks,cofactor_checkpoints_sha256=ch,
                      cofactor_matrices_sha256=ma,
                      scope='Completed independent and orthogonal N32; not a projected scalar.')
        print(json.dumps(report,indent=2))
    finally:
        lock.unlink()

if __name__=='__main__':main()
