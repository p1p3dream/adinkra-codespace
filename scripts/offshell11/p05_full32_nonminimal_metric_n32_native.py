#!/usr/bin/env python3
"""Complete the saved N32 angular polynomial without angular replay or a text bra."""
from collections import defaultdict,Counter
from hashlib import sha256
from pathlib import Path
import argparse,json,struct,subprocess
import numpy as np

import p05_full32_nonminimal_metric_n32_online as O
import p05_full32_nonminimal_metric_n31_stream as T
import p05_full32_nonminimal_metric_frame_contraction as F
import p05_full32_nonminimal_metric_five_radical_euler as A

P,DIR=F.P,F.DIR
SCRIPT=Path(__file__).resolve()
FILES={
 'p05_full32_nonminimal_metric_n32_online-20261203.json':
  '70c3e11fb1f64014e515386d8f2bf59afac6335e4a48a12507986fd6cf6a3e9c',
 'p05_full32_metric_independent_axis_transfer-20261203.json':
  '16e47bf28df5eecc624ee24034321a0c6183667c2cfd3856c51ccf8ef3439e72',
 'p05_full32_nonminimal_metric_frame_contraction-20261203.json':
  '9e3c49b94747d8c6c1362dc553e5705b0b022c0216ee62f637d724eff2ffce04',
 'p05_full32_metric_radial_switch_rule-20261203.json':
  'a13eae7a5725b49072bd3a86f695b1ce4f79c71ec014440601fedfd34f1bab07',
}
CHUNK=350000


def env(C):
    return ' '.join(map(str,[pow(40,-1,P),pow(2880,-1,P),pow(4,-1,P),*C.ravel()]))+'\n'


def run(exe,mode,inp,root,tab,quota,chunk=CHUNK,pause=0):
    digest=T.hfile(inp)
    token=sha256(f'{mode}:{digest}:{sha256(tab.encode()).hexdigest()}'.encode()).hexdigest()
    z=subprocess.run([str(exe),mode,str(inp),str(root),str(quota),token,str(pause),str(chunk)],
                     input=tab,text=True,stdout=subprocess.PIPE,check=True).stdout.split()
    status=z.pop(0)
    d={'status':status,'input_sha256':digest,'manifest_sha256':T.hfile(root/'manifest'),
       **dict(zip(('committed_inputs','complete_groups','flush_commits',
                   'peak_stage_disk_bytes','remaining_runs'),map(int,z[:5])))}
    if status=='done':
        p=root/z[5]
        assert p.stat().st_size==12*int(z[6])
        d.update(final_terms=int(z[6]),final_sha256=T.hfile(p))
        return p,d
    return None,d


def decode(k):
    return (tuple((k>>(32+5*j))&31 for j in range(3))
            +tuple(j for j in range(32) if (k>>j)&1)+((k>>47)&31,))


def sample_test(exe,main,root,C,tab,matroot):
    # Construct a real sample in which a top group occurs on both sides
    # of a deliberately tiny chronological input/spill boundary.
    records={}
    for _,(k,a) in zip(range(128),T.items(main)):records[k]=a
    assert len(records)==128
    # Two distinct active-lambda supports per selected actual theta/spectator
    # group force a top group to cross chronological spill boundaries.
    for k,a in list(records.items())[:8]:
        fixed=k&~(((1<<15)-1)<<32)
        for mono,mul in (((29,30,31),3),((28,29,30),7)):
            kk=fixed|sum(j<<(32+5*i) for i,j in enumerate(mono))
            records.setdefault(kk,a*mul%P)
    items=list(enumerate(sorted(records.items())))
    keyed=Counter()
    seen=defaultdict(set)
    buf=Counter()
    index=0
    def flush():
        nonlocal index
        for group,_,_ in buf:seen[group].add(index)
        buf.clear();index+=1
    for pos,(k,a) in items:
        z=decode(k);w=z[3:11];v=z[-1]
        keyed[z]=a
        if len(buf)+2>2:flush()
        for i,j in enumerate(w):
            if j>=16:
                group=(w[:i]+w[i+1:],v)
                # The key refines this group by its exact four-lambda monomial.
                key=(group,tuple(sorted(z[:3]+(j,))),0)
                F.push(buf,key,(-1)**i*a)
    flush()
    assert any(len(ids)>1 for ids in seen.values())
    bra=root/'sample.bin'
    with bra.open('wb') as f:
        for _,(k,a) in items:f.write(T.ITEM.pack(k,a))
    top,t=run(exe,'top',bra,root/'sample-top',tab,64*2**20,chunk=2)
    assert t['committed_inputs']==len(items) and t['flush_commits']>1
    direct,d=run(exe,'requests',top,root/'sample-direct',tab,64*2**20,chunk=18000)
    _,p=run(exe,'requests',top,root/'sample-resumed',tab,64*2**20,chunk=18000,pause=11)
    assert p['status']=='paused' and p['complete_groups']==11
    resumed,r=run(exe,'requests',top,root/'sample-resumed',tab,64*2**20,chunk=18000)
    assert direct.read_bytes()==resumed.read_bytes()
    req,stats=F.residual_read(C,keyed)
    assert {T.enc(w+l):c for (w,l),c in req.items()}==dict(T.items(direct))
    assert len(req)==r['final_terms']
    ref=F.evaluator()(req)[0][1]
    # Evaluate the identical requests with the native sparse cofactor stage.
    e=root/'cofactor-sample'
    subprocess.run(['clang++','-O3','-std=c++17',str(SCRIPT.with_name(
        'p05_full32_nonminimal_metric_stream_cofactor.cpp')),'-o',str(e)],check=True)
    mat=T.matrices(matroot)
    z=subprocess.run([str(e),str(mat),str(resumed),'4096'],
                     text=True,capture_output=True,check=True).stdout.splitlines()[-1].split()
    assert z[0]=='done' and int(z[1])==len(req) and int(z[2])==ref
    return {'input_terms':len(items),'top_groups_crossing_actual_spills':sum(len(v)>1 for v in seen.values()),
            'top_spills_committed':t['flush_commits'],'resume_complete_groups':11,
            'resumed_request_sha256':r['final_sha256'],'direct_shape':stats,
            'reference_and_native_final_modular_scalar':ref}


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--angular',required=True,type=Path)
    ap.add_argument('--workdir',required=True,type=Path)
    args=ap.parse_args()
    root=args.workdir.resolve();root.mkdir(parents=True,exist_ok=True)
    lock=root/'exclusive.lock'
    with lock.open('x') as f:f.write('one native N32 cofactor continuation\n')
    try:
        rec={}
        for f,h in FILES.items():
            raw=(DIR/f).read_bytes();assert sha256(raw).hexdigest()==h
            rec[f]=json.loads(raw)
        angular=rec[next(iter(FILES))]
        source=args.angular.resolve()
        assert T.hfile(source)==angular['angular_poly_sha256']
        assert source.stat().st_size==12*angular['angular_poly_terms']
        # Retain but budget the saved angular stage; never recreate it.
        old_bytes=O.outside_bytes(source.parent,source.parent/'unused')
        assert old_bytes<O.DISK_CAP
        for k,h in A.BINDS.items():
            if 'susy_euler_polynomial' not in k:assert T.hfile(A.R/k)==h
        folder='h_spinor_1760_physical_join_v1';fname='device_report.json.basis.bin'
        G=A.load(folder,16392,(11,32,32),'i1',b'H1760MJ1',fname).astype(np.int64)
        C=A.load(folder,16392+11264,(32,32),'i1',b'H1760MJ1',fname).astype(np.int64)
        assert np.array_equal((C@(G[0]-G[1]))[16:,16:],2*np.eye(16,dtype=int))
        assert np.array_equal(C.T,-C) and (np.count_nonzero(C,axis=1)==1).all()
        exe=root/'native'
        subprocess.run(['clang++','-O3','-std=c++17',str(SCRIPT.with_suffix('.cpp')),
                        '-o',str(exe)],check=True)
        oldmat=Path('/tmp/p05_n31_stream_20261203/cofactor-matrices.txt')
        if oldmat.exists() and T.hfile(oldmat)=='2ad5cdec759e564687d3426c350766bdc16389214e61e0a5db64ec5e82971ff8':
            p=root/'cofactor-matrices.txt'
            if not p.exists():p.hardlink_to(oldmat)
        tab=env(C)
        valid=sample_test(exe,source,root,C,tab,root)
        T.report(f'native final scalar small-stream validation {valid}')
        out={'schema':'p05-full32-nonminimal-metric-n32-native-v1',
             'bound_receipt_sha256':FILES,'prime':P,'disk_guard':O.DISK_CAP,
             'angular_checkpoint_sha256':angular['angular_poly_sha256'],
             'live_request_cap':450000,'native_chunk':CHUNK,'validation':valid,'stages':[]}
        p=source
        for mode in ('top','requests'):
            st=root/mode
            have=old_bytes+O.outside_bytes(root,st)
            quota=O.DISK_CAP-have-16*1024**2
            assert quota>0
            q,d=run(exe,mode,p,st,tab,quota)
            d.update(mode=mode,stage_quota=quota);out['stages'].append(d)
            T.report(str(d))
            if q is None:
                out['scope']=f'Native {mode} guard stopped at the committed state; no cofactor value.'
                print(json.dumps(out,indent=2));return
            p=q
        m={'sha256':T.hfile(p),'requests':p.stat().st_size//12}
        raw,checks,ch,mat=T.evaluate(root,p,m)
        frame=rec['p05_full32_nonminimal_metric_frame_contraction-20261203.json']
        independent=-raw*pow(16*frame['finite_comparison_common_denominator'],-1,P)%P
        orth=49961*(independent-8011)%P
        out.update(request_manifest=m,raw_independent_N32=raw,independent_N32=independent,
                   orthogonal_N32=orth,switch_rule_partial_sum=(14564+16322*orth)%P,
                   integer_reference_checks=checks,cofactor_checkpoints_sha256=ch,
                   cofactor_matrices_sha256=mat,
                   scope='Completed independent-axis and orthogonal N[3,2] only, not the projected scalar.')
        print(json.dumps(out,indent=2))
    finally:
        lock.unlink()

if __name__=='__main__':main()
