#!/usr/bin/env python3
"""Archive only completed, digest-bound literal highest-weight operand packets."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tarfile

def read(path):
    return json.loads(path.read_bytes())


def streamed_hash(stream):
    h=hashlib.sha256()
    count=0
    while data:=stream.read(1<<20):
        h.update(data)
        count+=len(data)
    return h.hexdigest(),count


def identity(path):
    s=path.lstat()
    assert path.is_file() and not path.is_symlink()
    return s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns


def verify_archive(archive,expected):
    with subprocess.Popen(['zstd','-qdc',str(archive)],stdout=subprocess.PIPE) as z:
        found={}
        with tarfile.open(fileobj=z.stdout,mode='r|') as tf:
            for m in tf:
                assert m.isfile() and m.name in expected and m.name not in found
                f=tf.extractfile(m)
                assert f is not None
                dig,n=streamed_hash(f)
                assert (dig,n)==expected[m.name] and n==m.size
                found[m.name]=dig
        # Consume tar padding before checking the decompressor's exit code.
        for _ in iter(lambda:z.stdout.read(1<<20),b''):
            pass
        assert z.wait()==0 and set(found)==set(expected)
    with archive.open('rb') as h:
        return streamed_hash(h)[0]


def make_archive(raw,archive):
    temp=archive.with_suffix('.zst.tmp')
    with temp.open('xb') as f:
        with subprocess.Popen(['tar','-C',str(raw),'-cf','-','input.bin','plan.bin'],
                              stdout=subprocess.PIPE,env=os.environ|{'COPYFILE_DISABLE':'1'}) as tar:
            subprocess.run(['zstd','-q','-T1','-3','-c'],stdin=tar.stdout,stdout=f,check=True)
            assert tar.wait()==0
        f.flush()
        os.fsync(f.fileno())
    return temp


def publish(path,data):
    tmp=path.with_suffix('.json.tmp')
    with tmp.open('w') as f:
        json.dump(data,f,sort_keys=True,indent=2)
        f.write('\n')
        f.flush()
        os.fsync(f.fileno())
    tmp.replace(path)
    f=os.open(path.parent,os.O_RDONLY)
    try:
        os.fsync(f)
    finally:
        os.close(f)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for x in ('stage','gpu','raw','archive'):p.add_argument(x,type=Path)
    p.add_argument('--limit',type=int,default=8)
    p.add_argument('--retire-verified-scratch',action='store_true')
    a=p.parse_args()
    assert a.limit>0
    a.archive.mkdir(parents=True,exist_ok=True)
    raw=a.raw.resolve(strict=True)
    assert a.archive.resolve()!=raw and not a.archive.resolve().is_relative_to(raw)
    if a.retire_verified_scratch:
        # This switch is deliberately restricted to regenerated scratch,
        # never a repo artifact, source file, or a publication directory.
        assert raw.name=='all' and raw.parent.name.startswith('fk-g15-literal-close.')
        assert raw.is_relative_to(Path('/tmp').resolve())
    gpu=a.gpu.read_bytes()
    stage=a.stage.read_bytes()
    S,G=map(json.loads,(stage,gpu))
    assert S['source_grade']==G['source_grade']==15
    assert S['prime']==G['prime']==257 and S['inputs']==G['inputs']
    expected={tuple(q['doubled_highest_weight']):q for q in S['blocks']}
    manifest=a.archive/'manifest.json'
    accumulated=read(manifest) if manifest.exists() else {
        'schema':'11d-grade15-verified-operands-archive-v1','grade':15,'blocks':{}}
    assert accumulated['grade']==15
    done=accumulated['blocks']
    candidates=[]
    for r in G['blocks']:
        w=tuple(r['doubled_highest_weight']);s=expected[w]
        name='w-'+'_'.join(map(str,w))
        if name in done:
            continue
        assert all(s[k]==r[k] for k in ('input_sha256','plan_sha256','raw_target_with_redundant_U','sampled_source_count'))
        if r['joint_rank_lower_bound']!=s['highest_weight_joint_target_ceiling']:
            continue
        assert r['all_simple_raising_residuals_verified']
        assert r['GPU_projector']['simple_raising_residual']==0
        assert r['GPU_rank']['rank']==r['joint_rank_lower_bound']
        home=raw/name
        first=identity(home/'input.bin')
        second=identity(home/'plan.bin')
        assert first[2]==2*s['raw_target_with_redundant_U']*s['sampled_source_count']
        candidates.append((first[2]+second[2],name,home,r,first,second))
    for total,name,home,r,first,second in sorted(candidates,reverse=True)[:a.limit]:
        p=a.archive/(name+'.tar.zst')
        assert not p.exists()
        E={'input.bin':(r['input_sha256'],first[2]),'plan.bin':(r['plan_sha256'],second[2])}
        temp=make_archive(home,p)
        digest=verify_archive(temp,E)
        temp.replace(p)
        with p.open('rb') as f:
            assert f.read(4)==bytes.fromhex('28b52ffd')
        assert identity(home/'input.bin')==first and identity(home/'plan.bin')==second
        q=dict(doubled_highest_weight=r['doubled_highest_weight'],
               exact_grade15_unit_rank=r['joint_rank_lower_bound'],
               raw_sizes_and_sha256={k:[n,h] for k,(h,n) in E.items()},
               archive_file=p.name,archive_sha256=digest,
               original_bytes=total,archive_bytes=p.stat().st_size,
               stage_snapshot_sha256=hashlib.sha256(stage).hexdigest(),
               gpu_snapshot_sha256=hashlib.sha256(gpu).hexdigest(),
               verified_from_independent_decompression=True,retired_generated_raw=False)
        done[name]=q
        publish(manifest,accumulated)
        if a.retire_verified_scratch:
            for k in E:
                (home/k).unlink()
            q['retired_generated_raw']=True
            publish(manifest,accumulated)
        print(name,total,p.stat().st_size,q['retired_generated_raw'],flush=True)


if __name__=='__main__':
    main()
