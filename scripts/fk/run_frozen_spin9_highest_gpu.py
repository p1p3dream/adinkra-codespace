#!/usr/bin/env python3
"""Verify input digests and solve the actual highest-weight probe on device."""
import argparse
import fcntl
import hashlib
from io import BytesIO
import json
from pathlib import Path
import os
import shlex
import subprocess
import tarfile
import time

from run_g27_cartan_stonkbot import publish
from verify_descendant_prolongation_certificate import sha


def preserve_operands(archive,dest,weight,expected):
    """Atomically preserve the exact transferred bytes, then verify extraction."""
    dest.mkdir(parents=True,exist_ok=True)
    file=dest/('w-'+'_'.join(map(str,weight))+'.tar.gz')
    tmp=file.with_suffix(f'.tmp.{os.getpid()}')
    packet=file if file.exists() else tmp
    if packet==tmp:
        with tmp.open('xb') as out:out.write(archive.getbuffer())
    with tarfile.open(packet,'r:gz') as tf:
        assert {x.name for x in tf.getmembers()}==set(expected)
        for name,want in expected.items():
            f=tf.extractfile(name)
            assert f is not None
            dig=hashlib.sha256()
            for z in iter(lambda:f.read(1<<20),b''):dig.update(z)
            assert dig.hexdigest()==want
    digest=sha(packet)
    if packet==tmp:tmp.replace(file)
    return file.name,digest


def resume_archived(stage,report,archive, smaller):
    """Resume only hash-verified exact operand packets, never a bare report."""
    s,b=(json.loads(p.read_bytes()) for p in (stage,report))
    assert s['source_grade']==b['source_grade']
    assert s['prime']==b['prime']==257 and s['inputs']==b['inputs']
    assert b['schema']=='11d-frozen-null-literal-spin9-highest-GPU-v2'
    S={tuple(r['doubled_highest_weight']):r for r in s['blocks']}
    done={}
    for q in b['blocks']:
        w=tuple(q['doubled_highest_weight'])
        assert w not in done and all(q[k]==v for k,v in S[w].items())
        cap=q['highest_weight_joint_target_ceiling']
        assert q.get('independent_structural_cap_override',cap)==smaller.get(w,cap)
        assert q['joint_rank_lower_bound']==q['GPU_rank']['rank']<=smaller.get(w,cap)
        assert q['all_simple_raising_residuals_verified']
        assert q['GPU_projector']['simple_raising_residual']==0
        name='w-'+'_'.join(map(str,w))+'.tar.gz'
        assert q['operand_archive_file']==name
        p=archive/name
        assert not p.is_symlink() and sha(p)==q['operand_archive_sha256']
        with tarfile.open(p,'r:gz') as tf:
            assert len(tf.getmembers())==2 and {m.name for m in tf.getmembers()}=={'input.bin','plan.bin'}
            for k in ('input','plan'):
                m=tf.getmember(k+'.bin')
                assert m.isfile()
                if k=='input':
                    assert m.size==2*q['raw_target_with_redundant_U']*q['sampled_source_count']
                f=tf.extractfile(m)
                assert f is not None
                h=hashlib.sha256()
                for packet in iter(lambda:f.read(1<<20),b''):
                    h.update(packet)
                assert h.hexdigest()==q[k+'_sha256']
        done[w]=q
    return done


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('staged','files','output'):p.add_argument(k,type=Path)
    p.add_argument('--count',type=int,required=True)
    p.add_argument('--deadline',type=int,default=3600)
    p.add_argument('--host',default='brandon@stonkbot')
    p.add_argument('--remote',default='/tmp/fk-g27-gpu-rank-20261119')
    p.add_argument('--resident',help='Explicit remote path for the projection-plus-rank binary.')
    p.add_argument('--rank-ceilings',type=Path,
                   help='Optional independently proved smaller ceilings, keyed by comma-separated doubled weight.')
    p.add_argument('--archive-operands',type=Path,
                   help='Archive and verify each transferred operand packet before removing its generated scratch files.')
    a=p.parse_args()
    smaller={tuple(map(int,k.split(','))):int(v) for k,v in
             json.loads(a.rank_ceilings.read_text()).items()} if a.rank_ceilings else {}
    assert not smaller or a.resident
    expiry=time.monotonic()+a.deadline
    done={}
    # Archive mode retires raw operands, so it must resume authenticated
    # packets instead of reopening a published prefix's generated scratch.
    # The lease also serializes early batches and the deferred full consumer.
    lease=None
    if a.archive_operands:
        lease=a.output.with_suffix('.archive.lock').open('ab')
        while True:
            try:
                fcntl.flock(lease,fcntl.LOCK_EX|fcntl.LOCK_NB)
                break
            except BlockingIOError:
                if time.monotonic()>expiry:
                    raise TimeoutError('waiting for verified-archive output lease')
                time.sleep(2)
        if a.output.exists():
            done=resume_archived(a.staged,a.output,a.archive_operands,smaller)
            print('authenticated archived prefix',len(done),flush=True)
    assert len(done)<=a.count
    while len(done)<a.count:
        if time.monotonic()>expiry:raise TimeoutError((len(done),a.count))
        if not a.staged.exists():
            time.sleep(2);continue
        x=json.loads(a.staged.read_bytes())
        assert x['prime']==257
        targets=[q for q in x['blocks'] if tuple(q['doubled_highest_weight']) not in done][:a.count-len(done)]
        if not targets:
            time.sleep(2);continue
        for q in targets:
            w=tuple(q['doubled_highest_weight'])
            home=a.files/('w-'+'_'.join(map(str,w)))
            for k in ('input','plan'):assert sha(home/f'{k}.bin')==q[f'{k}_sha256']
            archive=BytesIO()
            with tarfile.open(fileobj=archive,mode='w:gz',compresslevel=1) as tf:
                for k in ('input','plan'):tf.add(home/f'{k}.bin',arcname=f'{k}.bin')
            m,n=q['raw_target_with_redundant_U'],q['sampled_source_count']
            start=(f'cd {shlex.quote(a.remote)} && D=$(mktemp -d ./spin9-actual.XXXXXXXX) && '
                 "trap 'rm -f -- \"$D/input.bin\" \"$D/plan.bin\" \"$D/projected.bin\"; rmdir -- \"$D\"' EXIT && "
                 'tar -xzf - -C "$D" && sha256sum "$D/input.bin" "$D/plan.bin" && ')
            cap=q['highest_weight_joint_target_ceiling']
            exact_cap=smaller.get(w,cap)
            assert 0 < exact_cap <= cap
            if a.resident:
                assert q.get('literal_precursor_no_curvature_rows'), 'explicit literal structural rank bound needed'
                cmd=start+f'{shlex.quote(a.resident)} "$D/plan.bin" "$D/input.bin" {min(m,n,exact_cap)}'
            else:
                cmd=(start+'./gpu_spin9_highest257 "$D/plan.bin" "$D/input.bin" "$D/projected.bin" && '
                     f'./gpu_rank257 {n} {m} "$D/projected.bin" && sha256sum "$D/projected.bin"')
            started=time.monotonic()
            z=subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=10',a.host,cmd],
                             input=archive.getbuffer(),capture_output=True,check=True,timeout=600)
            lines=z.stdout.decode().splitlines()
            assert len(lines)==(4 if a.resident else 5),lines
            assert lines[0].split()[0]==q['input_sha256'] and lines[1].split()[0]==q['plan_sha256']
            P,R=json.loads(lines[2]),json.loads(lines[3])
            assert (P['rows'],P['columns'],P['simple_raising_residual'])==(m,n,0)
            assert (R['rows'],R['columns'],R['prime'])==(n,m,257)
            h=q['highest_weight_target_multiplicities']
            rk=R['rank']
            assert 0<=rk<=exact_cap
            if a.resident:
                assert R['resident_input_bytes']==2*m*n
                assert R['structural_rank_cap']==min(m,n,exact_cap) and not R['projected_matrix_exported']
            done[w]={**q,'joint_rank_lower_bound':rk,'rank_omitting_U':None,
                     'actual_U_conditioned_rank_lower_bound':max(0,rk-h['head']-h['T_b']),
                     'all_simple_raising_residuals_verified':True,'GPU_projector':P,'GPU_rank':R,
                     'projected_u16_sha256':None if a.resident else lines[4].split()[0],
                     'separate_projection_transfer_and_reload_eliminated':bool(a.resident),
                     'ssh_upload_and_worker_wall_seconds':time.monotonic()-started}
            if exact_cap != cap:
                done[w]['independent_structural_cap_override']=exact_cap
            if a.archive_operands:
                packet,digest=preserve_operands(archive,a.archive_operands,w,
                    {f'{k}.bin':q[f'{k}_sha256'] for k in ('input','plan')})
                done[w].update(operand_archive_file=packet,operand_archive_sha256=digest)
            publish(a.output,{'schema':'11d-frozen-null-literal-spin9-highest-GPU-v2',
                             'prime':257,'source_grade':x.get('source_grade',25),
                             'inputs':x['inputs'],'blocks':list(done.values())})
            if a.archive_operands:
                assert a.files.resolve() not in (a.archive_operands.resolve(),a.output.parent.resolve())
                for k in ('input','plan'):
                    f=home/f'{k}.bin'
                    assert f.is_file() and not f.is_symlink()
                    f.unlink()
            print(w,rk,q['highest_weight_joint_target_ceiling'],P['seconds'],R['solve_event_seconds'],flush=True)


if __name__=='__main__':
    main()
