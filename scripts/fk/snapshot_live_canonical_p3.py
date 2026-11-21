#!/usr/bin/env python3
"""Copy one independently hash-verified live bundle without touching its worker."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import time


def sha(b):
    return hashlib.sha256(b).hexdigest()


def live_worker_identity(pid, output, group):
    proc=Path('/proc')/str(pid)
    # Linux stat field 22 is the start time, after the parenthesized comm.
    stat=(proc/'stat').read_text().rsplit(')',1)[1].split()
    if stat[0] in ('Z','X'):
        raise RuntimeError(f'worker {pid} is not live')
    cmd=[os.fsdecode(x) for x in (proc/'cmdline').read_bytes().rstrip(b'\0').split(b'\0')]
    if (len(cmd)!=7 or cmd[1]!='adynkra-11d-second-momentum-p3-gpu-three-prime-worker'
            or (proc/'cwd'/cmd[4]).resolve()!=output):
        raise RuntimeError(f'worker {pid} does not target the requested canonical output')
    ids={}
    for i in range(3):
        path=output/'.locks'/f'p3-g{group}-p{i}.lock'
        s=path.stat()
        ids[(os.major(s.st_dev),os.minor(s.st_dev),s.st_ino)]=path.name
    held=set()
    for row in Path('/proc/locks').read_text().splitlines():
        f=row.split()
        if len(f)==8 and f[1:5]==['FLOCK','ADVISORY','WRITE',str(pid)]:
            major,minor,inode=f[5].split(':')
            held.add((int(major,16),int(minor,16),int(inode)))
    if not ids.keys()<=held:
        raise RuntimeError(f'worker {pid} does not own all three group-{group} locks')
    return {'start_ticks':int(stat[19]),'argv':cmd,'locks':list(ids.values()),
            'executable':str((proc/'exe').resolve())}


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('source',type=Path);a.add_argument('destination',type=Path)
    a.add_argument('--group',type=int,required=True);a.add_argument('--worker-pid',type=int,required=True)
    z=a.parse_args()
    where=z.source.resolve()
    identity=live_worker_identity(z.worker_pid,where,z.group)
    with (Path('/proc')/str(z.worker_pid)/'exe').open('rb') as exe:
        executable_sha256=hashlib.file_digest(exe,'sha256').hexdigest()
    job=Path('jobs')/f'p3-g{z.group}-mp012'
    manifest=(where/'p3-production-manifest.json').read_bytes()
    index=json.loads(manifest)
    field_jobs={p['prime_index']:p for p in index['jobs'] if p['group_index']==z.group}
    assert set(field_jobs)=={0,1,2}
    columns=field_jobs[0]['global_ordinals']
    assert columns and len(set(columns))==len(columns)
    assert all(q['global_ordinals']==columns for q in field_jobs.values())
    for _ in range(30):
        raw=(where/job/'checkpoint.json').read_bytes()
        q=json.loads(raw)
        assert q['group_index']==z.group
        assert q['next_word_ordinal']<q['primes'][0]['total_words']-2
        assert q['checkpoint_generation']==q['next_word_ordinal']
        assert q['bundle_id']==job.name
        assert len(q['primes'])==3 and q['state']=='running'
        assert [p['job']['prime_index'] for p in q['primes']]==[0,1,2]
        got={}
        retry=False
        for p in q['primes']:
            assert p['next_word_ordinal']==q['next_word_ordinal'] and p['next_batch_ordinal']==q['next_batch_ordinal']
            assert p['p2_batches_folded']==p['p3_batches_completed']==q['next_batch_ordinal']
            assert p['job']['group_index']==z.group
            f=field_jobs[p['job']['prime_index']]
            assert p['prime']==f['prime']
            assert [a['global_ordinal'] for a in p['artifacts']]==columns
            lane=where/'jobs'/f"p3-g{z.group}-p{p['job']['prime_index']}"/'partial'
            for a in p['artifacts']:
                k=Path(a['relative_path'])
                assert not k.is_absolute() and (where/k).resolve().is_relative_to(lane)
                assert k.name==f"generation-{q['checkpoint_generation']:08}-c{a['global_ordinal']}.adfxp3"
                try:s=(where/k).read_bytes()
                except FileNotFoundError:
                    retry=True
                    break
                assert s[:8]==b'ADFXP3P1' and sha(s)==a['artifact_sha256']
                got[k]=s
            if retry:break
        if retry:
            time.sleep(1)
            continue
        assert len(got)==3*len(columns)
        assert index['manifest_sha256']==q['manifest_sha256']
        if live_worker_identity(z.worker_pid,where,z.group)!=identity:
            raise RuntimeError('source worker identity changed during capture')
        for rel,data in {**got,job/'checkpoint.json':raw,Path('p3-production-manifest.json'):manifest}.items():
            out=z.destination/rel
            out.parent.mkdir(parents=True,exist_ok=True)
            out.write_bytes(data)
        out={'group':z.group,'next_word':q['next_word_ordinal'],'next_batch':q['next_batch_ordinal'],
             'checkpoint_sha256':sha(raw),'checkpoint_bundle_sha256':q['bundle_sha256'],
             'artifact_sha256':{str(k):sha(s) for k,s in got.items()},'source_pid':z.worker_pid,
             'source_identity':identity,'source_executable_sha256':executable_sha256,
             'columns':columns}
        (z.destination/'snapshot-receipt.json').write_text(json.dumps(out,indent=2)+'\n')
        print(json.dumps(out))
        return
    raise TimeoutError('live producer advanced during each candidate snapshot')


if __name__=='__main__':
    main()
