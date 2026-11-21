#!/usr/bin/env python3
"""Verify a stopped three-prime checkpoint against its committed event and lane bytes."""
import argparse
from hashlib import file_digest
import json
from pathlib import Path


def digest(p):
    with p.open('rb') as f:
        return file_digest(f,'sha256').hexdigest()


def verify(source,group):
    source=source.resolve()
    p=source/'jobs'/f'p3-g{group}-mp012'
    q=json.loads((p/'checkpoint.json').read_text())
    index=json.loads((source/'p3-production-manifest.json').read_text())
    current=q['next_word_ordinal']
    batch=q['next_batch_ordinal']
    assert q['group_index']==group and q['checkpoint_generation']==current and q['state']=='running'
    assert q['manifest_sha256']==index['manifest_sha256']
    jobs={j['prime_index']:j for j in index['jobs'] if j['group_index']==group}
    assert sorted(jobs)==[0,1,2]
    R=[]
    with (p/'events.jsonl').open() as f:
        for line in f:
            try:d=json.loads(line)
            except json.JSONDecodeError:
                assert not line.endswith('\n')
                continue
            if d.get('event')=='bundle_word_checkpoint':
                R.append(d)
    assert R and R[-1]['checkpoint_generation']==current and R[-1]['bundle_sha256']==q['bundle_sha256']
    assert R[-1]['next_word_ordinal']==current and R[-1]['next_batch_ordinal']==batch
    assert [d['job']['prime_index'] for d in q['primes']]==[0,1,2]
    out={}
    for j,a in enumerate(q['primes']):
        assert a['job']['group_index']==group and a['prime']==jobs[j]['prime']
        assert a['next_word_ordinal']==current and a['next_batch_ordinal']==a['p2_batches_folded']==a['p3_batches_completed']==batch
        assert [c['global_ordinal'] for c in a['artifacts']]==jobs[j]['global_ordinals']
        for r in a['artifacts']:
            k=Path(r['relative_path'])
            f=source/k
            assert not k.is_absolute() and f.resolve().is_relative_to(source/'jobs'/f'p3-g{group}-p{j}'/'partial')
            assert f.name==f'generation-{current:08}-c{r["global_ordinal"]}.adfxp3'
            with f.open('rb') as h:
                assert h.read(8)==b'ADFXP3P1'
            assert digest(f)==r['artifact_sha256']
            out[str(k)]=r['artifact_sha256']
    assert len(out)==sum(len(j['global_ordinals']) for j in jobs.values())
    return dict(schema='p3-terminal-durable-checkpoint-verified-v1',
        group=group,columns=jobs[0]['global_ordinals'],next_word=current,next_batch=batch,
        checkpoint_sha256=digest(p/'checkpoint.json'),manifest_file_sha256=digest(source/'p3-production-manifest.json'),
        bundle_sha256=q['bundle_sha256'],independent_partials=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('group',type=int)
    z=p.parse_args()
    print(json.dumps(verify(z.source,z.group),indent=2,sort_keys=True))
