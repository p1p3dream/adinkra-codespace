#!/usr/bin/env python3
"""Read-only audit of a completed three-prime canonical cubic publication."""
import argparse
import hashlib
import json
from pathlib import Path
import struct
import time

P3=b'adynkra-11d-second-momentum-gpu-p3-primal-fx-v1-one-seed-axis-retained'
P2=b'adynkra-11d-second-momentum-p3-production-run-v2\0embedded-p2-rows-v1\0'
PRIMES=(1073741783,1073741723,1073741719)
ROW_COUNT_2=25344
ROW_COUNT_3=278784


def h(*src):
    x=hashlib.sha256()
    for part in src:
        x.update(part)
    return x.hexdigest()


def artifact(item, report, folder, prime):
    c=item['global_ordinal']
    fn=Path(item['relative_path'])
    path=(folder/fn).resolve()
    assert not fn.is_absolute() and path.parent==(folder/'columns').resolve()
    x=path.read_bytes()
    assert h(x)==item['artifact_sha256']
    assert len(x)==156+8*ROW_COUNT_3 and x[:8]==b'ADFXP3P1'
    fp,fc,n,k=struct.unpack_from('<IIIQ',x,8)
    assert (fp,fc,n,k)==(prime,c,ROW_COUNT_3,item['expanded_contributions'])
    plan=x[28:92]
    assert plan.decode('ascii')==report['flat_plan_sha256']
    d=x[156:]
    assert all(q<prime for (q,) in struct.iter_unpack('<I',d))
    prefix=struct.pack('<IQQ',prime,c,n)
    embedded=h(P3,prefix,struct.pack('<Q',k),plan,d)
    semantic=h(P3,prefix,d)
    assert embedded==x[92:156].decode('ascii')
    assert semantic==item['column_semantic_sha256']
    return dict(relative_path=str(fn),artifact_sha256=h(x),semantic_sha256=semantic,
                header_semantic_sha256=embedded,prime=prime,ordinal=c,row_count=n,
                expanded_contributions=k,file_bytes=len(x))


def p2_check(state,report):
    prime=report['prime']
    actual=[]
    for rows,art in zip(state['p2_rows'],report['artifacts'],strict=True):
        assert len(rows)==ROW_COUNT_2
        payload=bytearray()
        for g in rows:
            real,imag=g['real'],g['imaginary']
            assert 0<=real<prime and 0<=imag<prime
            payload.extend(struct.pack('<II',real,imag))
        actual.append(h(P2,struct.pack('<IQQ',prime,art['global_ordinal'],len(rows)),payload))
    assert actual==report['p2_rows_sha256']
    return actual


def audit(root,group,columns,pid=None,wait=0,expected_words=None,adopted_from=None):
    folder=root/'probe-output'
    job=f'p3-g{group}-mp012'
    checkpoint=folder/'jobs'/job/'checkpoint.json'
    status=folder/'jobs'/job/'status.json'
    until=time.monotonic()+wait
    while True:
        raw=checkpoint.read_bytes()
        x=json.loads(raw)
        t=json.loads(status.read_bytes())
        isdone=(x['state']=='artifact_published' and t['event']=='terminal'
                and t['error'] is None and t['result'])
        if isdone:
            break
        if t['event']=='terminal':
            raise RuntimeError(f'{job}: {t["state"]}: {t.get("error")}')
        if pid is not None and not (Path('/proc')/str(pid)).is_dir():
            raise RuntimeError(f'{job} has no matching worker PID')
        if time.monotonic()>=until:
            raise TimeoutError(f'{job} still active at {x["next_word_ordinal"]}')
        time.sleep(5)
    g=t['group_progress']
    assert x['group_index']==group and x['bundle_id']==job
    adopted = g['words_total']==0
    if adopted:
        assert adopted_from is not None and adopted_from['group']==group
        assert adopted_from['checkpoint_file_sha256']==h(raw)
        assert adopted_from['checkpoint_bundle_sha256']==x['bundle_sha256']
        assert set(adopted_from['terminal_transition_event_checks'])=={'bundle_word_checkpoint','bundle_complete'}
        assert g['group_id'] is None and g['checkpoint_sha256'] is None
        assert g['words_completed']==g['global_batch_ordinal']==g['checkpoint_generation']==0
        words=x['next_word_ordinal']
    else:
        assert g['group_id']==job
        words=g['words_total']
    assert words>0 and (expected_words is None or words==expected_words)
    # The terminal live snapshot retains the last word-boundary digest.
    # The subsequent publication changes the same generation's state/hash.
    evidence={}
    adoption_events=[]
    with (folder/'jobs'/job/'events.jsonl').open() as events:
        for line in events:
            e=json.loads(line)
            if adopted:
                assert e['event'] in {'run_start','heartbeat','terminal'}
                p=e['group_progress']
                assert p['words_completed']==p['global_batch_ordinal']==p['checkpoint_generation']==0
                adoption_events.append(e)
                continue
            if e['event']=='bundle_complete' or (
                e['event']=='bundle_word_checkpoint' and e['next_word_ordinal']==words
            ):
                evidence[e['event']]=e
    if adopted:
        assert adoption_events[0]['event']=='run_start' and adoption_events[-1]==t
        assert all(u['event']=='heartbeat' for u in adoption_events[1:-1])
        assert x['checkpoint_generation']==words+1
        assert adopted_from['completed_words']==words
        b=adopted_from['completed_batches']
        last_word=adopted_from['last_unpublished_word_sha256']
    else:
        assert evidence['bundle_word_checkpoint']['bundle_sha256']==g['checkpoint_sha256']
        assert evidence['bundle_complete']['bundle_sha256']==x['bundle_sha256']
        b=g['global_batch_ordinal']
        assert x['next_word_ordinal']==g['checkpoint_generation']==g['words_completed']==words
        assert x['checkpoint_generation']==g['checkpoint_generation']+1
        last_word=g['checkpoint_sha256']
    assert x['next_batch_ordinal']==b>0
    assert tuple(t['group']['ordered_global_ordinals'])==tuple(columns)
    assert len(t['result'])==len(x['primes'])==len(PRIMES)
    arts=[];p2=[]
    for j,prime in enumerate(PRIMES):
        s=x['primes'][j]
        r=t['result'][j]
        assert r['job']==s['job']=={'group_index':group,'prime_index':j}
        assert s['prime']==r['prime']==prime and r['passed']
        assert r['manifest_sha256']==s['manifest_sha256']==x['manifest_sha256']
        assert r['completed_words']==r['total_words']==s['next_word_ordinal']==s['total_words']==words
        assert r['batches_completed']==r['p2_batches_folded']==s['next_batch_ordinal']==b
        assert r['artifacts']==s['artifacts']
        assert [a['global_ordinal'] for a in r['artifacts']]==list(columns)
        for a in r['artifacts']:
            arts.append(artifact(a,r,folder,prime))
        p2.append({"prime":prime,"independent_p2_rows_sha256":p2_check(s,r)})
    assert len({a['relative_path'] for a in arts})==len(PRIMES)*len(columns)
    output={"schema":"11d-primal-p3-publication-independent-byte-and-semantic-replay-v2",
            "group":group,"remote_root":str(root),"completed_words":words,"completed_batches":b,
            "checkpoint_file_sha256":h(raw),"checkpoint_bundle_sha256":x['bundle_sha256'],
            "last_unpublished_word_sha256":last_word,
            "terminal_transition_event_checks":evidence,
            "independent_remote_artifact_hashes":{x['relative_path']:x['artifact_sha256'] for x in arts},
            "independent_cubic_artifact_records":arts,"independent_embedded_p2":p2,"terminal":t}
    if adopted:
        assert arts==adopted_from['independent_cubic_artifact_records']
        assert p2==adopted_from['independent_embedded_p2']
        for a,b in zip(t['result'],adopted_from['terminal']['result'],strict=True):
            assert {k:v for k,v in a.items() if k!='completed_unix_ms'} == {
                k:v for k,v in b.items() if k!='completed_unix_ms'}
        output['zero_work_adopted_from']={
            'root':adopted_from['remote_root'],
            'checkpoint_file_sha256':adopted_from['checkpoint_file_sha256'],
            'new_words':0,'new_batches':0,'events_checked':len(adoption_events)}
    return output


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('group',type=int)
    p.add_argument('columns',nargs='+',type=int)
    p.add_argument('--expected-words',type=int)
    p.add_argument('--pid',type=int)
    p.add_argument('--wait',type=int,default=0)
    a=p.parse_args()
    print(json.dumps(audit(a.root,a.group,a.columns,a.pid,a.wait,a.expected_words),indent=2,sort_keys=True))


if __name__=='__main__':
    main()
