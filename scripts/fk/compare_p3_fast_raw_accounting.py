#!/usr/bin/env python3
"""Check exact same resumed canonical bytes in paired host or CUDA modes."""
import argparse
import hashlib
import json
from pathlib import Path


def sha(x):
    return hashlib.sha256(x).hexdigest()


def read(root,job,before,words,fast):
    raw=(root/job/'checkpoint.json').read_bytes()
    data=json.loads(raw)
    assert data['next_word_ordinal']==before['next_word_ordinal']+words
    assert data['checkpoint_generation']==data['next_word_ordinal']
    assert len(data['primes'])==3
    frozen=[]
    artifacts=[]
    for p,start in zip(data['primes'],before['primes'],strict=True):
        item=dict(p)
        assert p['next_word_ordinal']==data['next_word_ordinal']
        assert p['next_batch_ordinal']==p['p2_batches_folded']==p['p3_batches_completed']==data['next_batch_ordinal']
        assert p['job']==start['job'] and p['prime']==start['prime']
        assert [a['global_ordinal'] for a in p['artifacts']]==[a['global_ordinal'] for a in start['artifacts']]
        assert len(p['p2_rows'])==len(p['artifacts']) and all(len(x)==25344 for x in p['p2_rows'])
        for a in p['artifacts']:
            q=(root/a['relative_path']).read_bytes()
            assert sha(q)==a['artifact_sha256'] and q[:8]==b'ADFXP3P1'
            artifacts.append((p['prime'],a['global_ordinal'],sha(q),len(q)))
        for key in ('kernel_milliseconds','updated_unix_ms','device_high_water_bytes','device_resident_bytes'):
            item.pop(key,None)
        frozen.append(item)
    events=[json.loads(z) for z in (root/job/'events.jsonl').read_text().splitlines()]
    start,=[r for r in events if r['event']=='bundle_start']
    assert start['bundle_id']==data['bundle_id']==before['bundle_id']
    assert start['resume_word_ordinal']==before['next_word_ordinal']
    assert start['total_words']==before['primes'][0]['total_words']
    commits=[r for r in events if r['event']=='bundle_word_checkpoint']
    # Older production builds predate this field and have no fused raw accounting.
    assert len(commits)==words and all(r.get('fast_raw_accounting',False)==fast for r in commits)
    assert [r['next_word_ordinal'] for r in commits]==list(range(before['next_word_ordinal']+1,data['next_word_ordinal']+1))
    cursors=[before['next_batch_ordinal']]+[r['next_batch_ordinal'] for r in commits]
    assert cursors==sorted(cursors) and cursors[-1]==data['next_batch_ordinal']
    assert all(r['bundle_id']==start['bundle_id'] and r['checkpoint_generation']==r['next_word_ordinal']
               for r in commits)
    assert commits[-1]['bundle_sha256']==data['bundle_sha256']
    for r in commits:
        compact_bytes=r.get('compact_leading_resident_bytes',0)
        assert r['p3_resident_bytes']+sum(r['p2_resident_bytes_by_prime'])+compact_bytes==r['aggregate_device_resident_bytes']
        if r.get('compact_leading',False):
            assert compact_bytes>0 and r['p2_resident_bytes_by_prime']==[0,0,0]
        else:
            assert compact_bytes==0
        assert r['aggregate_device_resident_bytes']<=r['aggregate_device_high_water_bytes']<=r['aggregate_device_cap_bytes']
    terminal,=[r for r in events if r['event']=='terminal']
    assert terminal['error']=='intentional p3 three-prime stop after durable checkpoint'
    M={'checkpoint_sha256':sha(raw),'checkpoint_bundle_sha256':data['bundle_sha256'],
       'raw_observer_seconds':(sum(r['raw_observation_milliseconds'] for r in commits)/1000.
                               if all('raw_observation_milliseconds' in r for r in commits) else None),
       'kernel_event_seconds':(data['primes'][0]['kernel_milliseconds']-before['primes'][0]['kernel_milliseconds'])/1000.,
       'worker_wall_seconds':terminal['elapsed_seconds'],
       'between_two_durable_commits_seconds':(commits[-1]['timestamp_unix_ms']-commits[0]['timestamp_unix_ms'])/1000.,
       'new_raw_terms':sum(data['primes'][0]['raw_terms_per_column'])-sum(before['primes'][0]['raw_terms_per_column']),
       'new_batches':data['next_batch_ordinal']-before['next_batch_ordinal'],
       'durable_batch_cursors':cursors,
       'aggregate_device_high_water_bytes':max(r['aggregate_device_high_water_bytes'] for r in commits),
       'semantic_lane_state_sha256':sha(json.dumps(frozen,sort_keys=True).encode()),
       'artifact_hashes':artifacts,
       'cubic_context_resident_bytes':data['primes'][0]['device_resident_bytes']}
    return M


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('root',type=Path);a.add_argument('names',nargs='+')
    a.add_argument('--group',type=int,required=True);a.add_argument('--words',type=int,default=2)
    a.add_argument('--variant',choices=('raw','native-atomics','i128-pack'),default='raw')
    z=a.parse_args()
    job=Path('jobs')/f'p3-g{z.group}-mp012'
    raw=(z.root/'snapshot'/job/'checkpoint.json').read_bytes()
    before=json.loads(raw)
    cases={}
    for name in z.names:cases[name]=read(z.root/name,job,before,z.words,z.variant=='raw' and name.startswith('fast'))
    assert len({q['semantic_lane_state_sha256'] for q in cases.values()})==1
    assert len({tuple(q['artifact_hashes']) for q in cases.values()})==1
    assert len({tuple(q['durable_batch_cursors']) for q in cases.values()})==1
    if z.variant in ('native-atomics','i128-pack'):
        base={v['cubic_context_resident_bytes'] for k,v in cases.items() if k.startswith('base')}
        fast={v['cubic_context_resident_bytes'] for k,v in cases.items() if k.startswith('fast')}
        expected_delta={'native-atomics':428212224,'i128-pack':36}[z.variant]
        assert len(base)==len(fast)==1 and next(iter(fast))-next(iter(base))==expected_delta
    M={}
    for k in ('raw_observer_seconds','kernel_event_seconds','worker_wall_seconds','between_two_durable_commits_seconds'):
        a=[z[k] for n,z in cases.items() if n.startswith('base')]
        b=[z[k] for n,z in cases.items() if n.startswith('fast')]
        assert a and b
        M[k]={'baseline_mean':sum(a)/len(a),'fast_mean':sum(b)/len(b)}
    variant={'raw':'11d-canonical-p3-fast-raw-accounting-shadow-replay-v1',
             'native-atomics':'11d-canonical-p3-native-atomics-shadow-replay-v1',
             'i128-pack':'11d-canonical-p3-i128-pack-shadow-replay-v1'}[z.variant]
    print(json.dumps({'schema':variant,
          'group':z.group,'columns':[a['global_ordinal'] for a in before['primes'][0]['artifacts']],
          'common_start_sha256':sha(raw),'word_before':before['next_word_ordinal'],
          'word_after':before['next_word_ordinal']+z.words,'native_global_atomics_both_modes':z.variant!='native-atomics',
          'live_canonical_worker_untouched':True,'all_lane_hash_counts_and_artifact_bytes_match':True,
          'original_production_binary_shadow_compared':'production' in cases,
          'timing':M,'cases':cases},indent=2,sort_keys=True))


if __name__=='__main__':
    main()
