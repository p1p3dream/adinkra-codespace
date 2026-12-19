#!/usr/bin/env python3
"""Join the canonical diagnostic only after replacing all required legacy B5 paths."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import tempfile

import numpy as np

from audit_canonical_primal_p3_publication import audit, PRIMES, ROW_COUNT_2, ROW_COUNT_3
from audit_canonical_primal_prefix_rank import verify_rank
from export_primal_p2_rank_rows import collect, PROFILE, load


def read_refs(root):
    bank={}
    for path in sorted(root.glob('leading-g*-w*.json')):
        z=load(path)
        group=z['group']
        assert group not in bank and z['ordinals']==[group+5]
        assert z['source_momentum_chart']=='corrected-B5-10001'
        assert z['event']=='leading_shard_published' and z['next_word']==(35 if group%2 else 1)
        bank[group]=(z,sha256(path.read_bytes()).hexdigest())
    assert set(bank)==set(range(10,18))
    return bank


def status_path(root,g):
    return root/'probe-output'/'jobs'/f'p3-g{g}-mp012'/'status.json'


def compare_ref(receipt, ref):
    z,digest=ref
    for one in receipt['terminal']['result']:
        assert one['source_group_sha256']==z['source_group_sha256']
        assert one['pbw_plan_sha256']==z['source_pbw_plan_sha256']
        assert one['raw_terms_per_column']==z['raw_terms_by_lane']
        assert one['source_terms_sha256']==z['source_sha256_by_lane']
        assert one['total_words']==z['next_word']
    return {'reference_report_sha256':digest,'source_group_sha256':z['source_group_sha256'],
            'source_pbw_plan_sha256':z['source_pbw_plan_sha256'],
            'source_reciprocal_sha256':z['source_reciprocal_sha256'],
            'raw_terms_by_lane':z['raw_terms_by_lane'],'source_sha256_by_lane':z['source_sha256_by_lane']}


def blocks_key(z):
    return ([r['artifact_sha256'] for r in z['independent_cubic_artifact_records']],
            z['independent_embedded_p2'])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('legacy',type=Path)
    p.add_argument('references',type=Path)
    p.add_argument('--replacement',action='append',type=Path,required=True)
    p.add_argument('--end-group',type=int)
    p.add_argument('--extra-publication',action='append',default=[],metavar='GROUP:ROOT',
                   help='Authenticated completed group outside the contiguous prefix')
    p.add_argument('--prefix-publication',action='append',default=[],metavar='GROUP:ROOT',
                   help='Authenticated source for a group within the contiguous prefix')
    p.add_argument('--gpu-binary',type=Path)
    p.add_argument('--tempdir',type=Path,default=Path('/dev/shm'))
    a=p.parse_args()
    root=[a.legacy,*a.replacement]
    assert len({q.resolve() for q in root})==len(root)
    def manifest_path(x):
        return x/'probe-output'/'p3-production-manifest.json'
    baseline=manifest_path(a.legacy).read_bytes()
    assert all(manifest_path(x).read_bytes()==baseline for x in a.replacement)
    manifest=json.loads(baseline)
    assert manifest['row_schema_version']==PROFILE
    ids={z['group_index']:z['global_ordinals'] for z in manifest['jobs'] if z['prime_index']==0}
    bank=read_refs(a.references)
    extra={}
    prefix={}
    for item,kind in [(v,'extra') for v in a.extra_publication]+[(v,'prefix') for v in a.prefix_publication]:
        g,path=item.split(':',1)
        g=int(g)
        x=Path(path)
        assert g in ids and g not in bank and g not in extra and g not in prefix
        assert a.end_group is not None
        assert (g>a.end_group) == (kind=='extra')
        assert manifest_path(x).read_bytes()==baseline
        (extra if kind=='extra' else prefix)[g]=x
    verified={}
    waiting=[]
    for g in bank:
        b=[]
        for x in a.replacement:
            f=status_path(x,g)
            if not f.exists() or load(f)['state']!='succeeded':
                continue
            k=audit(x,g,ids[g],expected_words=bank[g][0]['next_word'])
            bound=compare_ref(k,bank[g])
            b.append((x,k,bound))
        if b:
            x,k,bound=b[0]
            assert all(blocks_key(k)==blocks_key(q) for _,q,_ in b)
            old=load(status_path(a.legacy,g))
            assert old['state']=='succeeded'
            assert all(q['source_terms_sha256']!=bound['source_sha256_by_lane'] for q in old['result'])
            assert [q['flat_plan_sha256'] for q in old['result']]==[
                q['flat_plan_sha256'] for q in k['terminal']['result']]
            verified[g]=(x,k,bound,[str(r) for r,_,_ in b])
        else:
            waiting.append(g)
    out={'schema':'11d-canonical-inner-cubic-covariant-B5-merge-v1',
         'legacy_root':str(a.legacy),'manifest_sha256':manifest['manifest_sha256'],
         'manifest_file_sha256':sha256(baseline).hexdigest(),
         'pending_B5_replacement_groups':waiting,
         'verified_B5_replacements':{g:{'audit':k,'source_binding':q,'matching_roots':r}
                                     for g,(_,k,q,r) in verified.items()},
         'scope':'Axis-retained inner cubic and leading canonical diagnostics, not the complete outer cubic or physical F/K.'}
    if a.end_group is None:
        assert a.gpu_binary is None
        print(json.dumps(out,indent=2,sort_keys=True));return
    assert a.gpu_binary is not None and 0<=a.end_group<manifest['groups']
    assert all(g>a.end_group for g in waiting), f'cannot substitute legacy B5 groups: {waiting}'
    groups=[]
    locations={}
    plans={p:set() for p in PRIMES}
    witnesses={}
    prefix_ordinals=sorted(c for g in range(a.end_group+1) for c in ids[g])
    assert prefix_ordinals==list(range(len(prefix_ordinals)))
    expected_ordinals=sorted(prefix_ordinals+[c for g in extra for c in ids[g]])
    for g in [*range(a.end_group+1),*sorted(extra)]:
        if g in bank:
            x,k,_,_=verified[g]
        else:
            x=extra.get(g,prefix.get(g,a.legacy))
            k=audit(x,g,ids[g])
        stat=status_path(x,g)
        ck=load(stat.with_name('checkpoint.json'))
        reports=k['terminal']['result']
        groups.append((ck,reports))
        witnesses[g]={'root':str(x),'checkpoint_sha256':k['checkpoint_file_sha256'],
                      'source_hashes':reports[0]['source_terms_sha256']}
        for r in reports:
            plans[r['prime']].add(r['flat_plan_sha256'])
        for art in k['independent_cubic_artifact_records']:
            key=(art['prime'],art['ordinal'])
            assert key not in locations
            locations[key]=(x/'probe-output'/art['relative_path'],art['artifact_sha256'])
    assert all(len(q)==1 for q in plans.values())
    answers={}
    with tempfile.TemporaryDirectory(prefix='covariant-B5-rows-',dir=a.tempdir) as temp:
        for p in PRIMES:
            leading=collect(manifest,groups,p)
            ords=sorted(leading)
            assert ords==sorted(k for q,k in locations if q==p)==expected_ordinals
            if a.end_group+1==manifest['groups']: assert len(ords)==77
            def get(c):
                f,h=locations[p,c]
                raw=f.read_bytes()
                assert sha256(raw).hexdigest()==h
                return np.frombuffer(raw,offset=156,dtype='<u4').reshape(ROW_COUNT_3,2)
            p2=np.stack([np.frombuffer(leading[c],dtype='<u4').reshape(ROW_COUNT_2,2) for c in ords],axis=1)
            p3=np.stack([get(c) for c in ords],axis=1)
            mats={'leading':p2,'cubic_inner_only':p3,'joined_not_full_cubic':np.concatenate((p2,p3),axis=0)}
            results={k:verify_rank(m,p,ords,a.gpu_binary.resolve(strict=True),Path(temp)) for k,m in mats.items()}
            answers[str(p)]={'ordinals':ords,'rank_checks':results}
    out['complete_through_group']=a.end_group
    if extra:
        out['separate_noncontiguous_completed_groups']=sorted(extra)
        out['covered_ordinals']=expected_ordinals
    if prefix:
        out['explicit_prefix_publication_roots']={g:str(x) for g,x in sorted(prefix.items())}
    out['groups']=witnesses
    out['rank_results']=answers
    print(json.dumps(out,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
