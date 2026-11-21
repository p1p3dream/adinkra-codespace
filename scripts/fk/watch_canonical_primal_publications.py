#!/usr/bin/env python3
"""Join canonical complete-group publications without requiring live adoption."""

import argparse
import json
from pathlib import Path
import subprocess
import sys
import time

from audit_canonical_primal_covariant_merge import status_path
from audit_canonical_primal_p3_publication import audit
from watch_canonical_covariant_group import process
from watch_canonical_primal_group_rank import publish


def succeeded(root,g,ids):
    file=status_path(root,g)
    if not file.is_file():return False
    try:
        s=json.loads(file.read_bytes())
    except (FileNotFoundError,json.JSONDecodeError):
        return False
    if s['event']!='terminal' or s['state']!='succeeded':return False
    assert s['group']['ordered_global_ordinals']==ids
    return True


def compare(a,b,group,ids):
    v=audit(b,group,ids)
    u=audit(a,group,ids,adopted_from=v)
    assert u['independent_embedded_p2']==v['independent_embedded_p2']
    def key(z):
        return [(i['prime'],i['ordinal'],i['artifact_sha256']) for i in z['independent_cubic_artifact_records']]
    assert key(u)==key(v)
    def src(z):
        return [(q['prime'],q['source_terms_sha256'],q['source_group_sha256'],q['pbw_plan_sha256'])
                for q in z['terminal']['result']]
    assert src(u)==src(v)


def run(overlay,canonical,refs,ranker,prior,out,replacement,private,owner,poll,once=False,tail_root=None,
        secondary_owner=()):
    old=json.loads(prior.read_bytes())
    assert not old['pending_B5_replacement_groups']
    floor=old['complete_through_group']
    assert floor==26 and sorted(map(int,old['groups']))==[*range(floor+1),29]
    f='probe-output/p3-production-manifest.json'
    bas=(overlay/f).read_bytes()
    m=json.loads(bas)
    assert m['manifest_sha256']==old['manifest_sha256']
    for q in [canonical,*replacement]:assert (q/f).read_bytes()==bas
    ids={q['group_index']:q['global_ordinals'] for q in m['jobs'] if q['prime_index']==0}
    assert sorted(ids)==list(range(m['groups'])) and sum(map(len,ids.values()))==77
    isolated={}
    for s in private:
        group,path=s.split(':',1)
        g=int(group);q=Path(path)
        assert floor<g<len(ids) and g not in isolated
        isolated[g]=q
    if tail_root is not None:
        assert tail_root.resolve()!=canonical.resolve()
        for g in range(31,len(ids)):
            assert g not in isolated
            isolated[g]=tail_root
    assert 29 in isolated and succeeded(isolated[29],29,ids[29])
    pids={pid for pid in (owner,*secondary_owner) if pid is not None}
    starts={pid:s for pid in pids if (s:=process(pid)) is not None}
    assert once or starts
    out.mkdir(parents=True,exist_ok=True)
    seen=set()
    duplicates=set()
    while True:
        chosen={}
        for g in range(floor+1,len(ids)):
            private=isolated.get(g)
            private_ready=private is not None and succeeded(private,g,ids[g])
            ordinary_ready=succeeded(canonical,g,ids[g])
            if private_ready:
                assert (private/f).read_bytes()==bas
                chosen[g]=private
                if ordinary_ready and g not in duplicates:
                    compare(canonical,private,g,ids[g])
                    duplicates.add(g)
            elif ordinary_ready:
                chosen[g]=canonical
        if 29 not in chosen:raise RuntimeError('prior group 29 publication became unavailable')
        group_set=set(chosen)
        if group_set!=seen:
            assert seen<=group_set,'previously consumed complete publication disappeared'
            through=floor
            while through+1 in chosen:through+=1
            ords=sorted(x for g in [*range(floor+1),*sorted(chosen)] for x in ids[g])
            live_ok=False
            while not live_ok:
                response=subprocess.check_output(
                    ['nvidia-smi','--query-gpu=memory.free','--format=csv,noheader,nounits'],text=True)
                live_ok=int(response.splitlines()[0].strip())>=1600
                if not live_ok:time.sleep(poll)
            cmd=[sys.executable,str(Path(__file__).with_name('audit_canonical_primal_covariant_merge.py')),
                 str(overlay),str(refs),'--gpu-binary',str(ranker),'--end-group',str(through)]
            for q in replacement:cmd+=['--replacement',str(q)]
            for g,q in sorted(chosen.items()):
                cmd+=['--prefix-publication' if g<=through else '--extra-publication',f'{g}:{q}']
            R=json.loads(subprocess.check_output(cmd))
            assert not R['pending_B5_replacement_groups'] and R['complete_through_group']==through
            assert set(map(int,R['groups']))==set(range(floor+1))|group_set
            assert all(v['ordinals']==ords for v in R['rank_results'].values())
            for j,a in old['verified_B5_replacements'].items():
                b=R['verified_B5_replacements'][j]
                assert a['source_binding']==b['source_binding']
                assert a['audit']['independent_cubic_artifact_records']==b['audit']['independent_cubic_artifact_records']
            if group_set=={29}:
                for p,b in R['rank_results'].items():
                    a=old['rank_results'][p]
                    for k,res in b['rank_checks'].items():
                        assert res['matrix_sha256']==a['rank_checks'][k]['matrix_sha256']
                        assert res['exact_finite_field_rank']==a['rank_checks'][k]['exact_finite_field_rank']
            filename=out/(f"through-{through:02d}-groups-"+'_'.join(map(str,sorted(chosen)))+'.json')
            publish(filename,R)
            seen=group_set
            print('certified published canonical columns',len(ords),'groups',sorted(chosen),
                  'contiguous through',through,'receipt',filename,flush=True)
            if once or through==len(ids)-1:return
        if not any(process(pid)==start for pid,start in starts.items()):
            raise RuntimeError('all pinned canonical producers are terminal before complete publication')
        time.sleep(poll)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for name in ('overlay','canonical','refs','ranker','prior','out'):
        a.add_argument(name,type=Path)
    a.add_argument('--replacement',type=Path,action='append',required=True)
    a.add_argument('--private',action='append',required=True)
    a.add_argument('--owner',type=int)
    a.add_argument('--secondary-owner',type=int,action='append',default=[],
                   help='Keep observing while this pinned producer or queue is still live')
    a.add_argument('--poll',type=int,default=30)
    a.add_argument('--once',action='store_true')
    a.add_argument('--tail-root',type=Path)
    run(**vars(a.parse_args()))
