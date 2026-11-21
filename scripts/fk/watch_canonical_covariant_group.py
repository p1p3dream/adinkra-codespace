#!/usr/bin/env python3
"""Seal a canonical prefix using all certified source replacements after publication."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import time

from audit_canonical_primal_covariant_merge import read_refs
from watch_canonical_primal_group_rank import publish


def process(pid):
    f=Path(f'/proc/{pid}/stat')
    try:
        words=f.read_text().rsplit(')',1)[1].split()
    except FileNotFoundError:
        return None
    return int(words[19]) if words[0] not in ('Z','X') else None


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('root','ref','previous','ranker','out'):
        p.add_argument(name,type=Path)
    p.add_argument('--replacement',type=Path,action='append',required=True)
    p.add_argument('--pid',type=int,required=True)
    p.add_argument('--group',type=int,required=True)
    p.add_argument('--deadline',type=int,default=28800)
    p.add_argument('--interval',type=int,default=30)
    a=p.parse_args()
    previous=json.loads(a.previous.read_bytes())
    assert previous['complete_through_group']<a.group
    refs=read_refs(a.ref)
    assert all(previous['verified_B5_replacements'][str(g)]['source_binding']['reference_report_sha256']==h
               for g,(_,h) in refs.items())
    manifest=json.loads((a.root/'probe-output/p3-production-manifest.json').read_bytes())
    assert manifest['manifest_sha256']==previous['manifest_sha256']
    ids={z['group_index']:z['global_ordinals'] for z in manifest['jobs'] if z['prime_index']==0}
    expected=sorted(v for g in range(a.group+1) for v in ids[g])
    assert expected==list(range(len(expected)))
    status=a.root/'probe-output/jobs'/f'p3-g{a.group}-mp012'/'status.json'
    start=process(a.pid)
    end=time.monotonic()+a.deadline
    print('waiting for authenticated source publication:',a.group,'pid',a.pid,'start',start,flush=True)
    while True:
        if status.exists():
            loaded=json.loads(status.read_bytes())
            if loaded['event']=='terminal':
                assert loaded['state']=='succeeded',loaded.get('error')
                assert loaded['group']['ordered_global_ordinals']==ids[a.group]
                break
        if start is None or process(a.pid)!=start:
            raise RuntimeError('canonical owner exited or changed identity before terminal publication')
        if time.monotonic()>=end:
            raise TimeoutError('publication observer deadline reached, canonical process not interrupted')
        time.sleep(a.interval)
    cmd=[sys.executable,str(Path(__file__).with_name('audit_canonical_primal_covariant_merge.py')),
         str(a.root),str(a.ref),'--gpu-binary',str(a.ranker),'--end-group',str(a.group)]
    for r in a.replacement:cmd.extend(('--replacement',str(r)))
    report=json.loads(subprocess.check_output(cmd))
    assert not report['pending_B5_replacement_groups']
    assert report['complete_through_group']==a.group and sorted(map(int,report['groups']))==list(range(a.group+1))
    assert all(v['ordinals']==expected for v in report['rank_results'].values())
    for g,w in previous['verified_B5_replacements'].items():
        r=report['verified_B5_replacements'][g]
        assert w['source_binding']==r['source_binding']
        assert w['audit']['independent_cubic_artifact_records']==r['audit']['independent_cubic_artifact_records']
    a.out.parent.mkdir(parents=True,exist_ok=True)
    publish(a.out,report)
    print('sealed covariant diagnostic prefix through group',a.group,'columns',len(expected),flush=True)


if __name__=='__main__':
    main()
