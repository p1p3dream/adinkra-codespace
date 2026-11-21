#!/usr/bin/env python3
"""Read-only wait for one canonical terminal publication, then seal its prefix."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import time

from audit_canonical_primal_p3_publication import audit


def publish(path, value):
    temp=path.with_suffix('.json.tmp')
    temp.write_text(json.dumps(value,indent=2,sort_keys=True)+'\n')
    temp.replace(path)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path); p.add_argument('gpu_binary',type=Path)
    p.add_argument('directory',type=Path);p.add_argument('group',type=int)
    p.add_argument('--pid',type=int,required=True)
    p.add_argument('--interval',type=int,default=30)
    p.add_argument('--deadline',type=int,default=7200)
    a=p.parse_args()
    a.directory.mkdir(parents=True,exist_ok=True)
    folder=a.root/'probe-output'
    job=f'p3-g{a.group}-mp012'
    status=folder/'jobs'/job/'status.json'
    end=time.monotonic()+a.deadline
    while True:
        if status.exists():
            t=json.loads(status.read_bytes())
            if t['state']=='succeeded' and t['event']=='terminal':
                ids=t['group']['ordered_global_ordinals']
                break
            if t['event']=='terminal':
                raise RuntimeError(f'{job}: {t.get("error")}')
        if not (Path('/proc')/str(a.pid)/'cmdline').exists():
            raise RuntimeError(f'{job}: worker {a.pid} disappeared before verified publication')
        if time.monotonic()>=end:
            raise TimeoutError(f'{job}: no terminal publication within observer deadline')
        time.sleep(a.interval)
    print(f'{job} terminal at {time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime())}',flush=True)
    publish(a.directory/f'canonical-group-{a.group}-publication.json',audit(a.root,a.group,ids))
    child=Path(__file__).with_name('audit_canonical_primal_prefix_rank.py')
    out=subprocess.check_output([sys.executable,str(child),str(a.root),str(a.gpu_binary.resolve(strict=True)),
                                 '--end-group',str(a.group)])
    result=json.loads(out)
    assert a.group in result['completed_groups']
    publish(a.directory/f'canonical-prefix-through-{a.group}-rank.json',result)
    print(f'{job} independent publication and prefix rank sealed',flush=True)


if __name__=='__main__':
    main()
