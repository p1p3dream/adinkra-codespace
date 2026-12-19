#!/usr/bin/env python3
"""Modular diagnostic separating the two target types at grade seven."""
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
from direct_splitting_fourform330_theta12_j6_on_j7_gate_mod_v1 import (
    assemble_j6_scalar,BASE)
from direct_splitting_fourform330_theta12_whole_low_gate_mod_v1 import rank_mod

OUT=BASE/'theta12_j6_j7_type_subsets_mod_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    rows,scalar,paths=assemble_j6_scalar()
    assert len(rows)==4516 and len(scalar)==4
    results=[]
    for target,subset in (('16',rows[:4128]),
                          ('128',rows[:3856]+rows[4128:])):
        for prime in (65519,65521):
            rank=rank_mod(subset,prime)
            augmented=rank_mod([*subset,*scalar],prime)
            results.append({'target_type':target,'prime':prime,
                            'rows':len(subset),'rank':rank,
                            'augmented_rank':augmented,
                            'scalar_rank_on_kernel':augmented-rank})
    assert [(x['rank'],x['augmented_rank']) for x in results]==[
        (1822,1824),(1822,1824),(1910,1912),(1910,1912)]
    report={'schema':'direct-splitting-fourform330-theta12-j6-j7-type-subsets-mod-v1',
            'passed':True,'results':results,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in set([*paths,Path(__file__)])},
            'boundary':'Modular diagnostic only. Neither target type alone excludes the grade-six scalar; the combined-type exact identity is separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),
                      'sha256':sha(OUT),'results':results}))


if __name__=='__main__':main()
