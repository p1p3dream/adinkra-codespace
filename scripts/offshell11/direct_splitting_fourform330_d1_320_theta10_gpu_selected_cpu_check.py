#!/usr/bin/env python3
"""Compile and run independent CPU selected-key checks against CUDA output."""
import hashlib
import json
import subprocess
import tempfile
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
CPP=ROOT/'scripts/offshell11/theta10_19term_selected_cpu_audit.cpp'
ACTION=BASE/'theta8_leading_projected_actions.bin'
SOURCES={1:[BASE/'theta10_19term_physical_k1_36.bin',
            BASE/'theta10_19term_physical_k1_126.bin',
            BASE/'theta10_19term_physical_k2_84n.bin'],
         2:[BASE/'theta10_19term_physical_k2_84n.bin']}
KEYS={1:[68844683264,1442983772161,72613298177],
      2:[54378496,1511702921219,4027383811]}
EXPECTED_RECORDS={1:37378368,2:35274432}
EXPECTED_HITS={1:2422,2:1300}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    with tempfile.TemporaryDirectory(prefix='theta10-cpu-key-') as directory:
        exe=Path(directory)/'check'
        subprocess.run(['clang++','-std=c++20','-O3','-Wall','-Wextra',
                        '-o',str(exe),str(CPP)],check=True)
        grades=[]
        for grade in (1,2):
            cmd=[str(exe),str(ACTION),str(grade),
                 *map(str,KEYS[grade]),*map(str,SOURCES[grade])]
            result=json.loads(subprocess.check_output(cmd,text=True))
            if result['records']!=EXPECTED_RECORDS[grade] or result['action_hits']!=EXPECTED_HITS[grade]:
                raise AssertionError('source accounting')
            if [x['key'] for x in result['keys']]!=KEYS[grade]:
                raise AssertionError('target keys')
            if any(x['normal']!=[0,0] for x in result['keys']):
                raise AssertionError('CPU selected normal')
            if result['keys'][2]['mutation_delta']!=[-7,0]:
                raise AssertionError('CPU/GPU mutation response')
            grades.append(result)
    paths=[CPP,ACTION,*set(SOURCES[1]+SOURCES[2])]
    report={'schema':'direct-splitting-fourform330-theta10-gpu-selected-cpu-v1',
            'passed':True,'grades':grades,
            'bindings':{str(p.relative_to(ROOT)):sha(p) for p in paths},
            'boundary':'Separate exact CPU selected-key replay scans every original '
                       'physical source record for grades1/2. It checks three keys '
                       'per grade, not complete CUDA output.'}
    out=BASE/'theta10_19term_gpu_selected_cpu_check.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),
                      'sha256':sha(out),'grades':[x['grade'] for x in grades]}))


if __name__=='__main__':main()
