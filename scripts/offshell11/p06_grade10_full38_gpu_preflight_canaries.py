#!/usr/bin/env python3
"""Bind remote cap-only ABI and large-source GPU canaries."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
RUN=P06/'curvature-fourform-grade10-full38-stream-v1'
SOURCE=P06/'actual-image-curvature-fourform-grade10-full38-source-manifest.json'
BOUND=P06/'actual-image-curvature-fourform-grade10-full38-i64-preflight.json'
CUDA=ROOT/'cuda/p06_curvature_fourform_longitudinal_membership_grade10_v1.cu'
OUT=P06/'actual-image-curvature-fourform-grade10-full38-gpu-preflight-canaries.json'


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def main()->None:
    source,bound=[json.loads(p.read_text()) for p in (SOURCE,BOUND)]
    assert source['passed'] and bound['passed']
    old,new,high=[json.loads((RUN/f'{n}.json').read_text()) for n in
                  ('low-old','low-new','high-cap-canary')]
    assert all(x['passed'] for x in (old,new,high))
    assert (RUN/'low-old.bin').read_bytes()==(RUN/'low-new.bin').read_bytes()
    assert (RUN/'low-old.json').read_bytes()==(RUN/'low-new.json').read_bytes()
    assert old['source_grade']==new['source_grade']==high['source_grade']==14
    assert high['raw_max_abs']==683020800 and high['max_block']==222
    assert high['matrix_cells']==1639960 and high['matrix_checks']==1639960
    files=[SOURCE,BOUND,CUDA,
           ROOT/'docs/11d-offshell-work/P06/curvature-fourform-grade16-geometric-stream-v1/grade14.exe']
    for name in ('low-old','low-new','high-cap-canary'):
        files += [RUN/f'{name}.{ext}' for ext in ('json','bin','log')]
    report={'schema':'p06-grade10-full38-gpu-preflight-canaries-v1','passed':True,
            'new_remote_grade14_executable_sha256':'d882d4d42e40025c0d1038c73621692bdc834c1dc539048a263bafbc407d10ec',
            'old_remote_grade14_executable_sha256':sha(files[3]),
            'low_channel_old_new_byte_identical':True,
            'low_channel_stream_sha256':sha(RUN/'low-new.bin'),
            'high_cap_channel':'q4-theta18-20010-copy4',
            'high_cap_raw_max_abs':high['raw_max_abs'],
            'high_cap_image_max_abs':high['image_max_abs'],
            'high_cap_stream_sha256':sha(RUN/'high-cap-canary.bin'),
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in files},
            'scope':'Remote byte-equal low-channel cap-only executable comparison and high-coefficient grade14 GPU canary. Full38 four-mode streams, C_sigma rank and selector separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
