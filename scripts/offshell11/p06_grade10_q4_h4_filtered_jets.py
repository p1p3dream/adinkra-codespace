#!/usr/bin/env python3
"""Primitive grade10 q4 theta18 first h4 common-parameter split jets."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import subprocess
from pathlib import Path

from p06_grade14_first_hook_common_jets import transform
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
Q4A=P06/'actual-image-curvature-fourform-grade10-q4-theta18-20010-copies.json'
Q4B=P06/'actual-image-curvature-fourform-grade10-q4-theta18-30100-copies.json'
HEIGHT=P06/'actual-image-curvature-fourform-grade10-h4-candidate-inventory.json'
OPTIONS=P06/'actual-image-curvature-fourform-grade14-q1-h8-inverse-rotor-options.bin'
EXE=ROOT/'results/p06_grade14_filtered_rotor_generic'
OUT=P06/'actual-image-curvature-fourform-grade10-q4-h4-filtered-jets.json'


def sha(path:Path)->str:return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path:Path,magic:bytes)->dict[int,int]:
    blob=path.read_bytes();assert blob[:8]==magic
    n=struct.unpack_from('<I',blob,8)[0];assert len(blob)==12+12*n
    return dict(struct.unpack_from('<Iq',blob,12+12*i) for i in range(n))


def write(path:Path,magic:bytes,state:dict[int,int])->None:
    path.write_bytes(magic+struct.pack('<I',len(state))+
                     b''.join(struct.pack('<Iq',mask,value) for mask,value in sorted(state.items())))


def main()->None:
    a,b,height=[json.loads(p.read_text()) for p in (Q4A,Q4B,HEIGHT)]
    assert all(x['passed'] for x in (a,b,height))
    assert height['primitive_q4_theta18_multiplicity_pending_jet']==6
    packed=struct.unpack('<128i',OPTIONS.read_bytes())
    opts={i:[(packed[4*i],packed[4*i+1]),
             (packed[4*i+2],packed[4*i+3])] for i in range(32)}
    sources=[]
    for label,receipt in (('20010',a),('30100',b)):
        for entry in receipt['entries']:
            sources.append((f"q4-theta18-{label}-copy{entry['copy']}",
                            ROOT/entry['positive_D5'],entry['positive_D5_sha256']))
    assert len(sources)==6
    entries=[]
    for name,path,source_hash in sources:
        assert sha(path)==source_hash
        source=read(path,b'P06G10L1')
        for root in (2,1,0):source=source_step(source,root,False)
        assert source
        formal=formal_from_theta(source,18)
        assert formal and all(mask.bit_count()==14 for mask in formal)
        formal_path=P06/f'actual-image-curvature-fourform-grade10-{name}-common-formal.bin'
        write(formal_path,b'P06F14I1',formal)
        sample=dict(list(sorted(formal.items()))[:8])
        sample_path=P06/f'actual-image-curvature-fourform-grade10-{name}-h4-rotor-sample.bin'
        sample_out=P06/f'actual-image-curvature-fourform-grade10-{name}-h4-rotor-sample-out.bin'
        write(sample_path,b'P06F14I1',sample)
        subprocess.run([str(EXE),str(sample_path),str(OPTIONS),str(sample_out),'4'],
                       check=True,capture_output=True)
        expected={mask:value for mask,value in transform(sample,opts).items()
                  if (mask&65535).bit_count()==4}
        assert read(sample_out,b'P06F14O1')==expected
        numerator_path=P06/f'actual-image-curvature-fourform-grade10-{name}-common-h4-rotor-numerator.bin'
        run=subprocess.run([str(EXE),str(formal_path),str(OPTIONS),str(numerator_path),'4'],
                           check=True,capture_output=True,text=True)
        numerator=read(numerator_path,b'P06F14O1')
        assert numerator and all((mask&65535).bit_count()==4 and
                                 mask.bit_count()==14 for mask in numerator)
        assert all(value%2==0 for value in numerator.values())
        actual={mask:value//2 for mask,value in numerator.items()}
        payload=P06/f'actual-image-curvature-fourform-grade10-{name}-common-h4-split.bin'
        write(payload,b'P06H10J1',actual)
        q,d,n=4,14,4
        exponent=q-1+n-d//2;assert exponent==0
        entries.append({'name':name,'theta_degree':18,'formal_degree':14,
                        'momentum_degree':q,'radical_degree':n,'s_order':0,'height':4,
                        'positive_D5_sha256':source_hash,
                        'positive_D5_lowered_support':len(source),
                        'formal_support':len(formal),'split_h4_support':len(actual),
                        'split_h4_gcd':math.gcd(*actual.values()),
                        'first_cell':list(min(actual.items())),
                        'sample_output_sha256':sha(sample_out),
                        'rotor_run':run.stdout.strip(),
                        'formal_sha256':sha(formal_path),
                        'numerator_sha256':sha(numerator_path),
                        'split_payload':str(payload.relative_to(ROOT)),
                        'split_payload_sha256':sha(payload)})
        print(name,len(formal),len(actual),flush=True)
    report={'schema':'p06-grade10-q4-h4-filtered-jets-v1','passed':True,
            'common_parameter':"A'=w1 wedge B, B=v2 wedge v3 wedge v4, p=v1+s w1, i_p A'=B/2",
            'entries':entries,
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (Q4A,Q4B,HEIGHT,OPTIONS,EXE)},
            'scope':'Six primitive q4 theta18 exact N4/h4 common split jets with sample rotor canaries. Five s-dressed h4 channels, C_sigma, Fhat and selector separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),flush=True)


if __name__=='__main__':main()
