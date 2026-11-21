#!/usr/bin/env python3
"""Independent h10 split source rotor and normalization checks."""
from __future__ import annotations
import hashlib,itertools,json,struct,subprocess,tempfile
from collections import defaultdict
from pathlib import Path
import numpy as np
import p06_grade24_h3_f1_probe as fock
ROOT=Path(__file__).resolve().parents[2]
P=ROOT/'docs/11d-offshell-work/P06'
JETS=P/'actual-image-curvature-fourform-grade14-h10-six-source-filtered-jets.json'
REGRESSION=P/'actual-image-curvature-fourform-grade14-h10-source-regression.json'
OUT=P/'actual-image-curvature-fourform-grade14-h10-source-independent-audit.json'
EXE=ROOT/'results/p06_grade14_filtered_rotor_generic'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    blob=p.read_bytes();n=struct.unpack_from('<I',blob,8)[0]
    assert len(blob)==12+12*n
    return dict(struct.unpack_from('<Iq',blob,12+12*i) for i in range(n))
def exterior(mask,coefficient,nrad,opts):
    bits=[i for i in range(32) if mask>>i&1];d=len(bits)
    result=defaultdict(int)
    for radial in itertools.combinations(range(d),nrad):
        radial=set(radial);out=0;value=coefficient
        for j,gen in enumerate(bits):
            idx,step=opts[gen][0 if j in radial else 1]
            bit=1<<idx
            if out&bit:value=0;break
            value*=step*(-1 if (out>>(idx+1)).bit_count()&1 else 1)
            out|=bit
        if value:result[out]+=value
    return result
def main():
    jets=json.loads(JETS.read_text());regression=json.loads(REGRESSION.read_text())
    assert jets['passed'] and regression['passed']
    gamma=np.frombuffer(fock.GAMMA.read_bytes(),dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    inverse=np.eye(32,dtype=np.int64)-gamma[0]@(gamma[1]+gamma[6])
    opts=[]
    for j in range(32):
        v=[(i,int(inverse[i,j])) for i in range(32) if inverse[i,j]]
        assert len(v)==2 and v[0][0]<16<=v[1][0]
        opts.append(v)
    entries=[]
    with tempfile.TemporaryDirectory() as temporary:
     temporary=Path(temporary)
     options_path=temporary/'opts.bin'
     options_path.write_bytes(struct.pack('<128i',*(v for pair in opts for item in pair for v in item)))
     for item,prior in zip(jets['entries'],regression['entries']):
         name=item['name'];assert name==prior['name']
         formal_path=P/f'actual-image-curvature-fourform-grade14-{name}-common-formal.bin'
         payload_path=ROOT/item['payload']
         formal=read(formal_path);payload=read(payload_path)
         assert sha(formal_path)==item['formal_sha256']==prior['formal_sha256']
         assert sha(payload_path)==item['payload_sha256']==prior['h10_payload_sha256']
         d=item['formal_degree'];n=item['radical_degree']
         assert d==32-item['theta_degree'] and item['height']==n+2*item['s_order']==10
         assert len(formal)==item['formal_terms'] and len(payload)==item['split_h10_terms']
         assert all(m.bit_count()==d for m in formal)
         assert all(m.bit_count()==d and (m&65535).bit_count()==n for m in payload)
         sample=[(mask,formal[mask]) for mask in sorted(formal)[:min(8,len(formal))]]
         sample_outputs=0
         for sample_index,(mask,coefficient) in enumerate(sample):
             expected={m:v for m,v in exterior(mask,coefficient,n,opts).items() if v}
             sample_outputs+=len(expected)
             input_path=temporary/f'sample_{name}_{sample_index}.bin'
             output_path=temporary/f'output_{name}_{sample_index}.bin'
             input_path.write_bytes(b'P06F14I1'+struct.pack('<I',1)+struct.pack('<Iq',mask,coefficient))
             subprocess.run([str(EXE),str(input_path),str(options_path),str(output_path),str(n)],check=True,capture_output=True)
             assert read(output_path)==expected,(name,mask)
         assert sample_outputs>0
         full_replay=name in ('q4-theta22-00010','q6-theta26-00010','q8-theta30-00010')
         if full_replay:
             summed=defaultdict(int)
             for mask,coefficient in formal.items():
                 for out,value in exterior(mask,coefficient,n,opts).items():summed[out]+=value
             summed={m:v for m,v in summed.items() if v}
             assert len(summed)==len(payload)
             assert all(v%2==0 for v in summed.values())
             assert {m:v//2 for m,v in summed.items()}==payload
         entries.append({'name':name,'formal_terms':len(formal),'split_h10_terms':len(payload),
                         'height':10,'single_formal_mask_canaries':len(sample),
                         'single_mask_nonzero_outputs':sample_outputs,'single_mask_cpp_matches':True,'all_mask_split_replay':full_replay})
         print(name,'full' if full_replay else 'sample',flush=True)
    receipt={'schema':'p06-grade14-h10-source-independent-audit-v1','passed':True,
             'entries':entries,'scope':'Independent inverse-rotor exterior expansion on every formal mask for three small sources and eight one-mask canaries on each q2 source, with all-mask degree, height, hash and common /2 checks. Large q2 full split payloads are bound by saved source regression, not independently recomputed here. No h9 selector correction inference.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (JETS,REGRESSION,fock.GAMMA,EXE)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n');print(sha(OUT))
if __name__=='__main__':main()
