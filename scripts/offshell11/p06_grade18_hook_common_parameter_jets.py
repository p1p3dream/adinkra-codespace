#!/usr/bin/env python3
"""Exact split-frame q3/q4 hook jets on one regular four-form parameter."""
import hashlib
import json
import math
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np
from p06_psi_gamma_traceless_highest import source_step
from p06_curvature_fourform_grade24_selector_weight_preflight import sign
from p06_grade20_q3_20100_cyclic_payload import reverse32
from p06_grade20_q3_h3_selector_span import exterior_transform
from p06_grade18_q4_20010_longitudinal_export import field_step,field_combine,field_pair

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
GAMMA=ROOT/'results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin'
OUT=P06/'actual-image-curvature-fourform-grade18-hook-common-parameter-jets.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(path,magic):
    raw=path.read_bytes();assert raw[:8]==magic
    n,=struct.unpack_from('<I',raw,8)
    assert len(raw)==12+12*n
    state=dict(struct.unpack_from('<Iq',raw,12+12*i) for i in range(n))
    assert len(state)==n
    return state
def formal_from_theta(source,theta_degree):
    d=32-theta_degree;out={}
    for mask,value in source.items():
        theta=reverse32(mask)
        factor=-1 if (theta_degree*(theta_degree-1)//2)&1 else 1
        for i in range(32):
            if mask>>i&1:factor*=sign(i)
        formal=reverse32(theta^0xffffffff)
        assert formal.bit_count()==d
        bridge=-1 if (sum(i for i in range(32) if formal>>i&1)+d*(d+1)//2)&1 else 1
        for i in range(32):
            if formal>>i&1:bridge*=sign(i)
        out[formal]=factor*bridge*value
    return out
def save(label,h,state):
    path=P06/f'actual-image-curvature-fourform-grade18-{label}-common-h{h}-split.bin'
    raw=bytearray(b'P06H18J1'+struct.pack('<I',len(state)))
    for mask,value in sorted(state.items()):raw.extend(struct.pack('<Iq',mask,value))
    path.write_bytes(raw)
    return str(path.relative_to(ROOT)),sha(path)
def main():
    gb=GAMMA.read_bytes();assert gb[:8]==b'SQPGATE1'
    gamma=np.frombuffer(gb,dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    identity=np.eye(32,dtype=np.int64)
    clifford=gamma[0]@(gamma[1]+gamma[6])
    forward=identity+clifford;inverse=identity-clifford
    assert np.array_equal(forward@inverse,2*identity)
    entries=[]
    for label,theta_degree,momentum_degree,magic in (
        ('q3-20100',24,2,b'P06G3LD1'),('q4-20010',26,3,b'P06G18L1')):
        path=P06/('actual-image-curvature-fourform-grade18-'+
                  ('q3-20100-theta24-longitudinal.bin' if label.startswith('q3') else
                   'q4-theta26-20010-longitudinal.bin'))
        state=read(path,magic)
        for root in (2,1,0):state=source_step(state,root,False)
        if label.startswith('q3'):
            q3=json.loads((P06/'actual-image-curvature-fourform-grade18-q3-20100-longitudinal.json').read_text())
            paths=json.loads((P06/'actual-image-curvature-fourform-grade20-q3-20100-pbw-path-basis.json').read_text())['final_paths']
            coeff=q3['old_path_coefficients']
            abstract={((0,0),(0,1,2)):1}
            physical=((5,5),(1,2,3))
            expected_pair='9';expected_coordinate=72
        else:
            q4=json.loads((P06/'actual-image-curvature-fourform-grade18-q4-theta26-20010-longitudinal.json').read_text())
            paths=q4['final_paths'];coeff=q4['integer_path_coefficients']
            basis=[((0,0,0),(1,2,3)),((0,0,1),(0,2,3)),
                   ((0,0,2),(0,1,3)),((0,0,3),(0,1,2))]
            abstract={key:value for key,value in zip(basis,(1,-1,1,-1))}
            physical=((5,5,5),(1,2,3))
            expected_pair='21';expected_coordinate=-168
        fields=[]
        for lowering in paths:
            f=abstract
            for root in lowering:f=field_step(f,root,False)
            fields.append(f)
        field=field_combine(fields,coeff)
        for root in (2,1,0):field=field_step(field,root,False)
        pairing,_=field_pair(field,physical)
        coordinate=field.get(physical,0)
        assert str(pairing)==expected_pair and coordinate==expected_coordinate
        d=32-theta_degree;unit=formal_from_theta(state,theta_degree)
        scale=1<<(d//2)
        split=exterior_transform(unit,inverse,scale)
        back=exterior_transform(split,forward,scale)
        assert back=={mask:(1<<d)*value for mask,value in unit.items()}
        blocks=[]
        for n in sorted(set((mask&65535).bit_count() for mask in split)):
            block={mask:value for mask,value in split.items() if (mask&65535).bit_count()==n}
            # On A'=w1 wedge B, i_p A'=B/2, so the physical source is
            # one half the archived U(z,B) source at every jet order.
            assert all(value%2==0 for value in block.values())
            physical={mask:value//2 for mask,value in block.items()}
            exponent=momentum_degree+n-d//2
            assert exponent>=0 and exponent%2==0
            s_order=exponent//2
            h=n+2*s_order
            binary,binary_sha=save(label,h,physical)
            blocks.append({'N':n,'s_order':s_order,'height':h,
                           'source_terms':len(physical),'source_gcd':math.gcd(*physical.values()),
                           'first_cell':list(min(physical.items())),
                           'split_payload':binary,'split_payload_sha256':binary_sha})
        entries.append({'label':label,'theta_degree':theta_degree,'formal_degree':d,
                        'U_momentum_degree':momentum_degree,
                        'lowered_physical_field_coordinate':coordinate,
                        'lowered_physical_invariant_pairing':str(pairing),
                        'source_sha256':sha(path),'unit_source_terms':len(unit),
                        'split_source_terms':len(split),'rotor_roundtrip':True,
                        'common_parameter_scale':'1/2 from i_p(w1 wedge B)=B/2',
                        'unit_reassembly_scale':f'2^{d} after forward rotor on a split block',
                        'blocks':blocks})
    report={'schema':'p06-grade18-hook-common-parameter-jets-v1','passed':True,
            'common_parameter':'A′=w1 wedge (v2 wedge v3 wedge v4), p(s)=v1+s w1, i_p A′=B/2',
            'entries':entries,'gamma_sha256':sha(GAMMA),
            'scope':'Exact source split jets and formal h support for two regular hook maps. No Fhat/selector or constrained preimage test.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT),[(e['label'],[(b['N'],b['height'],b['source_terms']) for b in e['blocks']]) for e in entries])
if __name__=='__main__':main()
