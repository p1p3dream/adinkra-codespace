#!/usr/bin/env python3
"""Exact Spin-rotor bridge from split h blocks to archived unit Fock labels."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
GAMMA=ROOT/'results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin'
OMEGA=ROOT/'results/primitive_degree16_scalar_v1/device.json.bin'
H_INPUT=BASE/'actual-image-curvature-fourform-grade24-selector-weight-preflight.bin'
H_RECEIPT=BASE/'actual-image-curvature-fourform-grade24-selector-weight-preflight.json'
OUTPUT=BASE/'actual-image-curvature-fourform-grade24-unit-spin-rotor-bridge.bin'
RECEIPT=BASE/'actual-image-curvature-fourform-grade24-unit-spin-rotor-bridge.json'


def sha(path:Path)->str:return hashlib.sha256(path.read_bytes()).hexdigest()


def expand(mask:int, coeff:int, rotor:np.ndarray, scale:int)->dict[int,int]:
    degree=mask.bit_count()
    assert degree in (2,4,6,8)
    factor=scale//(1<<(degree//2))
    out={0:coeff*factor}
    for old in range(32):
        if not(mask>>old&1):continue
        opts=[(new,int(rotor[new,old])) for new in range(32) if rotor[new,old]]
        assert len(opts)==2 and all(abs(c)==1 for _,c in opts)
        nxt={}
        for word,value in out.items():
            for new,c in opts:
                if word>>new&1:continue
                sign=-1 if (word>>(new+1)).bit_count()%2 else 1
                target=word|(1<<new)
                nxt[target]=nxt.get(target,0)+value*c*sign
        out={word:value for word,value in nxt.items() if value}
    return out


def omega_canaries(rotor:np.ndarray)->list[list[int]]:
    blob=OMEGA.read_bytes()
    assert blob[:8]==b'OMEGA161'
    n=struct.unpack_from('<I',blob,8+272)[0]
    assert n==807980 and len(blob)==8+272+4+12*n
    off=8+272+4
    masks=np.frombuffer(blob,dtype='<u4',count=n,offset=off)
    vals=np.frombuffer(blob,dtype='<i8',count=n,offset=off+4*n)
    source={int(m):int(v) for m,v in zip(masks,vals) if v}
    chosen=[int(m) for m,v in zip(masks,vals) if v][:16]
    chosen += [int(m) for m,v in zip(masks,vals) if not v][:16]
    assert len(chosen)==32
    checks=[]
    for target in chosen:
        # Coefficient of target in Lambda^16(rotor/sqrt(2)) Omega.
        # Expand row covectors of the integer rotor, then divide by 2^8.
        state={0:1}
        for row in range(32):
            if not(target>>row&1):continue
            opts=[(old,int(rotor[row,old])) for old in range(32) if rotor[row,old]]
            assert len(opts)==2
            nxt={}
            for word,value in state.items():
                for old,c in opts:
                    if word>>old&1:continue
                    sign=-1 if (word>>(old+1)).bit_count()%2 else 1
                    m=word|(1<<old)
                    nxt[m]=nxt.get(m,0)+value*c*sign
            state={m:v for m,v in nxt.items() if v}
        numerator=sum(v*source.get(m,0) for m,v in state.items())
        assert numerator==256*source.get(target,0)
        checks.append([target,source.get(target,0),numerator,len(state)])
    return checks


def main()->None:
    gate=json.loads(H_RECEIPT.read_text())
    assert gate['passed'] and gate['payload_sha256']==sha(H_INPUT)
    gb=GAMMA.read_bytes()
    assert gb[:8]==b'SQPGATE1'
    g=np.frombuffer(gb,dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    C=np.zeros((32,32),dtype=np.int64)
    for a in range(32):C[a,31-a]= -1 if (a&21).bit_count()%2 else 1
    identity=np.eye(32,dtype=np.int64)
    p=g[1]+g[6]
    rotor=identity+g[0]@p
    inverse_numerator=identity-g[0]@p
    assert np.array_equal(inverse_numerator@rotor,2*identity)
    assert np.array_equal(rotor.T@C@rotor,2*C)
    assert np.array_equal(rotor.T@(C@g[0])@rotor,2*C@p)
    assert all(np.count_nonzero(rotor[:,j])==2 for j in range(32))
    # Exact Spin(11) covariance, not merely a Clifford-metric isometry.
    for v in range(11):
        transported=inverse_numerator@g[v]@rotor
        if v==0:expected=2*p
        elif v==1:expected=-g[0]+g[1]-g[6]
        elif v==6:expected=-g[0]-g[1]+g[6]
        else:expected=2*g[v]
        assert np.array_equal(transported,expected)
    # The formal q=-1/2 sum c_a r_a wedge t_(15-a) goes to the
    # archived Fock q with q(vacuum)=0 and singleton charges +/-1.
    q2=np.zeros((32,32),dtype=np.int64)
    q_archive4=np.zeros((32,32),dtype=np.int64)
    for a in range(16):
        c=-1 if (a&5).bit_count()%2 else 1
        q2[a,31-a]=-c;q2[31-a,a]=c
        sigma=-1 if a.bit_count()%2 else 1
        metric=1 if ((a&21).bit_count()+a.bit_count())%2 else -1
        q_archive4[a,31-a]=2*sigma*metric
        q_archive4[31-a,a]=-2*sigma*metric
    assert np.array_equal(rotor@q2@rotor.T,q_archive4)
    assert sum(-1 if a.bit_count()%2 else 1 for a in range(16))==0
    primitive=omega_canaries(rotor)

    raw=H_INPUT.read_bytes();assert raw[:8]==b'P06A4H01';cursor=8
    groups={}
    for h in (3,5,7):
        got,count=struct.unpack_from('<II',raw,cursor);cursor+=8
        assert got==h
        block={}
        for _ in range(count):
            mask,value=struct.unpack_from('<Iq',raw,cursor);cursor+=12
            block[mask]=value
        groups[h]=block
    assert cursor==len(raw)
    transformed={}
    for h in (3,5,7):
        result={}
        for mask,value in groups[h].items():
            for target,coefficient in expand(mask,value,rotor,16).items():
                result[target]=result.get(target,0)+coefficient
        transformed[h]={mask:value for mask,value in result.items() if value}
        assert transformed[h]
    assert all(abs(v)<2**63 for block in transformed.values() for v in block.values())
    with OUTPUT.open('wb') as stream:
        stream.write(b'P06A4U01')
        stream.write(struct.pack('<I',16)) # All coefficients are 16 times exact unit-basis source.
        for h in (3,5,7):
            stream.write(struct.pack('<II',h,len(transformed[h])))
            for mask,value in sorted(transformed[h].items()):
                stream.write(struct.pack('<Iq',mask,value))
    mutated=rotor.copy();mutated[0,0]+=1
    assert not np.array_equal(mutated.T@(C@g[0])@mutated,2*C@p)
    receipt={
      'schema':'p06-grade24-unit-spin-rotor-bridge-v1',
      'passed':True,
      'rotor':'S=(I+Gamma_z Gamma_(v1+w1))/sqrt(2), with integer numerator H',
      'metric_congruence_checks':1024,
      'charge_form_checks':1024,
      'full_gamma_covariance_checks':11*1024,
      'archived_q_bivector_checks':1024,
      'primitive_scalar_canaries':primitive,
      'primitive_scalar_invariance_reason':'H/sqrt(2) is a Spin(11) rotor by the full gamma and C identities; the archived theta16 primitive is the unique Lie-singlet with trivial connected Spin action. Sixteen nonzero and sixteen zero exterior-coordinate canaries confirm the positive orientation.',
      'input_h_sizes':{str(h):len(groups[h]) for h in (3,5,7)},
      'unit_h_sizes':{str(h):len(transformed[h]) for h in (3,5,7)},
      'unit_h_max_abs_scaled16':{str(h):max(abs(v) for v in transformed[h].values()) for h in (3,5,7)},
      'unit_h_sha256_scaled16':{str(h):hashlib.sha256(b''.join(struct.pack('<Iq',m,v) for m,v in sorted(transformed[h].items()))).hexdigest() for h in (3,5,7)},
      'output_payload_sha256':sha(OUTPUT),
      'mutation':'Changing H[0,0] by +1 breaks the physical metric congruence',
      'scope':'Exact formal split h-block exterior source to archived unit PBW labels at s=1. It does not apply F(1), solve an image preimage, prove C_sigma membership, or certify selector equations.',
      'input_sha256':{str(path.relative_to(ROOT)):sha(path) for path in (GAMMA,OMEGA,H_INPUT,H_RECEIPT)},
    }
    RECEIPT.write_text(json.dumps(receipt,sort_keys=True,indent=2)+'\n')
    print(sha(RECEIPT))


if __name__=='__main__':main()
