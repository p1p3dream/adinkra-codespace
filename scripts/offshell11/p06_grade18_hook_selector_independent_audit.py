#!/usr/bin/env python3
"""Independent right-Q then source then left-F canaries for grade18 hooks."""
import hashlib
import json
import struct
from pathlib import Path

import numpy as np
import p06_grade20_common_parameter_independent_audit as earlier
import p06_grade20_q1_h3_selector_independent_audit as action
import p06_grade24_h3_f1_probe as pbw

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
JETS=P06/'actual-image-curvature-fourform-grade18-hook-common-parameter-jets.json'
NOLD=P06/'actual-image-curvature-fourform-grade22-h1-type768-nold-independent-audit.json'
OUT=P06/'actual-image-curvature-fourform-grade18-hook-selector-independent-audit.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(path):
    raw=path.read_bytes();assert raw[:8]==b'P06H18J1'
    count,=struct.unpack_from('<I',raw,8);assert len(raw)==12+12*count
    state=dict(struct.unpack_from('<Iq',raw,12+12*i) for i in range(count))
    assert len(state)==count
    return state
def main():
    jets=json.loads(JETS.read_text());assert jets['passed']
    independent_nold=json.loads(NOLD.read_text());assert independent_nold['passed']
    raw=pbw.GAMMA.read_bytes()
    gamma=np.frombuffer(raw,dtype='<i2',count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    identity=np.eye(32,dtype=np.int64)
    forward=identity+gamma[0]@(gamma[1]+gamma[6])
    inverse=identity-gamma[0]@(gamma[1]+gamma[6])
    assert np.array_equal(forward@inverse,2*identity)
    fock=pbw.load_pbw();data={}
    targets={'q4-20010':(0,34,6,8,2148298752,-234,
                         {26898:-2471040,38433:2471040,31638:617760,46953:-617760}),
             'q3-20100':(2,2660,8,16,2148397056,208,
                         {26898:131788800,38433:-131788800,31638:-27456000,46953:27456000})}
    for entry in jets['entries']:
        label=entry['label'];h,support,d,scale,mutant_mask,mutant_coeff,expected=targets[label]
        block=next(x for x in entry['blocks'] if x['height']==h)
        assert block['source_terms']==support and block['N']+(2*block['s_order'])==h
        path=ROOT/block['split_payload'];assert sha(path)==block['split_payload_sha256']
        split=read(path)
        unit=earlier.exterior(split,forward,scale)
        assert len(unit)==(2176 if label.startswith('q4') else 26768)
        after,result=action.run(sorted(unit.items()),54817,fock)
        assert result==expected
        # A unit-source coefficient mutation must move the target cell.
        assert unit[mutant_mask]==mutant_coeff
        changed=dict(unit);changed[mutant_mask]+=1
        mutated=action.run(sorted(changed.items()),54817,fock)[1]
        assert mutated[26898]-result[26898]==-2640
        data[label]={'first_height':h,'split_terms':len(split),'unit_terms':len(unit),
                     'after_T_support':len(after),'right_Q_then_T_then_left_F':sorted(result.items()),
                     'source_mutation':[mutant_mask,mutant_coeff,mutant_coeff+1,-2640],
                     'unit_scale':f'2^{d} from forward rotor reassembly'}
    assert set(data)==set(targets)
    report={'schema':'p06-grade18-hook-selector-independent-audit-v1','passed':True,
            'valid_selector_inference':False,'status':'UNDER_REVIEW',
            'common_parameter':'A′=w1 wedge B, i_p A′=B/2',
            'source_order':'right-Q on Fock input, then hook T, then archived left F',
            'hooks':data,'type768_reason':'B highest84 times formal radical r0 highest16 has top weight only in 768.',
            'q4_h0_correction':'No negative-height regular preimage.',
            'q3_h2_correction':'The tested reduced-left type768 N1 source is N_old-nonzero. This is not a complete total-type768 correction inventory after restoring the right-active Morita spectator.',
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (JETS,NOLD,pbw.PBW,pbw.GAMMA)},
            'scope':'Exact nonzero h0/h2 raw right-Q targets on one common parameter. h0 has no negative-height correction; h2 selector exclusion is withdrawn because reduced-left type16 tensor right-active spectator84 supplies omitted total-type768 correction channels. No off-shell claim.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
