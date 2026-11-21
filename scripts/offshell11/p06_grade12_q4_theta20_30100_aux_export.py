#!/usr/bin/env python3
"""Exact q4 theta20 30100 high-hook longitudinal source export."""
from __future__ import annotations
import hashlib,itertools,json,math,struct,sys
from collections import defaultdict
from pathlib import Path
from p06_curvature_fourform_theta28_scalar_gate import sign
from p06_grade20_q3_20100_cyclic_payload import metric,reverse32,weight
from p06_grade18_hook_highest_seeds import coefficient
from p06_grade18_q4_20010_longitudinal_export import field_step,field_combine,field_pair,fifth
from p06_psi_gamma_traceless_highest import source_step
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts'))
from generate_level18_direct_kernels import half_groups,highest,weight_basis
P=ROOT/'docs/11d-offshell-work/P06'
PRIOR=P/'actual-image-curvature-fourform-grade14-q4-theta22-30100-source.json'
ARCHIVE=ROOT/'data/eleven_dimensional_spinor_bridge/level12_30100_highest_weight_kernel.i16le'
OUT=P/'actual-image-curvature-fourform-grade12-q4-theta20-30100-aux-longitudinal.bin'
RECEIPT=P/'actual-image-curvature-fourform-grade12-q4-theta20-30100-aux-source.json'
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def to_cuda(state):
    opposite={}
    theta=20
    reverse_parity=-1 if (theta*(theta-1)//2)&1 else 1
    for mask,value in state.items():
        factor=reverse_parity
        for i in range(32):
            if mask>>i&1:factor*=sign(i)
        opposite[reverse32(mask)]=factor*value
    assert all(weight(mask)==(-2,-2,-2,0,0) for mask in opposite)
    assert all(not source_step(opposite,r,False) for r in range(4))
    payload={};phases=set()
    for theta_mask,value in opposite.items():
        input_mask=theta_mask^0xFFFFFFFF
        formal=reverse32(input_mask);d=formal.bit_count()
        assert d==12
        bridge=-1 if (sum(i for i in range(32) if formal>>i&1)+d*(d+1)//2)&1 else 1
        for i in range(32):
            if formal>>i&1:bridge*=sign(i)
        adapter=-1 if (d*(d-1)//2)&1 else 1
        for i in range(32):
            if input_mask>>i&1:adapter*=metric(i if i<16 else 31-i)
        phase=bridge*adapter;phases.add(phase);payload[input_mask]=phase*value
    assert len(payload)==len(state) and len(phases)==1
    return payload,sorted(phases)
def main():
    prior=json.loads(PRIOR.read_text());assert prior['passed'] and prior['D5_path_count']==35
    paths=[tuple(x) for x in prior['D5_paths']];coeffs=prior['integer_path_coefficients']
    assert len(paths)==len(coeffs)==35
    field_highest={((0,0,0),(0,1,2)):1}
    assert all(not field_step(field_highest,r,True) for r in range(5))
    descendants=[]
    for path in paths:
        state=field_highest
        for r in path:state=field_step(state,r,False)
        descendants.append(state)
    field=field_combine(descendants,coeffs)
    assert field and all(not field_step(field,r,True) for r in range(4))
    assert not fifth(field,field_step)
    physical=((5,5,5),(0,1,2))
    coordinate=field.get(physical,0);pairing,hits=field_pair(field,physical)
    assert coordinate==prior['physical_coordinate'] and str(pairing)==prior['opposite_invariant_pairing']
    source_basis=weight_basis(12,highest('30100'),half_groups(0),half_groups(16))
    target_basis=weight_basis(20,highest('30100'),half_groups(0),half_groups(16))
    values=struct.unpack('<'+'h'*len(source_basis),ARCHIVE.read_bytes())
    seed12={m:v for m,v in zip(source_basis,values) if v}
    assert seed12 and all(not source_step(seed12,r,True) for r in range(5))
    seed20={m:v for m in target_basis if (v:=coefficient(m,seed12,4))}
    assert seed20 and all(not source_step(seed20,r,True) for r in range(5))
    final=defaultdict(int)
    for path,scale in zip(paths,coeffs):
        if not scale:continue
        state=seed20
        for r in path:state=source_step(state,r,False)
        for mask,value in state.items():final[mask]+=scale*value
    final={m:v for m,v in final.items() if v}
    assert final and all(not source_step(final,r,True) for r in range(4))
    assert not fifth(final,source_step)
    divisor=math.gcd(*final.values())
    normalized={m:v//divisor for m,v in final.items()}
    payload,phases=to_cuda(normalized)
    assert payload and all(m.bit_count()==12 for m in payload)
    OUT.write_bytes(b'P06PSGH1'+struct.pack('<I',len(payload))+
                    b''.join(struct.pack('<Iq',m,v) for m,v in sorted(payload.items())))
    # A single Clebsch-path mutation must move the physical target, not only metadata.
    mutated=defaultdict(int,final)
    first_nonzero=next(i for i,c in enumerate(coeffs) if c)
    state=seed20
    for r in paths[first_nonzero]:state=source_step(state,r,False)
    for m,v in state.items():mutated[m]+=v
    mutation_changed=sum(mutated.get(m,0)!=final.get(m,0) for m in set(mutated)|set(final))
    assert mutation_changed>0
    receipt={'schema':'p06-grade12-q4-theta20-30100-aux-source-v1','passed':True,
      'source_domain':'H3(V) tensor Lambda3(V), then U circ i_p',
      'D5_paths':len(paths),'field_coordinate':coordinate,'opposite_invariant_pairing':str(pairing),
      'pairing_hits':hits,'theta20_highest_support':len(seed20),'D5_support':len(normalized),
      'source_divisor':divisor,'formal_degree':12,'cyclic_phase':phases,
      'single_path_mutation_changed_cells':mutation_changed,
      'payload':str(OUT.relative_to(ROOT)),'payload_sha256':sha(OUT),
      'scope':'One bounded q4 theta20 30100 high-hook regular source, with E3 field nonzero longitudinal pairing and exact D5/cyclic target line. Other grade12 hooks, C_sigma, Fhat and selector remain open.',
      'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (PRIOR,ARCHIVE)}}
    RECEIPT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(RECEIPT),len(seed20),len(normalized),len(payload),pairing,flush=True)
if __name__=='__main__':main()
