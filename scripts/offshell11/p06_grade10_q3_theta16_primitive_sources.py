#!/usr/bin/env python3
"""Four primitive grade-ten q3 theta16 longitudinal source copies."""
from __future__ import annotations

import hashlib
import json
import math
import struct
import sys
from collections import defaultdict
from pathlib import Path

from p06_grade12_cyclic_generic import to_cuda
from p06_grade18_hook_highest_seeds import coefficient
from p06_grade20_q3_20100_longitudinal_export import fifth
from p06_grade20_q3_20100_cyclic_payload import weight
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'scripts'))
from generate_level18_direct_kernels import half_groups, highest, weight_basis

P06 = ROOT/'docs/11d-offshell-work/P06'
ARCHIVE = ROOT/'data/eleven_dimensional_spinor_bridge'
PATH10010 = P06/'actual-image-curvature-fourform-grade12-q3-theta18-10010-hook.json'
PATH20100 = P06/'actual-image-curvature-fourform-grade20-q3-20100-longitudinal.json'
PATHBASIS = P06/'actual-image-curvature-fourform-grade20-q3-20100-pbw-path-basis.json'
FIELD = P06/'actual-image-curvature-fourform-grade18-hook-regular-field-independent-audit.json'
OUT = P06/'actual-image-curvature-fourform-grade10-q3-theta16-primitive-sources.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def seed_from_archive(label: str, level: int, copy: int | None) -> tuple[dict[int,int], Path]:
    basis = weight_basis(level, highest(label), half_groups(0), half_groups(16))
    suffix = f'_{copy}' if copy is not None else ''
    path = ARCHIVE/f'level{level}_{label}_highest_weight_kernel{suffix}.i16le'
    blob = path.read_bytes()
    assert len(blob) == 2*len(basis)
    values = struct.unpack('<'+'h'*len(basis), blob)
    seed = {mask:int(value) for mask,value in zip(basis,values) if value}
    assert seed and all(not source_step(seed,root,True) for root in range(5))
    return seed,path


def main() -> None:
    one, two, pbw, field = [json.loads(path.read_text()) for path in
                            (PATH10010, PATH20100, PATHBASIS, FIELD)]
    assert all(x['passed'] for x in (one,two,field))
    assert len(pbw['final_paths']) == 21
    assert str(one['physical_opposite_pairing']) == '7/8'
    assert field['q3_20100']['opposite_invariant_pairing'] == '9'
    specs = [('10010',None,16,[tuple(p) for p in one['D5_paths']],one['integer_path_coefficients'])]
    paths20100 = [tuple(p) for p in pbw['final_paths']]
    coeffs20100 = two['integer_path_coefficients']
    assert len(paths20100) == len(coeffs20100) == 21
    specs += [('20100',copy,14,paths20100,coeffs20100) for copy in (1,2,3)]
    target_basis20100 = weight_basis(16,highest('20100'),half_groups(0),half_groups(16))
    entries = []
    for label,copy,seed_level,paths,coeffs in specs:
        seed,archive = seed_from_archive(label,seed_level,copy)
        if seed_level == 14:
            highest16 = {mask:value for mask in target_basis20100
                         if (value:=coefficient(mask,seed,1))}
        else:
            highest16 = seed
        assert highest16 and all(not source_step(highest16,root,True) for root in range(5))
        state = defaultdict(int)
        for path,coeff in zip(paths,coeffs):
            if not coeff:continue
            descendant = highest16
            for root in path:
                descendant = source_step(descendant,root,False)
            for mask,value in descendant.items():state[mask] += coeff*value
        state = {mask:value for mask,value in state.items() if value}
        assert state and all(not source_step(state,root,True) for root in range(4))
        assert not fifth(state)
        assert all(weight(mask) == (2,2,2,0,0) and mask.bit_count() == 16 for mask in state)
        divisor = math.gcd(*state.values())
        state = {mask:value//divisor for mask,value in state.items()}
        formal,phase = to_cuda(state,16)
        assert all(mask.bit_count() == 16 for mask in formal)
        name = f'q3-theta16-{label}' + (f'-copy{copy}' if copy is not None else '')
        path = P06/f'actual-image-curvature-fourform-grade10-{name}-longitudinal.bin'
        path.write_bytes(b'P06PSGH1'+struct.pack('<I',len(formal))+
                         b''.join(struct.pack('<Iq',mask,value) for mask,value in sorted(formal.items())))
        entries.append({'name':name,'highest_archive':str(archive.relative_to(ROOT)),
                        'highest_archive_sha256':sha(archive),'highest16_support':len(highest16),
                        'D5_path_count':len(paths),'D5_support':len(state),'D5_divisor':divisor,
                        'formal_degree':16,'cyclic_phase':phase,'payload':str(path.relative_to(ROOT)),
                        'payload_sha256':sha(path)})
        print(name,len(highest16),len(state),len(formal),flush=True)
    report = {'schema':'p06-grade10-q3-theta16-primitive-sources-v1','passed':True,
              'entries':entries,'source_domain':'H2(V) tensor Lambda3(V), composed with i_p',
              'field_pairing_10010':'7/8','field_pairing_20100':'9',
              'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (PATH10010,PATH20100,PATHBASIS,FIELD)},
              'scope':'Four primitive q3 theta16 longitudinal channels, exact highest/D5/cyclic provenance. Null split jets, C_sigma, Fhat, and selector remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),flush=True)


if __name__ == '__main__':main()
