#!/usr/bin/env python3
"""Separate Morita assembly replay for two physical128 N1 correction lines."""
import hashlib
import json
import math
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/offshell11'))
import p06_grade24_h3_f1_probe as pbw_api
import p06_grade24_h3_right_q_type768_probe as fhat_api
import p06_selector_split_to_unit_fock_adapter as raw
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

BASE = ROOT / 'docs/11d-offshell-work/P06'
SOURCE = BASE / 'actual-image-selector-n1-128-live-total768-physical-source.json'
PRODUCER = BASE / 'actual-image-selector-n1-128-live-total768-unit-rows.json'
OUT = BASE / 'actual-image-selector-n1-128-live-unit-rows-independent-audit.json'


def multiply(x, y):
    return (x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0])


def selected_unit_input(source_records, unit_index, rotor, join_inverse, pbw, inverse_pbw,
                        morita_parity=1, split_bra_override=None):
    if split_bra_override is None:
        back = raw.inverse_unit_state(unit_index, rotor)
        # U_phys differs from the raw adapter's U_cd by the mixed parity.
        split_bra = {(a, r): (-c if a.bit_count()*r.bit_count() & 1 else c)
                     for (a, r), c in back.items()}
    else:
        split_bra = split_bra_override
    ket = defaultdict(lambda: (Fraction(0), Fraction(0)))
    for a, r, spinor, x, y in source_records:
        field = join_inverse[a]
        for (right_active, input_radial), input_scalar in split_bra.items():
            right_coordinate = right_active ^ 255
            right = join_inverse[spinor].get(right_coordinate)
            if right is None:
                continue
            charge_sign = -1 if (right_active & 0xaa).bit_count() & 1 else 1
            action, output_radial = split.prime_act(r, input_radial)
            if action == 0:
                continue
            scalar = input_scalar * charge_sign * action
            value = multiply((x, y), right)
            for left_active, left_coefficient in field.items():
                step = multiply(value, left_coefficient)
                key = (left_active << 8) | output_radial
                old = ket[key]
                ket[key] = (old[0] + morita_parity*scalar*step[0],
                            old[1] + morita_parity*scalar*step[1])
    ket = {k: v for k, v in ket.items() if v != (0,0)}
    unit = defaultdict(lambda: (Fraction(0), Fraction(0)))
    for split_state, value in ket.items():
        for unit_state, coeff in physical.physical_basis(split_state>>8, split_state&255, rotor).items():
            old = unit[unit_state]
            unit[unit_state] = (old[0]+coeff*value[0], old[1]+coeff*value[1])
    unit = {k:v for k,v in unit.items() if v != (0,0)}
    scale = math.lcm(*(part.denominator for value in unit.values() for part in value)) if unit else 1
    images = []
    for component in (0,1):
        vector = {state:int(value[component]*scale) for state,value in unit.items() if value[component]}
        images.append(fhat_api.left_f_after_t(vector,pbw,inverse_pbw)[0] if vector else {})
    return {'unit_input':unit_index, 'inverse_support':len(split_bra),
            'split_ket_support':len(ket), 'unit_ket_support':len(unit),
            'scale':scale, 'Fhat_support':[len(v) for v in images],
            'selected_rows': {str(row): [v.get(row,0) for v in images] for row in (26898,5739,10647)},
            'first_Fhat_real_imag': [[min(v),v[min(v)]] if v else None for v in images]}


def main():
    typed=json.loads(SOURCE.read_text())
    producer=json.loads(PRODUCER.read_text())
    rotor=raw.load_h()
    _, join_inverse=split.read_join()
    pbw=pbw_api.load_pbw()
    inverse_pbw={v:k for k,v in enumerate(pbw[0])}
    output=[]
    for item, original in zip(typed['entries'],producer['entries']):
        assert item['left_dimension']==original['left_dimension']
        rows=[selected_unit_input(item['free_records'],input_index,rotor,join_inverse,pbw,inverse_pbw,
                                  morita_parity=-1)
              for input_index in (54817,27031)]
        for row, old in zip(rows,original['columns']):
            assert row['split_ket_support']==old['contracted_split_support']
            assert row['unit_ket_support']==old['unit_ket_support']
            assert row['scale']==old['integer_scale']
            assert row['Fhat_support']==old['Fhat_support_real_imag']
            assert row['selected_rows']==old['selected_output_rows']
        control_input=tuple(original['positive_control_split_input'])
        control=selected_unit_input(item['free_records'],None,rotor,join_inverse,pbw,inverse_pbw,
                                    morita_parity=-1,
                                    split_bra_override={control_input:Fraction(1)})
        assert control['first_Fhat_real_imag']==original['positive_control_first_Fhat_real_imag']
        assert control['Fhat_support']==original['positive_control_Fhat_support_real_imag']
        output.append({'left_dimension':item['left_dimension'],'rows':rows,
                       'positive_control_first_Fhat_real_imag':control['first_Fhat_real_imag']})
    result={'schema':'p06-selector-n1-128-live-unit-rows-independent-audit-v3',
            'passed':True,'source_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
            'producer_sha256':hashlib.sha256(PRODUCER.read_bytes()).hexdigest(),
            'morita_parity':'-1 for odd left physical128 and odd right physical128',
            'entries':output,'scope':'Separate explicit C_F J^-1 rank-one assembly and U_phys input transport on two selected unit columns per live physical128 line. Nonzero split controls detect the odd-by-odd Morita sign. Fhat primitive backend is shared; no complete correction-space or selector verdict.'}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(hashlib.sha256(OUT.read_bytes()).hexdigest(),[(e['left_dimension'],[r['Fhat_support'] for r in e['rows']]) for e in output])


if __name__=='__main__':
    main()
