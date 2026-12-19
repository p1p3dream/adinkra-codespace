#!/usr/bin/env python3
"""Direct native-B8 word controls for the factorized N2 selected-row screen."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_strict_source_b8_probe as native
import vector_grade14_transverse_scalar_coordinate_charge_dual as join_api

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'docs/11d-offshell-work/P06'
SCREEN=BASE/'actual-image-selector-n2-weight-row-shortcut.json'
OUT=BASE/'actual-image-selector-n2-native-word-independent-controls.json'

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    screen=json.loads(SCREEN.read_text());assert screen['passed']
    _,join=join_api.read_join();h=rotor_api.load_h();identity=[(i,1) for i in range(32)]
    configs=[(54817,26898,38433,11,164,(0,2),(0,2640)),
             (5864,27070,38635,9,194,(0,1),(0,-165))]
    entries=[]
    for unit_input,output,partner,left,right,pair,expected in configs:
        inverse=inverse_api.inverse_phys(unit_input,h)
        total=[Fraction(0),Fraction(0)];terms=0
        for (active,radial),coefficient in inverse.items():
            covector=join[right].get(active^255)
            if covector is None:continue
            charge_sign=-1 if (active&0xaa).bit_count()%2 else 1
            source_state,step=native.act_word((1<<pair[0])|(1<<pair[1]),
                                              (active<<8)|radial,identity)
            if not step:continue
            assert source_state>>8==active
            for left_active,z in join[left].items():
                basis=physical.physical_basis(left_active,source_state&255,h)
                fock_row=660*(basis.get(output,0)-basis.get(partner,0))
                if not fock_row:continue
                real=covector[0]*z[0]-covector[1]*z[1]
                imag=covector[0]*z[1]+covector[1]*z[0]
                total[0]+=coefficient*charge_sign*step*fock_row*real
                total[1]+=coefficient*charge_sign*step*fock_row*imag
                terms+=1
        assert tuple(total)==expected
        entries.append({'unit_input':unit_input,'unit_output':output,
                        'radical_pair':list(pair),'left_physical':left,
                        'right_physical':right,'direct_native_word_row':[str(x) for x in total],
                        'contributing_terms':terms})
    receipt={'schema':'p06-selector-n2-native-word-independent-controls-v1',
             'passed':True,'entries':entries,
             'scope':'Independent direct native-B8 two-radical word action and unit-Fock selected-row positive controls for the N2 factorized scan. Both pairs are noncomplementary, so ordered product equals exterior antisymmetrization. Does not independently replay all zero target-weight columns.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (SCREEN,join_api.JOIN)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),entries)

if __name__=='__main__':main()
