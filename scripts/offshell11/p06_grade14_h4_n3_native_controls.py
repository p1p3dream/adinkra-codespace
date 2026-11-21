#!/usr/bin/env python3
"""Direct unrestricted native-W3 positive controls for grade14 h4 rows."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_strict_source_b8_probe as native
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
OUT=P06/"actual-image-selector-grade14-h4-n3-native-independent-controls.json"
ROWS=[(6169,5739,10647,128,160,(0,2,15),(-330,0)),
      (46241,27058,45673,160,128,(0,4,6),(2640,0))]


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    _,join=split.read_join()
    rotor=rotor_api.load_h()
    identity=[(i,1) for i in range(32)]
    entries=[]
    for unit_input,output,partner,left,right,triple,expected in ROWS:
        inverse=inverse_api.inverse_phys(unit_input,rotor)
        a,b,c=triple
        terms=[((1<<a)|(1<<b)|(1<<c),1),
               (1<<c,-split.radial_b(a,b)),
               (1<<b,split.radial_b(a,c)),
               (1<<a,-split.radial_b(b,c))]
        total=[Fraction(0),Fraction(0)]
        nonzero_direct=0
        for (active,radial),coefficient in inverse.items():
            right_bra=join[right].get(active^255)
            if right_bra is None:continue
            csign=-1 if (active&0xaa).bit_count()%2 else 1
            for mask,word_factor in terms:
                if not word_factor:continue
                source_state,step=native.act_word(mask,(active<<8)|radial,identity)
                if not step:continue
                assert source_state>>8==active
                for left_active,left_ket in join[left].items():
                    basis=physical.physical_basis(left_active,source_state&255,rotor)
                    frow=660*(basis.get(output,0)+basis.get(partner,0))
                    if not frow:continue
                    real=right_bra[0]*left_ket[0]-right_bra[1]*left_ket[1]
                    imag=right_bra[0]*left_ket[1]+right_bra[1]*left_ket[0]
                    factor=coefficient*csign*step*word_factor*frow
                    total[0]+=factor*real
                    total[1]+=factor*imag
                    nonzero_direct+=1
        assert tuple(total)==expected
        entries.append({"unit_input_output":[unit_input,output],
                        "fhat_partner":partner,"left_physical":left,
                        "right_physical":right,"radical_triple":list(triple),
                        "exact_unrestricted_row":[str(x) for x in total],
                        "nonzero_direct_terms":nonzero_direct})
    receipt={"schema":"p06-grade14-h4-n3-native-independent-controls-v1",
             "passed":True,"entries":entries,
             "scope":"Direct native Clifford W3 positive controls on two selected h4 rows. They show the unrestricted row functional is nonzero, not that a type768 constrained correction exists.",
             "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (split.JOIN,)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
