#!/usr/bin/env python3
"""Direct unrestricted N5 row control for the grade14 h6 first target."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_selector_n5_radial_wedge_independent_audit import direct
from p06_selector_n6_radial_wedge_independent_audit import wedge
import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
OUT=P06/"actual-image-selector-grade14-h6-n5-native-positive-control-row4.json"
ROW=(27031,5739,10647)
LEFT,RIGHT,WORD=128,160,(0,1,2,14,15)


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    _,join=split.read_join();rotor=rotor_api.load_h()
    inverse=inverse_api.inverse_phys(ROW[0],rotor)
    total=[Fraction(0),Fraction(0)]
    contributions=0
    for (active,radial),coefficient in inverse.items():
        y=join[RIGHT].get(active^255)
        if y is None:continue
        csign=-1 if (active&0xaa).bit_count()&1 else 1
        graded=-1 if active.bit_count()&1 else 1
        # A direct 120-permutation W5 action, separately checked against the
        # cached recurrence on every contributing radial state.
        radial_outputs=direct(WORD,radial)
        assert radial_outputs==dict(wedge(WORD,radial))
        for radial_out,step in radial_outputs.items():
            for left_active,z in join[LEFT].items():
                basis=physical.physical_basis(left_active,radial_out,rotor)
                frow=660*(basis.get(ROW[1],0)+basis.get(ROW[2],0))
                if not frow:continue
                factor=coefficient*csign*graded*step*frow
                total[0]+=factor*(y[0]*z[0]-y[1]*z[1])
                total[1]+=factor*(y[0]*z[1]+y[1]*z[0])
                contributions+=1
    assert total==[-1320,0]
    receipt={"schema":"p06-grade14-h6-n5-native-positive-control-v1",
             "passed":True,"unit_input_output":[ROW[0],ROW[1]],
             "fhat_partner":ROW[2],"left_physical":LEFT,"right_physical":RIGHT,
             "radical_word":list(WORD),"exact_row":[str(x) for x in total],
             "direct_contributions":contributions,
             "scope":"Direct unrestricted physical-tensor N5 positive selected row. It validates that the row functional is not identically zero; this source is not asserted type768, C_sigma-admissible, or O-integral.",
             "input_sha256":{str(Path(split.__file__).relative_to(ROOT)):sha(Path(split.__file__))}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
