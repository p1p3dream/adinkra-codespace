#!/usr/bin/env python3
"""Direct native-B8 degree-three word controls for grade18 h4 rows."""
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
BASE=ROOT/'docs/11d-offshell-work/P06'
OUT=BASE/'actual-image-selector-grade18-h4-n3-native-word-independent-controls.json'
INPUTS=[
 (54817,26898,38433,-1,4,52,(0,1,14),(660,0)),
 (5864,27070,38635,-1,9,52,(0,1,2),(165,0)),
 (27031,5739,10647,1,128,160,(0,2,15),(1320,0)),
]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    _,join=split.read_join();h=rotor_api.load_h();identity=[(i,1) for i in range(32)]
    entries=[]
    for unit_input,output,partner,psign,left,right,triple,expected in INPUTS:
        inverse=inverse_api.inverse_phys(unit_input,h)
        a,b,c=triple
        terms=[((1<<a)|(1<<b)|(1<<c),1),
               (1<<c,-split.radial_b(a,b)),
               (1<<b,split.radial_b(a,c)),
               (1<<a,-split.radial_b(b,c))]
        total=[Fraction(0),Fraction(0)];contributing=0
        for (active,radial),coefficient in inverse.items():
            covector=join[right].get(active^255)
            if covector is None:continue
            csign=-1 if (active&0xaa).bit_count()%2 else 1
            for mask,word_factor in terms:
                if not word_factor:continue
                source_state,step=native.act_word(mask,(active<<8)|radial,identity)
                if not step:continue
                assert source_state>>8==active
                for left_active,z in join[left].items():
                    basis=physical.physical_basis(left_active,source_state&255,h)
                    frow=660*(basis.get(output,0)+psign*basis.get(partner,0))
                    if not frow:continue
                    real=covector[0]*z[0]-covector[1]*z[1]
                    imag=covector[0]*z[1]+covector[1]*z[0]
                    factor=coefficient*csign*step*word_factor*frow
                    total[0]+=factor*real;total[1]+=factor*imag
                    contributing+=1
        assert tuple(total)==expected
        entries.append({'unit_input_output':[unit_input,output],
                        'radical_triple':list(triple),'left_physical':left,
                        'right_physical':right,'direct_W3_row':[str(x) for x in total],
                        'nonzero_direct_terms':contributing,
                        'metric_contraction_terms_in_W3':sum(bool(v) for _,v in terms[1:])})
    receipt={'schema':'p06-selector-grade18-h4-n3-native-word-independent-controls-v1',
             'passed':True,'entries':entries,
             'scope':'Independent direct native-B8 Clifford word plus metric-contraction W3 controls for all three selected grade18 h4 rows. Checks U_phys, C_F J^-1 and exact two-term Fhat row values. Does not independently replay all 73,452 zero target-weight evaluations.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (split.JOIN,)}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),entries)
if __name__=='__main__':main()
