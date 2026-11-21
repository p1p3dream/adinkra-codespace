#!/usr/bin/env python3
"""Independent unrestricted h10 N9 selected-row controls."""
from __future__ import annotations
import hashlib,json
from pathlib import Path
from p06_grade14_h10_n9_weight_rows_independent_audit import wick
import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
ROOT=Path(__file__).resolve().parents[2];P=ROOT/'docs/11d-offshell-work/P06'
PRIMARY=P/'actual-image-selector-grade14-h10-n9-positive-controls.json'
OUT=P/'actual-image-selector-grade14-h10-n9-positive-controls-independent-audit.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    x=json.loads(PRIMARY.read_text());assert x['passed'];_,join=split.read_join();rotor=rotor_api.load_h();rows=[]
    for e in x['entries']:
        inp,out,partner=e['input'],e['output'],e['fhat_partner']
        sign=1 if out==5739 else -1
        left,right,word=e['left_physical'],e['right_physical'],tuple(e['radical_word'])
        acc=0j;terms=0
        for (A,R),coefficient in inverse_api.inverse_phys(inp,rotor).items():
            y=join[right].get(A^255)
            if y is None:continue
            graded=(-1 if (A&0xaa).bit_count()&1 else 1)*(-1 if A.bit_count()&1 else 1)
            for R2,step in wick(word,R):
                for active,z in join[left].items():
                    image=physical.physical_basis(active,R2,rotor)
                    f=660*(image.get(out,0)+sign*image.get(partner,0))
                    if f:
                        acc+=coefficient*graded*step*f*complex(*y)*complex(*z)
                        terms+=1
        assert acc==complex(int(e['exact_row'][0]),int(e['exact_row'][1])) and terms==1
        rows.append({'input':inp,'output':out,'exact_row':[int(acc.real),int(acc.imag)],'nonzero_terms':terms})
    receipt={'schema':'p06-grade14-h10-n9-positive-controls-independent-audit-v1','passed':True,'entries':rows,
             'scope':'Independent Chevalley-W9 and physical Morita selected-row unrestricted positive controls. These tensors are not asserted type768, C_sigma-admissible or O-integral.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (PRIMARY,Path(split.__file__))}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n');print(sha(OUT))
if __name__=='__main__':main()
