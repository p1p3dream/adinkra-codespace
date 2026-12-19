#!/usr/bin/env python3
"""Independent unrestricted selected-row controls for grade14 h8 corrections."""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
from p06_grade14_h8_n7_weight_rows_independent_audit import wick
import p06_selector_n1_128_live_total768_unit_rows as inv
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
PRODUCER=P06/'actual-image-selector-grade14-h8-new-row-positive-controls.json'
OUT=P06/'actual-image-selector-grade14-h8-new-row-positive-controls-independent-audit.json'
CASES=(
 ((2452,1641,2454,-1),0,52,(0,1,14),-165),
 ((2452,1641,2454,-1),0,52,(0,1,2,12,15),-330),
 ((2452,1641,2454,-1),0,52,(0,1,2,3,12,13,14),-165),
 ((27031,5739,10647,1),128,160,(0,1,2,3,12,14,15),1320),
)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    _,join=split.read_join();rotor=rotor_api.load_h();rows=[]
    for row,left,right,word,expected in CASES:
        total=0j;terms=0
        for (A,R),coefficient in inv.inverse_phys(row[0],rotor).items():
            y=join[right].get(A^255)
            if y is None:continue
            sign=(-1 if (A&0xaa).bit_count()&1 else 1)*(-1 if A.bit_count()&1 else 1)
            for R2,step in wick(word,R):
                for active,z in join[left].items():
                    basis=physical.physical_basis(active,R2,rotor)
                    f=660*(basis.get(row[1],0)+row[3]*basis.get(row[2],0))
                    if f:
                        total+=coefficient*sign*step*f*complex(*y)*complex(*z)
                        terms+=1
        assert total==expected and terms==1,(row,left,right,word,total,terms)
        rows.append({'unit_input_output':list(row[:2]),'left_physical':left,
                     'right_physical':right,'radical_word':list(word),
                     'exact_row':[int(total.real),int(total.imag)],'nonzero_terms':terms})
    producer=json.loads(PRODUCER.read_text())
    assert producer['passed']
    assert [(x['input'],x['output'],x['left_physical'],x['right_physical'],x['radical_word'],int(x['exact_row'][0])) for x in producer['entries']]==[(row[0],row[1],l,r,list(w),v) for row,l,r,w,v in CASES]
    receipt={'schema':'p06-grade14-h8-new-row-positive-controls-independent-audit-v1',
             'passed':True,'entries':rows,'scope':'Independent exact unrestricted physical-tensor positive row controls. They do not establish type768, C_sigma membership, or O-integrality.',
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (PRODUCER,Path(split.__file__))}}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))
if __name__=='__main__':main()
