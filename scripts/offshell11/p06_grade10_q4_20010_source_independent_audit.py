#!/usr/bin/env python3
"""Independent four-copy theta18 20010 archived D5 and cyclic replay."""
from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import hashlib
import json
import math
import struct
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts'))
P06=ROOT/'docs/11d-offshell-work/P06'
OUT=P06/'actual-image-curvature-fourform-grade10-q4-theta18-20010-source-independent-audit.json'

import p06_grade10_q4_30100_source_independent_audit as prior

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def det4(rows):
    a=[[Fraction(v) for v in row] for row in rows];d=Fraction(1)
    for i in range(4):
        p=next(j for j in range(i,4) if a[j][i])
        if p!=i:a[i],a[p]=a[p],a[i];d=-d
        z=a[i][i];d*=z
        for j in range(i+1,4):
            t=a[j][i]/z;a[j]=[u-t*v for u,v in zip(a[j],a[i])]
    assert d.denominator==1
    return d.numerator

def main():
    from generate_level18_direct_kernels import half_groups,highest,weight_basis
    from p06_psi_gamma_traceless_highest import source_step
    from p06_curvature_fourform_theta28_scalar_gate import sign
    prod_path=P06/'actual-image-curvature-fourform-grade10-q4-theta18-20010-copies.json'
    paths_path=P06/'actual-image-curvature-fourform-grade18-q4-theta26-20010-longitudinal.json'
    field_audit_path=P06/'actual-image-curvature-fourform-grade18-hook-regular-field-independent-audit.json'
    prod,old,field=[json.loads(p.read_text()) for p in (prod_path,paths_path,field_audit_path)]
    assert all(x['passed'] for x in (prod,old,field))
    assert field['q4_20010']['opposite_invariant_pairing']=='21'
    routes=[tuple(x) for x in old['final_paths']]
    coeffs=old['integer_path_coefficients']
    assert len(routes)==len(coeffs)==29
    basis=weight_basis(18,highest('20010'),half_groups(0),half_groups(16))
    assert len(basis)==47096
    inputs=[prod_path,paths_path,field_audit_path]
    reports=[];states=[]
    for entry in prod['entries']:
        copy=entry['copy']
        archive=ROOT/f'data/eleven_dimensional_spinor_bridge/level18_20010_highest_weight_kernel_{copy}.i32le'
        values=struct.unpack('<'+'i'*len(basis),archive.read_bytes())
        seed={mask:v for mask,v in zip(basis,values) if v}
        assert len(seed)==entry['highest_support']
        assert all(not source_step(seed,r,True) for r in range(5))
        image=prior.descend(seed,routes,coeffs,source_step)
        divisor=math.gcd(*image.values())
        image={mask:v//divisor for mask,v in image.items()}
        assert divisor==entry['D5_divisor']
        positive_path=ROOT/entry['positive_D5']
        assert image==prior.read(positive_path,b'P06G10L1')
        cyclic_path=ROOT/entry['payload']
        cyclic=prior.read(cyclic_path,b'P06PSGH1')
        reconstructed={}
        for mask,v in cyclic.items():
            oldmask=prior.reverse32(mask^0xffffffff)
            factor=-1 if (18*17//2)&1 else 1
            factor*=-1
            for i in range(32):
                if oldmask>>i&1:factor*=sign(i)
            reconstructed[oldmask]=factor*v
        assert reconstructed==image
        states.append(image);inputs.extend((archive,positive_path,cyclic_path))
        reports.append({'copy':copy,'archive_support':len(seed),
                        'positive_support':len(image),'D5_divisor':divisor,
                        'cyclic_all_masks_equal':True})
        print(copy,len(seed),len(image),flush=True)
    masks=prod['independence_witness']['masks']
    rows=[[state.get(mask,0) for state in states] for mask in masks]
    det=det4(rows)
    assert rows==prod['independence_witness']['rows']
    assert det==prod['independence_witness']['determinant']==-44778700800
    receipt={'schema':'p06-grade10-q4-theta18-20010-source-independent-audit-v1',
             'passed':True,'field_pairing':'21','D5_paths':29,'entries':reports,
             'four_copy_minor':det,
             'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in inputs},
             'scope':'Independent archived highest, all29 D5 paths and all-mask cyclic source replay for four primitive grade10 q4 20010 copies, with prior independent field pairing bound. Common null jets, C_sigma and selector separate.'}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+'\n')
    print(sha(OUT),det)

if __name__=='__main__':main()
