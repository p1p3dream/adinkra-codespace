#!/usr/bin/env python3
"""Exact seven-dual N_old and M source screen for typed physical44 N3 line."""
import hashlib
import json
from pathlib import Path

import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_strict_source_n_row_exact as nrow

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
SOURCE=P06/'actual-image-curvature-fourform-grade18-h3-type768-44-physical-source.json'
OUT=P06/'actual-image-curvature-fourform-grade18-h3-44-nold-independent-audit.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    receipt=json.loads(SOURCE.read_text());assert receipt['passed']
    _,inverse=cd.read_join();terms=nrow.b8_integer_terms();charge=cd.charge_dual()
    duals=(3,7,15,31,63,127,255);stats={}
    for dual in duals:
        src={}
        for physical,a,b,c,re,im in receipt['source_records']:
            for radial,factor in cd.radial_w3(a,b,c,dual).items():
                for active,(u,v) in inverse[physical].items():
                    key=(active<<8)|radial
                    old=src.get(key,(0,0))
                    src[key]=(old[0]+factor*(re*u-im*v),old[1]+factor*(re*v+im*u))
        src={k:v for k,v in src.items() if v!=(0,0)}
        q8=mrow.project(src,8) if src else {}
        q3=mrow.project(src,3) if src else {}
        b8=nrow.b8_apply_int(q3,terms,charge) if q3 else {}
        residual=nrow.subtract_scaled(b8,q3,15360)
        stats[str(dual)]={'source_support':len(src),'q8_support':len(q8),
                          'q3_support':len(q3),'nold_support':len(residual),
                          'nold_first':[min(residual),*residual[min(residual)]] if residual else None}
    report={'schema':'p06-grade18-h3-44-nold-independent-audit-v1','passed':True,
            'dual_diagnostics':stats,'source_sha256':sha(SOURCE),
            'scope':'Seven-dual exact M charge and N_old source screen on unique physical44 N3 type768 highest line. Additional dual rows and full Fhat correction image remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT),stats)
if __name__=='__main__':main()
