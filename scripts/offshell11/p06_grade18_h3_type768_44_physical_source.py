#!/usr/bin/env python3
"""Typed physical44 and radical-three source adapter for the h3 type768 line."""
import hashlib
import itertools
import json
import struct
from collections import defaultdict
from pathlib import Path
import numpy as np

from p06_grade24_h3_type768_physical_source import vector_numerators
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
HIGHEST=P06/'actual-image-curvature-fourform-grade18-h3-type768-highest.json'
PHASE=P06/'actual-image-curvature-fourform-grade24-h3-type768-highest.json'
REPS=ROOT/'results/physical_null_graviton_arrow_v1/device_report.json.bin'
OUT=P06/'actual-image-curvature-fourform-grade18-h3-type768-44-physical-source.json'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def gaussian(z):
    assert z.real==int(z.real) and z.imag==int(z.imag)
    return int(z.real),int(z.imag)
def main():
    highest=json.loads(HIGHEST.read_text());assert highest['passed']
    phases=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    assert len(phases)==16 and all(abs(x)==1 for x in phases)
    vector=highest['envelopes']['44']['highest_vectors']
    assert len(vector)==1 and len(vector[0])==15
    source=defaultdict(complex)
    for pair,spin,coefficient in vector[0]:
        a,b=pair;radical=tuple(spin)
        spin_phase=phases[spin[0]]*phases[spin[1]]*phases[spin[2]]
        for j,vj in vector_numerators(a):
            for k,vk in vector_numerators(b):
                value=coefficient*vj*vk*spin_phase
                source[j,k,radical]+=value
                source[k,j,radical]+=value
    source={key:value for key,value in source.items() if value}
    assert source and all(source[j,k,s]==source[k,j,s] for j,k,s in source)
    radicals=sorted(set(s for _,_,s in source))
    for radical in radicals:
        assert sum(source.get((j,j,radical),0) for j in range(9))==0
    pairs=list(itertools.combinations_with_replacement(range(9),2))
    free=pairs[:-1];assert len(free)==44 and pairs[-1]==(8,8)
    rep=np.array(struct.unpack_from('<149248i',REPS.read_bytes(),2120),dtype=np.int64).reshape(583,256)
    field_pairs=list(itertools.combinations_with_replacement(range(11),2))
    row_index={pair:i for i,pair in enumerate(field_pairs)}
    free_index={}
    for pair in free:
        j,k=pair
        row=rep[row_index[(j+2,k+2)],:44]
        nonzero=np.nonzero(row)[0]
        assert len(nonzero)==1 and row[nonzero[0]]==1
        free_index[pair]=int(nonzero[0])
    assert set(free_index.values())==set(range(44))
    records=[];recon_checks=0
    for radical in radicals:
        coeff=np.zeros(44,dtype=np.complex128)
        for pair,index in free_index.items():coeff[index]=source.get((*pair,radical),0)
        reconstructed=rep[:66,:44]@coeff
        for i,(a,b) in enumerate(field_pairs):
            expected=source.get((a-2,b-2,radical),0) if a>=2 and b>=2 else 0
            if reconstructed[i]!=expected:
                print('reconstruction mismatch',radical,i,(a,b),reconstructed[i],expected,flush=True)
                raise AssertionError('physical44 reconstruction')
            recon_checks+=1
        assert not np.any(rep[66:,:44]@coeff)
        for index,value in enumerate(coeff):
            if value:
                re,im=gaussian(value)
                records.append([index,*radical,re,im])
    assert records
    _,inverse=cd.read_join()
    fock={}
    for dual in (15,63):
        out=defaultdict(lambda:(0,0))
        for physical,a,b,c,re,im in records:
            for radial,factor in cd.radial_w3(a,b,c,dual).items():
                for active,z in inverse[physical].items():
                    prod=(re*z[0]-im*z[1],re*z[1]+im*z[0])
                    key=(active<<8)|radial
                    old=out[key]
                    out[key]=(old[0]+factor*prod[0],old[1]+factor*prod[1])
        fock[dual]={key:value for key,value in out.items() if value!=(0,0)}
    report={'schema':'p06-grade18-h3-type768-44-physical-source-v1','passed':True,
            'abstract_highest_terms':15,'physical_source_scale':'8 times normalized symmetric tensor from two vector numerators',
            'abstract_to_physical_spinor_phase':'product of three archived Chevalley phases',
            'physical44_free_coordinates':'9x9 transverse traceless symmetric, all pairs except (8,8)',
            'radical_triples':len(radicals),'source_records':records,
            'source_record_count':len(records),'trace_checks':len(radicals),
            'physical_representative_reconstruction_checks':recon_checks,
            'fock_diagnostics':{str(dual):{'support':len(row),'first':[min(row),*row[min(row)]]}
                                for dual,row in fock.items()},
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (HIGHEST,PHASE,REPS,cd.JOIN)},
            'scope':'Typed unique physical44 tensor radical Lambda3 spinor highest source and Fock input diagnostics. No M/N membership or Fhat correction image.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT),len(records),{k:len(v) for k,v in fock.items()})
if __name__=='__main__':main()
