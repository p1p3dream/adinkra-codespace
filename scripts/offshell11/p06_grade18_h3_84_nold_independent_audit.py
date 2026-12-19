#!/usr/bin/env python3
"""Independent typed physical84 triple-radical and exact N_old span audit."""
import hashlib
import itertools
import json
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import numpy as np

import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_strict_source_n_row_exact as nrow

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
HIGHEST=P06/'actual-image-curvature-fourform-grade18-h3-type768-highest.json'
PHASE=P06/'actual-image-curvature-fourform-grade24-h3-type768-highest.json'
PRODUCER=P06/'actual-image-curvature-fourform-grade18-h3-84-typed-nold.json'
REPS=ROOT/'results/physical_null_graviton_arrow_v1/device_report.json.bin'
OUT=P06/'actual-image-curvature-fourform-grade18-h3-84-nold-independent-audit.json'
V=(1,2,3,4,0,-4,-3,-2,-1)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def vector(index):
    v=V[index]
    if v==0:return [(8,-2)]
    slot=abs(v)-1
    return [(2*slot,-1),(2*slot+1,-1j if v>0 else 1j)]
def gaussian(z):
    assert z.real==int(z.real) and z.imag==int(z.imag)
    return int(z.real),int(z.imag)
def radial_b(a,b):return (-1 if (a&5).bit_count()&1 else 1) if a+b==15 else 0
def radial_w3(a,b,c,state):
    out={}
    for word,factor in (((a,b,c),1),((c,),-radial_b(a,b)),
                        ((b,),radial_b(a,c)),((a,),-radial_b(b,c))):
        if not factor:continue
        target=state;value=factor
        for x in reversed(word):
            step,target=cd.prime_act(x,target);value*=step
            if not value:break
        if value:out[target]=out.get(target,0)+value
    return {k:v for k,v in out.items() if v}
def source_records(seed,phases,triples):
    out=defaultdict(complex)
    for vectors,spinors,coefficient in seed:
        spin_phase=phases[spinors[0]]*phases[spinors[1]]*phases[spinors[2]]
        for choices in itertools.product(*(vector(v) for v in vectors)):
            axes=[x for x,_ in choices]
            if len(set(axes))<3:continue
            parity=sum(axes[i]>axes[j] for i in range(3) for j in range(i+1,3))
            z=coefficient*spin_phase*(-1 if parity&1 else 1)
            for _,v in choices:z*=v
            out[44+triples[tuple(sorted(axes))],*spinors]+=z
    return {k:v for k,v in out.items() if v}
def fock_source(records,dual,inverse):
    out=defaultdict(lambda:(0,0))
    for (physical,a,b,c),z in records.items():
        x,y=gaussian(z)
        for radial,factor in radial_w3(a,b,c,dual).items():
            for active,(u,v) in inverse[physical].items():
                key=(active<<8)|radial
                old=out[key]
                out[key]=(old[0]+factor*(x*u-y*v),old[1]+factor*(x*v+y*u))
    return {k:v for k,v in out.items() if v!=(0,0)}
def main():
    highest=json.loads(HIGHEST.read_text());target=json.loads(PRODUCER.read_text())
    assert highest['passed'] and target['passed']
    seeds=highest['envelopes']['84']['highest_vectors'];assert len(seeds)==3
    phases=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    triples={tri:i for i,tri in enumerate(itertools.combinations(range(9),3))}
    records=[source_records(seed,phases,triples) for seed in seeds]
    assert [len(r) for r in records]==target['source_record_supports']==[200,176,182]
    rep=np.array(struct.unpack_from('<149248i',REPS.read_bytes(),2120),dtype=np.int64).reshape(583,256)
    spacetime=list(itertools.combinations(range(11),3))
    recon=0
    for source in records:
        radicals=sorted(set(k[1:] for k in source))
        for radical in radicals:
            v=np.zeros(84,dtype=np.complex128)
            for physical in range(44,128):v[physical-44]=source.get((physical,*radical),0)
            full=rep[66:231,44:128]@v
            for row,axes in enumerate(spacetime):
                expected=source.get((44+triples[tuple(x-2 for x in axes)],*radical),0) if all(x>=2 for x in axes) else 0
                assert full[row]==expected
                recon+=1
            assert not np.any(rep[:66,44:128]@v) and not np.any(rep[231:,44:128]@v)
    _,inverse=cd.read_join()
    b8=nrow.b8_integer_terms();charge=cd.charge_dual()
    duals=(3,7,15,31,63,127,255)
    residuals={};diagnostics={}
    for dual in duals:
        for i,rec in enumerate(records):
            src=fock_source(rec,dual,inverse)
            q8=mrow.project(src,8) if src else {}
            q3=mrow.project(src,3) if src else {}
            b8q=nrow.b8_apply_int(q3,b8,charge) if q3 else {}
            rem=nrow.subtract_scaled(b8q,q3,15360)
            residuals[dual,i]=rem
            key=f'dual{dual}_seed{i}'
            expected=target['dual_diagnostics'][key]
            assert len(src)==expected['fock_support']
            assert len(q8)==expected['q8_support'] and len(q3)==expected['q3_support']
            assert len(rem)==expected['nold_support']
            if rem:assert [min(rem),*rem[min(rem)]]==expected['nold_first']
            diagnostics[key]={'fock_support':len(src),'q3_support':len(q3),'nold_support':len(rem)}
    kernel=(0,-13,9);rows=0
    for dual in duals:
        keys=set().union(*(residuals[dual,i] for i in range(3)))
        for key in keys:
            for part in (0,1):
                row=[residuals[dual,i].get(key,(0,0))[part] for i in range(3)]
                assert sum(x*y for x,y in zip(row,kernel))==0
                rows+=1
    witnesses=target['nold_rank_witnesses'];assert len(witnesses)==2
    for w in witnesses:
        row=[residuals[w['dual'],i].get(w['key'],(0,0))[w['part']] for i in range(3)]
        assert row==w['row']
    a,b=(w['row'] for w in witnesses)
    minors=[a[i]*b[j]-a[j]*b[i] for i in range(3) for j in range(i+1,3)]
    assert any(minors)
    report={'schema':'p06-grade18-h3-84-nold-independent-audit-v1','passed':True,
            'typed_record_supports':[len(r) for r in records],
            'physical_representative_checks':recon,
            'dual_diagnostics':diagnostics,'all_real_imag_rows_checked':rows,
            'nold_rank':2,'exact_kernel':list(kernel),'witness_minor':next(x for x in minors if x),
            'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (HIGHEST,PHASE,PRODUCER,REPS,cd.JOIN)},
            'scope':'Independent source phase/representation and N_old rank across seven dual columns for three physical84 N3 type768 copies. The 44 copy, full C_sigma kernel and Fhat correction image remain separate.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(OUT,sha(OUT))
if __name__=='__main__':main()
