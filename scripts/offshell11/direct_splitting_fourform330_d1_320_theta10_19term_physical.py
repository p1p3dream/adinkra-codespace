#!/usr/bin/env python3
"""Export the primitive 19-term theta-ten source in exact physical coordinates."""
import argparse
import hashlib
import itertools
import json
import math
import struct
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOURCE=BASE/'theta10_full_symbol_rank.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(0,1,2))
    parser.add_argument('branch',choices=('84p','36','126','84n'))
    args=parser.parse_args()
    if (args.k,args.branch) not in ((0,'84p'),(1,'36'),(1,'126'),(2,'84n')):
        raise AssertionError('19-term groups')
    witness=json.loads(SOURCE.read_text())
    support=witness['scalar_normalized_kernel_witness']['support']
    scale=math.lcm(*(den for _,num,den in support))
    if scale!=23950080:raise AssertionError('witness normalization')
    terms=[]
    for index,num,den in support:
        k,label,branch,copy=witness['source_labels'][index]
        if (k,branch)==(args.k,args.branch):
            integer=Fraction(num,den)*scale
            if integer.denominator!=1:raise AssertionError('integer coefficient')
            terms.append((label,copy,int(integer)))
    if not terms:raise AssertionError('empty source group')
    label=terms[0][0]
    if any(item[0]!=label for item in terms):raise AssertionError('mixed irrep')
    highest=BASE/f'theta10_source_highest_fast_k{args.k}_{label}.json'
    if not highest.exists():highest=BASE/f'theta10_source_highest_k{args.k}_{label}.json'
    basis=json.loads(highest.read_text())['basis']
    g,c,h=batch.scalar.frame()
    phase=json.loads(batch.PHASE.read_text())['abstract_spinor_phase_from_physical']
    spinor=batch.image.spinor_maps(g,c,phase,batch.cd.charge_dual())
    exts=list(itertools.combinations(range(9),{'36':2,'84':3,'126':4}[label]))
    ext_index={ext:i for i,ext in enumerate(exts)}
    mapped_forms=[None]*len(exts)
    for ext in exts:
        paired,metric=batch.image.inverse_form_metric(ext)
        index=ext_index[paired]
        if mapped_forms[index] is not None:raise AssertionError('paired index duplicate')
        mapped_forms[index]=[(batch.FORMS[form],*batch.image.gaussian(metric*value))
                             for form,value in batch.image.vector_transport(ext,args.branch).items()]
    if any(x is None for x in mapped_forms):raise AssertionError('external pairing')
    out=BASE/f'theta10_19term_physical_k{args.k}_{args.branch}.bin'
    records=0;abstract_records=0;max_abs=0;denominators=set();first=None
    with out.open('wb') as handle:
        handle.write(b'TH10PHY1');handle.write(struct.pack('<Q',0))
        for _,copy,weight in terms:
            _,rows=batch.lowering.transport(label,[{'radical_degree':args.k,
                                                    'copy':copy,'seed':basis[copy]}])
            for ext,copyrows in enumerate(rows):
                for radical,active,num,den in copyrows[0]:
                    denominators.add(den)
                    scaled=num*weight*4
                    if scaled%den:raise AssertionError(('nonintegral physical',den))
                    coefficient=scaled//den
                    mask,spin_phase=batch.pair.mapped_mask(radical,active,spinor)
                    if mask.bit_count()!=10 or (mask&65535).bit_count()!=args.k:
                        raise AssertionError('physical source theta/radical degree')
                    for form,er,ei in mapped_forms[ext]:
                        re,im=batch.multiply(spin_phase,(er,ei))
                        re*=coefficient;im*=coefficient
                        if not (-2**31<=re<2**31 and -2**31<=im<2**31):
                            raise AssertionError('physical i32 overflow')
                        if re and im:raise AssertionError('non-Gaussian monomial')
                        handle.write(struct.pack('<IIii',form,mask,re,im))
                        records+=1;max_abs=max(max_abs,abs(re)+abs(im))
                        if first is None and (re or im):
                            first={'copy':copy,'ext':ext,'form':form,
                                   'mask':mask,'coefficient':[re,im]}
                    abstract_records+=1
        handle.seek(8);handle.write(struct.pack('<Q',records))
    report={'schema':'direct-splitting-fourform330-theta10-19term-physical-v1',
            'passed':True,'radical_degree':args.k,'physical_branch':args.branch,
            'source_terms':terms,'primitive_witness_scalar':scale,
            'physical_integer_scale':4,'abstract_records':abstract_records,
            'physical_records':records,'max_physical_coefficient_abs':max_abs,
            'abstract_denominators':sorted(denominators),
            'first_nonzero_record':first,'payload':str(out.relative_to(ROOT)),
            'payload_sha256':sha(out),
            'bindings':{str(p.relative_to(ROOT)):sha(p)
                        for p in (SOURCE,highest,batch.PHASE)},
            'boundary':'Exact physical source ABI only. Full P320 derivative and '
                       'scalar direct reductions must be checked separately.'}
    receipt=BASE/f'theta10_19term_physical_k{args.k}_{args.branch}.json'
    receipt.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(receipt.relative_to(ROOT)),
                      'sha256':sha(receipt),'physical_records':records,
                      'max_coefficient':max_abs}),flush=True)


if __name__=='__main__':main()
