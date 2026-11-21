#!/usr/bin/env python3
"""Export exact physical-source and projected-action binary ABI for full d0."""
import argparse
import gzip
import hashlib
import itertools
import json
import struct
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOURCE=BASE/'theta8_leading_28term_abstract_combine.json'
BOUND=BASE/'theta8_leading_28term_full_action_bound.json'
PHASE=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
FORM_IDS={form:i for i,form in enumerate(itertools.combinations(range(11),4))}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def bits(mask):
    while mask:
        bit=mask&-mask
        yield bit.bit_length()-1
        mask^=bit


def mapped(mask_r,mask_a,spinor):
    parts=[spinor[0][i] for i in bits(mask_r)]+[
        spinor[1][i] for i in bits(mask_a)]
    labels=[i for i,_ in parts]
    sign=image.sign(labels)
    if not sign:raise AssertionError('spinor collision')
    coefficient=complex(sign)
    for _,phase in parts:coefficient*=complex(*phase)
    real,imag=image.gaussian(coefficient)
    if abs(real)+abs(imag)!=1:
        raise AssertionError('nonunit spinor transport')
    return sum(1<<i for i in labels),real,imag


def export_actions(gamma,c):
    path=BASE/'theta8_leading_projected_actions.bin'
    actions=sextic.projected_actions(gamma,c,[1,-1]+[1]*9,
                                     [c@x@(-c) for x in gamma])
    with path.open('wb') as handle:
        handle.write(b'TH8ACT01')
        handle.write(struct.pack('<III',330,32,11))
        for form in FORM_IDS:
            for beta in range(32):
                entries=actions[form][beta]
                if len(entries)!=11:raise AssertionError('action width')
                for a,alpha,value in entries:
                    real,imag=image.gaussian(value)
                    if not (-128<=real<128 and -128<=imag<128):
                        raise AssertionError('action i8')
                    handle.write(struct.pack('<BBbb',a,alpha,real,imag))
    return path


def export_group(key,item,spinor):
    kstr,branch=key.split(':')
    label=item['external_type']
    length={'36':2,'84':3,'126':4}[label]
    exts=list(itertools.combinations(range(9),length))
    ext_index={ext:i for i,ext in enumerate(exts)}
    mapped_forms=[None]*len(exts)
    paired_indices=[]
    for ext in exts:
        paired,metric=image.inverse_form_metric(ext)
        source_index=ext_index[paired]
        if mapped_forms[source_index] is not None:
            raise AssertionError('nonbijective inverse external metric')
        words=image.vector_transport(ext,branch)
        mapped_forms[source_index]=[(FORM_IDS[form],*image.gaussian(metric*value))
                                    for form,value in words.items()]
        paired_indices.append(source_index)
    if any(words is None for words in mapped_forms):
        raise AssertionError('unpaired external source')
    abstract_path=ROOT/item['payload']
    if sha(abstract_path)!=item['payload_sha256']:
        raise AssertionError('abstract payload hash')
    physical_path=BASE/f'theta8_leading_28term_physical_k{kstr}_{branch}.bin'
    records=0;max_coefficient=0;abstract_records=0
    with physical_path.open('wb') as out:
        out.write(b'TH8PHY01')
        out.write(struct.pack('<Q',0))
        with gzip.open(abstract_path,'rb') as src:
            if src.read(8)!=b'TH8ABS01':raise AssertionError('abstract magic')
            count,dimension,scale=struct.unpack('<IIq',src.read(16))
            if scale!=1 or dimension!=len(exts) or count!=item['aggregate_support']:
                raise AssertionError('abstract header')
            for _ in range(count):
                key,coefficient=struct.unpack('<Qq',src.read(16))
                ext_index=key>>32
                mask_r=(key>>16)&65535;mask_a=key&65535
                mask,mr,mi=mapped(mask_r,mask_a,spinor)
                for form,er,ei in mapped_forms[ext_index]:
                    real=coefficient*(mr*er-mi*ei)
                    imag=coefficient*(mr*ei+mi*er)
                    if not (-2**31<=real<2**31 and -2**31<=imag<2**31):
                        raise AssertionError('physical i32 overflow')
                    if not (real==0 or imag==0):
                        raise AssertionError('mixed physical coefficient')
                    out.write(struct.pack('<IIii',form,mask,real,imag))
                    records+=1
                    max_coefficient=max(max_coefficient,abs(real)+abs(imag))
                abstract_records+=1
            if src.read(1):raise AssertionError('trailing abstract bytes')
        out.seek(8)
        out.write(struct.pack('<Q',records))
    return physical_path,{'abstract_records':abstract_records,
                          'physical_records':records,
                          'max_physical_coefficient_abs':max_coefficient,
                          'bytes':physical_path.stat().st_size,
                          'sha256':sha(physical_path)}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--group',choices=('3:84p','4:126','4:36','5:84n'),required=True)
    args=parser.parse_args()
    source=json.loads(SOURCE.read_text())
    bound=json.loads(BOUND.read_text())
    if not source['passed'] or not bound['passed']:
        raise AssertionError('unsealed source/bound')
    g,c,h=scalar.frame()
    phase=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    spinor=image.spinor_maps(g,c,phase,cd.charge_dual())
    action_path=export_actions([g[1]+g[6],g[1]-g[6]]+h,c)
    physical_path,summary=export_group(args.group,source['groups'][args.group],spinor)
    out=BASE/f'theta8_leading_28term_physical_{args.group.replace(":","_")}.json'
    report={'schema':'direct-splitting-fourform330-320-theta8-physical-abi-v1',
            'passed':True,'group':args.group,'physical_payload':str(physical_path.relative_to(ROOT)),
            'physical':summary,
            'action_payload':str(action_path.relative_to(ROOT)),
            'action_sha256':sha(action_path),
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in (SOURCE,BOUND,PHASE,ROOT/source['groups'][args.group]['payload'])},
            'boundary':'Exact physical source/action ABI only. No P320 d0 '
                       'target reduction or kernel conclusion.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'group':args.group,**summary,'action_sha256':sha(action_path)}))


if __name__=='__main__':main()
