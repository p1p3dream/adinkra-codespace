#!/usr/bin/env python3
"""Exact 56-row reduced d0 image of one theta-ten source channel."""
import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta9_residual_probe as probe
import direct_splitting_fourform330_d1_320_theta9_pair_j3_128 as pair
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
TRANSPORT=BASE/'theta10_source_k3_126_copy0_transport.json'
PAIR=BASE/'theta9_pair_j3_128.json'
W=BASE/'theta9_w320_dual_pairing.json'
PHASE=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
OUT=BASE/'theta10_k3_126_copy0_j3_128_image.json'
FORMS={form:i for i,form in enumerate(itertools.combinations(range(11),4))}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def multiply(a,b):
    return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])


def main():
    transport=json.loads(TRANSPORT.read_text())
    target=json.loads(PAIR.read_text())
    w=json.loads(W.read_text())
    if not (transport['passed'] and target['passed'] and w['passed']):
        raise AssertionError('input receipts')
    _,inverse=probe.actions()
    query=defaultdict(lambda:defaultdict(list))
    for spin_copy,covector in enumerate(w['highest_covectors']['128']['covector_rows']):
        for exterior_copy,pivot in enumerate(target['exterior_pivot_rows']):
            rowid=spin_copy*28+exterior_copy
            tmask=pivot['physical_mask']
            for flat,wr,wi in covector:
                a,alpha=divmod(flat,32)
                for beta in range(32):
                    if tmask>>beta&1:continue
                    smask=tmask|(1<<beta)
                    orientation=-1 if (smask&((1<<beta)-1)).bit_count()&1 else 1
                    for form,ar,ai in inverse[a,alpha,beta]:
                        cr,ci=multiply((wr,wi),(ar,ai))
                        cr*=orientation;ci*=orientation
                        if cr or ci:query[smask][form].append((rowid,cr,ci))
    payload=ROOT/transport['payload']
    if sha(payload)!=transport['payload_sha256']:
        raise AssertionError('transport payload hash')
    with gzip.open(payload,'rt') as handle:
        rows=json.load(handle)['rows']
    if len(rows)!=126:raise AssertionError('external dimension')
    exts=list(itertools.combinations(range(9),4))
    ext_index={ext:i for i,ext in enumerate(exts)}
    mapped_forms=[None]*126
    for ext in exts:
        paired,metric=image.inverse_form_metric(ext)
        source_index=ext_index[paired]
        if mapped_forms[source_index] is not None:
            raise AssertionError('paired external collision')
        mapped_forms[source_index]=[(FORMS[form],*image.gaussian(metric*coefficient))
                                    for form,coefficient in image.vector_transport(ext,'126').items()]
    if any(forms is None for forms in mapped_forms):
        raise AssertionError('external coevaluation incomplete')
    phase=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame()
    spinor=image.spinor_maps(g,c,phase,cd.charge_dual())
    values=[[Fraction(0),Fraction(0)] for _ in range(56)]
    records=0;matched_masks=0;hits=0;mutation=None
    for ext_index,copyrows in enumerate(rows):
        if len(copyrows)!=1:raise AssertionError('one copy payload')
        for radical,active,num,den in copyrows[0]:
            mask,phase_pair=pair.mapped_mask(radical,active,spinor)
            records+=1
            qform=query.get(mask)
            if qform is None:continue
            matched_masks+=1
            for form,er,ei in mapped_forms[ext_index]:
                for rowid,cr,ci in qform.get(form,()):
                    fr,fi=multiply(phase_pair,(er,ei))
                    vr,vi=multiply((fr,fi),(cr,ci))
                    values[rowid][0]+=Fraction(num*vr,den)
                    values[rowid][1]+=Fraction(num*vi,den)
                    hits+=1
                    if mutation is None and (vr or vi):
                        mutation=[ext_index,radical,active,rowid,vr,vi]
    if records!=transport['summary']['support_by_copy'][0]:
        raise AssertionError('abstract support')
    if mutation is None:raise AssertionError('no target action hit')
    encoded=[[[z.numerator,z.denominator] for z in row] for row in values]
    nonzero=[[j//28,j%28,*encoded[j]] for j,row in enumerate(values) if any(row)]
    residual=target['projected_momentum_values']
    ratio_minor=None
    for i in range(56):
        for j in range(i+1,56):
            ri=(Fraction(residual[i][0]),Fraction(residual[i][1]))
            rj=(Fraction(residual[j][0]),Fraction(residual[j][1]))
            vi=tuple(values[i]);vj=tuple(values[j])
            left=multiply(ri,vj);right=multiply(rj,vi)
            det=(left[0]-right[0],left[1]-right[1])
            if det!=(0,0):
                ratio_minor=[i,j,[[x.numerator,x.denominator] for x in det]]
                break
        if ratio_minor is not None:break
    report={'schema':'direct-splitting-fourform330-theta10-one-column-j3-128-image-v1',
            'passed':True,'source_channel':'k3/type126/copy0',
            'target_sector':'j3/type128/56-dimensional invariant pairing',
            'projected_d0_values_rational_pairs':encoded,
            'nonzero_projected_rows':len(nonzero),
            'first_nonzero':nonzero[0] if nonzero else None,
            'source_records_checked':records,'source_masks_reaching_target_query':matched_masks,
            'source_action_hits':hits,'single_record_coefficient_plus_one_mutation_delta':mutation,
            'first_nonproportional_defect_column_rows':ratio_minor,
            'bindings':{str(p.relative_to(ROOT)):sha(p) for p in (TRANSPORT,payload,PAIR,W,PHASE,probe.ACTIONS)},
            'boundary':'One exact correction source column projected to complete j3/type128 target coordinates. No rank or lift statement for the 444-channel correction space; other target sectors and off-support spill remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'nonzero':len(nonzero),'hits':hits,
                      'first_nonzero':report['first_nonzero']}))


if __name__=='__main__':main()
