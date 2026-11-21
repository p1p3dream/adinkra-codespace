#!/usr/bin/env python3
"""Original-transport off-sample central probe of the 28-term source."""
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
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta8_leading_outer_probe as probe

BASE=probe.BASE
CANDIDATE=BASE/'theta8_leading_28term_selected_difference.json'
SELECTED=BASE/'theta8_leading_selected_rows.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    candidate=json.loads(CANDIDATE.read_text())
    if not candidate['passed'] or candidate['source_support']!=28:
        raise AssertionError('candidate')
    spinor,actions=probe.prepare()
    old={tuple(row) for row in json.loads(SELECTED.read_text())['rows']}
    generated=(probe.sample_rows(4,'126',0,spinor,actions,3,600)+
               probe.sample_rows(4,'126',0,spinor,actions,4,600))
    rows=[row for row in generated if row not in old]
    if len(rows)<1000 or len(set(rows))!=len(rows):
        raise AssertionError(('insufficient holdout',len(rows)))
    q=probe.reverse_action(rows,actions)
    needed={mask for _,mask in q}
    outputs=[[Fraction(0),Fraction(0)] for _ in rows]
    groups=defaultdict(list)
    for k,branch,copy,weight in candidate['coefficients']:
        label='84' if branch in ('84p','84n') else branch
        path,_=probe.transport_path(k,label,copy)
        groups[path].append((branch,copy,weight))
    bindings={str(path.relative_to(ROOT)):sha(path) for path in (CANDIDATE,SELECTED)}
    hits=0
    for path,terms in sorted(groups.items()):
        receipt=json.loads(path.read_text())
        payload_path=ROOT/receipt['payload']
        if sha(payload_path)!=receipt['payload_sha256']:
            raise AssertionError('payload hash')
        bindings[str(path.relative_to(ROOT))]=sha(path)
        bindings[str(payload_path.relative_to(ROOT))]=sha(payload_path)
        with gzip.open(payload_path,'rt') as handle:
            payload=json.load(handle)['rows']
        exts=list(itertools.combinations(range(9),lowering.LENGTHS[receipt['label']]))
        index={ext:i for i,ext in enumerate(exts)}
        for branch,copy,weight in terms:
            local=receipt['copies'].index(copy)
            transformed={ext:image.vector_transport(ext,branch) for ext in exts}
            for ext in exts:
                paired,metric=image.inverse_form_metric(ext)
                forms=transformed[ext]
                for radial,active,num,den in payload[index[paired]][local]:
                    mask,(mr,mi)=probe.mapped_mask(radial,active,spinor)
                    if mask not in needed:continue
                    coefficient=Fraction(weight*metric*num,den)
                    for form,external in forms.items():
                        action=q.get((form,mask))
                        if not action:continue
                        er,ei=image.gaussian(external)
                        vr=mr*er-mi*ei;vi=mr*ei+mi*er
                        for row,qr,qi in action:
                            outputs[row][0]+=coefficient*(vr*qr-vi*qi)
                            outputs[row][1]+=coefficient*(vr*qi+vi*qr)
                            hits+=1
        print(json.dumps({'batch':path.name,'columns':len(terms)}),flush=True)
    nonzero=[(i,pair) for i,pair in enumerate(outputs) if pair!=[0,0]]
    out=BASE/'theta8_leading_28term_holdout_probe.json'
    report={'schema':'direct-splitting-fourform330-320-theta8-28term-holdout-v1',
            'passed':True,'holdout_complex_rows':len(rows),
            'holdout_grade3':sum((mask&65535).bit_count()==3 for _,_,mask in rows),
            'holdout_grade4':sum((mask&65535).bit_count()==4 for _,_,mask in rows),
            'nonzero_rows':len(nonzero),'action_hits':hits,
            'rows':[list(row) for row in rows],
            'nonzero_values':[[index,[[x.numerator,x.denominator] for x in pair]]
                              for index,pair in nonzero],
            'bindings':bindings,
            'boundary':'Original-transport exact P320 derivative on over 1000 '
                       'central target rows excluded from pilot selection. '
                       'A zero result does not prove full symbol membership.'}
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'rows':len(rows),'nonzero_rows':len(nonzero),
                      'first_nonzero':report['nonzero_values'][:2]}))


if __name__=='__main__':main()
