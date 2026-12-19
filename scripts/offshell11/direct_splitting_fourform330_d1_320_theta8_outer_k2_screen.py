#!/usr/bin/env python3
"""Necessary j2 outer correction screen for all 32 theta-eight k2 sources."""
import argparse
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
OUTER=BASE/'theta8_leading_outer_probe.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(matrix):
    rows=[list(row) for row in matrix]
    pivots=[];lead=0
    for column in range(len(rows[0])):
        pivot=next((r for r in range(lead,len(rows)) if rows[r][column]),None)
        if pivot is None:continue
        rows[lead],rows[pivot]=rows[pivot],rows[lead]
        value=rows[lead][column]
        rows[lead]=[x/value for x in rows[lead]]
        for r in range(len(rows)):
            if r==lead:continue
            factor=rows[r][column]
            if factor:
                rows[r]=[a-factor*b for a,b in zip(rows[r],rows[lead])]
        pivots.append((lead,column))
        lead+=1
        if lead==len(rows):break
    return lead,pivots


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--k',type=int,choices=(2,3,5,6),default=2)
    parser.add_argument('--joint-j2',action='store_true')
    args=parser.parse_args()
    k=args.k
    outer_path=(BASE/'theta8_leading_joint_j2_outer_probe.json'
                if args.joint_j2 else OUTER)
    outer=json.loads(outer_path.read_text())
    if not outer['passed'] or len(outer['rows'])!=200:
        raise AssertionError('outer probe')
    row_slice=slice(100,200) if k in (5,6) else slice(0,100)
    rows=[tuple(row) for row in outer['rows'][row_slice]]
    spinor,actions=probe.prepare()
    q=probe.reverse_action(rows,actions)
    needed={mask for _,mask in q}
    counts=({'36':11,'84':15,'126':16} if k in (3,5) else
            {'36':5,'84':8,'126':11})
    keys=[(label,copy,branch) for label,n in counts.items()
          for copy in range(n)
          for branch in (('84p','84n') if label=='84' else (label,))]
    outputs={key:[[Fraction(0),Fraction(0)] for _ in rows] for key in keys}
    groups=defaultdict(list)
    for key in keys:
        path,receipt=probe.transport_path(k,key[0],key[1])
        groups[path].append(key)
    bindings={str(outer_path.relative_to(ROOT)):sha(outer_path)}
    for path,group in sorted(groups.items()):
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
        for label,copy,branch in group:
            local=receipt['copies'].index(copy)
            transformed={ext:image.vector_transport(ext,branch) for ext in exts}
            target=outputs[label,copy,branch]
            for ext in exts:
                paired,metric=image.inverse_form_metric(ext)
                forms=transformed[ext]
                for radial,active,num,den in payload[index[paired]][local]:
                    mask,(mr,mi)=probe.mapped_mask(radial,active,spinor)
                    if mask not in needed:continue
                    coefficient=Fraction(metric*num,den)
                    for form,external in forms.items():
                        action=q.get((form,mask))
                        if not action:continue
                        er,ei=image.gaussian(external)
                        vr=mr*er-mi*ei;vi=mr*ei+mi*er
                        for row,qr,qi in action:
                            target[row][0]+=coefficient*(vr*qr-vi*qi)
                            target[row][1]+=coefficient*(vr*qi+vi*qr)
        print(json.dumps({'batch':path.name,'source_channels':len(group)}),flush=True)
    frozen=[]
    for witness in outer['witness_outputs']:
        frozen.append([tuple(Fraction(*x) for x in pair)
                       for pair in witness['values'][row_slice]])
    vectors=[outputs[key] for key in keys]+frozen
    matrix=[]
    for row in range(100):
        for part in range(2):
            matrix.append([vector[row][part] for vector in vectors])
    count=len(keys)
    rank_k2,_=rank([row[:count] for row in matrix])
    rank_plus1,_=rank([row[:count+1] for row in matrix])
    rank_plus2,_=rank(matrix)
    grade=5 if k in (5,6) else 2
    report={'schema':f'direct-splitting-fourform330-320-theta8-j{grade}-k{k}-screen-v1',
            'passed':True,'target_radical_grade':grade,
            'target_rows':len(rows),'j2_rows':len(rows) if grade==2 else 0,
            'k':k,'channels':len(keys),
            'source_keys':[list(key) for key in keys],
            'rank_source':rank_k2,'rank_plus_first_selected_witness':rank_plus1,
            'rank_plus_both_selected_witnesses':rank_plus2,
            'column_values':[[[[x.numerator,x.denominator] for x in pair]
                              for pair in outputs[key]] for key in keys],
            'bindings':bindings,
            'boundary':f'Exact 100-row j{grade} necessary screen for all k{k} channels '
                       'and two fixed central selected-kernel witnesses. A '
                       'failure excludes only their linear span at these rows; '
                       'the full central kernel may contain other vectors.'}
    out=BASE/(f'theta8_leading_joint_j2_outer_k{k}_screen.json' if args.joint_j2 and k in (5,6)
              else f'theta8_leading_outer_k{k}_screen.json')
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'ranks':[rank_k2,rank_plus1,rank_plus2]}))


if __name__=='__main__':main()
