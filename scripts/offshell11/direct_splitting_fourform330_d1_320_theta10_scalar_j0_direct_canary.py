#!/usr/bin/env python3
"""Direct physical L330 scalar-j0 control for one theta-ten highest seed."""
import argparse
import hashlib
import itertools
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
import direct_splitting_fourform330_d1_320_jet_witness as jet

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
TARGET=BASE/'theta10_leading_scalar_target_j0.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('k',type=int,choices=(0,1,2))
    parser.add_argument('label',choices=('36','84','126'))
    parser.add_argument('branch',choices=('36','84p','84n','126'))
    parser.add_argument('copy',type=int)
    args=parser.parse_args()
    if args.label=='84':
        if args.branch not in ('84p','84n'):raise AssertionError('branch')
    elif args.branch!=args.label:raise AssertionError('branch')
    highest=BASE/f'theta10_source_highest_fast_k{args.k}_{args.label}.json'
    if not highest.exists():highest=BASE/f'theta10_source_highest_k{args.k}_{args.label}.json'
    data=json.loads(highest.read_text())
    if not 0<=args.copy<data['multiplicity']:raise AssertionError('copy')
    target=json.loads(TARGET.read_text())
    tmask=target['coordinate_mask']
    _,rows=batch.lowering.transport(args.label,[{'radical_degree':args.k,
                                                  'copy':args.copy,
                                                  'seed':data['basis'][args.copy]}])
    exts=list(itertools.combinations(range(9),{'36':2,'84':3,'126':4}[args.label]))
    ext_index={ext:i for i,ext in enumerate(exts)}
    mapped_forms=[None]*len(exts)
    for ext in exts:
        paired,metric=batch.image.inverse_form_metric(ext)
        index=ext_index[paired]
        if mapped_forms[index] is not None:raise AssertionError('paired duplicate')
        mapped_forms[index]=[(batch.FORMS[form],*batch.image.gaussian(metric*coefficient))
                             for form,coefficient in batch.image.vector_transport(ext,args.branch).items()]
    phase=json.loads(batch.PHASE.read_text())['abstract_spinor_phase_from_physical']
    g,c,h=batch.scalar.frame()
    spinor=batch.image.spinor_maps(g,c,phase,batch.cd.charge_dual())
    gamma=[g[1]+g[6],g[1]-g[6]]+h
    metric=[1,-1]+[1]*9
    actions=[jet.matrices(gamma,c,metric,form)[0]
             for form in itertools.combinations(range(11),4)]
    value=[Fraction(0),Fraction(0)];records=0;hits=0;first=None
    for ext,copyrows in enumerate(rows):
        for radical,active,num,den in copyrows[0]:
            mask,spin_phase=batch.pair.mapped_mask(radical,active,spinor)
            records+=1
            if mask&tmask!=tmask or (mask^tmask).bit_count()!=2:continue
            extra=mask^tmask
            b1=(extra&-extra).bit_length()-1
            b2=(extra^(1<<b1)).bit_length()-1
            orientation=-1 if ((mask&((1<<b1)-1)).bit_count()+
                               (mask&((1<<b2)-1)).bit_count()-1)&1 else 1
            for form,er,ei in mapped_forms[ext]:
                ar,ai=batch.image.gaussian(orientation*actions[form][b1,b2])
                if not (ar or ai):continue
                fr,fi=batch.multiply(spin_phase,(er,ei))
                vr,vi=batch.multiply((fr,fi),(ar,ai))
                value[0]+=Fraction(num*vr,den);value[1]+=Fraction(num*vi,den)
                hits+=1
                if first is None and (vr or vi):
                    first={'source_record':[ext,radical,active,num,den],
                           'form':form,'physical_mask':mask,
                           'coefficient':[vr,vi],
                           'plus_one_source_delta':[vr,vi]}
    adj_path=BASE/f'theta10_leading_scalar_j0_adjoint_k{args.k}_{args.branch}.json'
    adj=json.loads(adj_path.read_text())
    expected=[Fraction(*x) for x in
              adj['scalar_coordinate_values_rational_pairs'][args.copy][0]]
    if value!=expected:raise AssertionError(('direct/adjoint mismatch',value,expected))
    report={'schema':'direct-splitting-fourform330-theta10-scalar-j0-direct-v1',
            'passed':True,'radical_degree':args.k,'external_type':args.label,
            'physical_branch':args.branch,'copy':args.copy,
            'source_records_checked':records,'action_hits':hits,
            'scalar_coordinate':[[x.numerator,x.denominator] for x in value],
            'first_contributing_record':first,
            'bindings':{str(p.relative_to(ROOT)):sha(p)
                        for p in (highest,TARGET,adj_path,batch.PHASE)},
            'boundary':'One direct physical scalar coordinate control only. '
                       'Complete 17D scalar target and p0 kernel remain open.'}
    out=BASE/f'theta10_scalar_j0_direct_k{args.k}_{args.branch}_copy{args.copy}.json'
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(out.relative_to(ROOT)),'sha256':sha(out),
                      'records':records,'hits':hits,'value':str(value)}),flush=True)


if __name__=='__main__':main()
