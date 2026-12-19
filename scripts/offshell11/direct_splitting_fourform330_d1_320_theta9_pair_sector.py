#!/usr/bin/env python3
"""Complete sector target pairing and momentum residual for theta-nine."""
import argparse
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta9_residual_probe as probe
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
W=BASE/'theta9_w320_dual_pairing.json'
PRE=BASE/'theta10_lift_preflight.json'
PHASE=ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def mapped_mask(radical,active,spinor):
    parts=[spinor[0][i] for i in radical]+[spinor[1][i] for i in active]
    labels=[index for index,_ in parts]
    orientation=image.sign(labels)
    if not orientation:raise AssertionError('spinor map collision')
    factor=complex(orientation)
    for _,pair in parts:factor*=complex(*pair)
    return sum(1<<index for index in labels),image.gaussian(factor)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('j',type=int,choices=(3,4,5))
    parser.add_argument('label',choices=('16','128'))
    args=parser.parse_args()
    M=BASE/f'theta9_target_highest_j{args.j}_{args.label}.json'
    OUT=BASE/f'theta9_pair_j{args.j}_{args.label}_sector_v2.json'
    m=json.loads(M.read_text());w=json.loads(W.read_text());pre=json.loads(PRE.read_text())
    if not (m['passed'] and w['passed'] and pre['passed']):
        raise AssertionError('input receipt')
    expected=pre['theta9_target_by_radical_degree'][args.j][args.label]
    if (m['radical_degree'],m['target_type'],m['multiplicity'])!=(args.j,args.label,expected):
        raise AssertionError('exterior type')
    highest=m['basis']
    owner=defaultdict(list)
    for copy,seed in enumerate(highest):
        for radial,active,coefficient in seed:
            owner[tuple(radial),tuple(active)].append((copy,coefficient))
    phase=json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    g,c,h=scalar.frame()
    spinor=image.spinor_maps(g,c,phase,cd.charge_dual())
    pivots=[]
    product=1
    for copy in range(expected):
        candidates=[(abs(items[0][1]),key,items[0][1])
                    for key,items in owner.items()
                    if len(items)==1 and items[0][0]==copy]
        if not candidates:raise AssertionError(('no singleton exterior pivot',copy))
        _,(radical,active),coefficient=min(candidates)
        mask,phase_pair=mapped_mask(radical,active,spinor)
        if (mask&65535).bit_count()!=args.j or mask.bit_count()!=9:
            raise AssertionError('physical pivot grade')
        product*=coefficient
        pivots.append({'copy':copy,'radical':radical,'active':active,
                       'abstract_coefficient':coefficient,
                       'physical_mask':mask,'physical_phase':list(phase_pair)})
    if len({x['physical_mask'] for x in pivots})!=expected:
        raise AssertionError('physical pivot collision')
    covectors=w['highest_covectors'][args.label]['covector_rows']
    expected_w=4 if args.label=='16' else 2
    if len(covectors)!=expected_w:raise AssertionError('W highest multiplicity')
    _,inverse=probe.actions()
    paction={rho:(beta,sign) for beta,rho,sign in pre['momentum_term_active_spinor_entries']}
    query=defaultdict(list)
    for spin_copy,covector in enumerate(covectors):
        for exterior_copy,pivot in enumerate(pivots):
            target=pivot['physical_mask']
            rowid=spin_copy*expected+exterior_copy
            for flat,wr,wi in covector:
                a,alpha=divmod(flat,32)
                for rho,(beta,psign) in paction.items():
                    if not (target>>rho&1):continue
                    source_mask=target^(1<<rho)
                    orientation=-1 if (source_mask&((1<<rho)-1)).bit_count()&1 else 1
                    for form,ar,ai in inverse[a,alpha,beta]:
                        factor=orientation*psign
                        cr=factor*(wr*ar-wi*ai)
                        ci=factor*(wr*ai+wi*ar)
                        if cr or ci:
                            query[form,source_mask].append((rowid,cr,ci))
    values=[[0,0] for _ in range(expected_w*expected)]
    read=0;hits=0
    for path in probe.SOURCES:
        for form,mask,re,im in probe.records(path):
            for rowid,cr,ci in query.get((form,mask),()):
                probe.add_complex(values[rowid],re,im,cr,ci)
                hits+=1
            read+=1
    if read!=24411536:raise AssertionError('physical source records')
    nonzero=[[j//expected,j%expected,*v] for j,v in enumerate(values) if any(v)]
    report={'schema':'direct-splitting-fourform330-theta9-pair-sector-v1',
            'passed':True,'radical_degree':args.j,'target_type':args.label,
            'W320_highest_copies':expected_w,
            'exterior_highest_copies':expected,
            'paired_invariant_target_dimension':expected_w*expected,
            'exterior_pivot_rows':pivots,
            'exterior_pivot_minor_diagonal_product':product,
            'projected_momentum_values':values,
            'nonzero_projected_rows':len(nonzero),
            'first_nonzero':nonzero[0] if nonzero else None,
            'physical_records_scanned':read,'relevant_action_hits':hits,
            'bindings':{str(path.relative_to(ROOT)):sha(path)
                        for path in [M,W,PRE,PHASE,probe.ACTIONS,*probe.SOURCES]},
            'boundary':'Complete exact Spin9-invariant target coordinate pairing for one j/type sector of the fixed theta8 momentum residual. It does not test theta10 correction image, other j/type blocks or full lift.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'nonzero':len(nonzero),'first_nonzero':report['first_nonzero']}))


if __name__=='__main__':main()
