#!/usr/bin/env python3
"""Complete invariant j7/j8 extension of the six-line coupled lift gate."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import shutil
import sys

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j6_full89_copy_response as action
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch

def read(name):
    path=BASE/name;x=json.loads(path.read_text());assert x['passed'],name
    return x
def q(x):return Fraction(*x) if isinstance(x,list) else Fraction(x)
def pair(x):return [x.numerator,x.denominator]
def digest(path):return sha256(path.read_bytes()).hexdigest()

def source_weights(relation,free):
    weights=defaultdict(Fraction)
    for index,outer in relation['fifty_joint_relations'][free]:
        if index<249:continue
        for source_index,inner in relation['p0_kernel_vectors'][index-249]:
            weights[tuple(relation['source_labels'][source_index])]+=q(outer)*q(inner)
    return {key:value for key,value in weights.items() if value}

def targets(j,spinor):
    result=[]
    for typ,copies in (('16',4),('128',2)):
        pivot=read(f'theta11_pair_j{11-j}_{typ}.json')
        for copy in range(copies):
            for item in pivot['exterior_pivot_rows']:
                radical=tuple(item['active']);active=tuple(item['radical'])
                mask,phase=batch.pair.mapped_mask(radical,active,spinor)
                result.append({'target_type':typ,'w_covectors':((copy,1),),
                               'physical_mask':mask,'physical_phase':phase,
                               'radical':list(radical),'active':list(active)})
    assert len(result)=={7:178,8:116}[j]
    return result

def modrank(columns,prime):
    basis={}
    for column in columns:
        vec=[x.numerator*pow(x.denominator,-1,prime)%prime for x in column]
        for p in sorted(basis):
            if vec[p]:
                a=vec[p];vec=[(x-a*y)%prime for x,y in zip(vec,basis[p])]
        p=next((i for i,x in enumerate(vec) if x),None)
        if p is not None:
            inv=pow(vec[p],-1,prime)
            basis[p]=[x*inv%prime for x in vec]
    return len(basis)

def main():
    assert shutil.disk_usage(ROOT).free>=15*2**30
    relation=read('theta10_j0123_lift_relation_basis.json')
    old_matrix=read('theta12_j6_j8_fixed2_joint_matrix_v1.json')
    old_sources=read('theta12_j6_j8_whole38_joint_matrix_v1.json')
    joint=read('theta12_j8_j9_j10_six_coupled_mod_v1.json')
    high=read('theta10_six_highgrade_momentum_v1.json')
    pre=read('theta12_lift_preflight.json')
    spinor,inverse_spinor=old.source_maps()
    _,inverse_action=batch.probe.actions()
    paction={rho:(beta,sign) for beta,rho,sign in pre['momentum_active_spinor_entries']}
    source_terms={free:source_weights(relation,free) for free in range(44,50)}
    old_append=[[Fraction(0)]*588 for _ in range(235)]
    high_append=[[Fraction(0)]*588 for _ in range(119)]
    six_append=[[Fraction(0)]*588 for _ in range(6)]
    support={}
    high_labels=[tuple(x) for x in joint['highgrade_source_labels']]
    old_labels=(
        [(7,'36','36',i) for i in range(34)]+
        [(7,'126','126',i) for i in range(55)]+
        [(8,'84','84p',i) for i in range(32)]+
        [(8,'84','84n',i) for i in range(32)])
    assert len(old_labels)==153
    old_index={label:i for i,label in enumerate(old_labels)}
    high_index={label:i for i,label in enumerate(high_labels)}
    for j in (7,8):
        target=targets(j,spinor)
        offset=0 if j==7 else 356
        needed={}
        for label in old_labels:
            degree,typ,branch,copy=label
            if degree in (j,j+1):needed[('old',degree,typ,branch)]=True
        for label in high_labels:
            degree,typ,branch,copy=label
            if degree in (j,j+1):needed[('high',degree,typ,branch)]=True
        for terms in source_terms.values():
            for degree,typ,branch,copy in terms:
                if degree==j:needed[('source',degree,typ,branch)]=True
        for kind,degree,typ,branch in sorted(needed):
            mode='momentum' if kind=='source' else 'd0'
            query=action.query(target,typ,branch,mode,degree,
                               inverse_action,spinor,inverse_spinor,paction)
            if kind=='source':
                vectors=read(f'theta10_source_highest_k{degree}_{typ}.json')['basis']
            else:
                low=12-degree
                name=(f'theta12_source_highest_fast_k{low}_{typ}.json'
                      if low>=2 else f'theta12_source_highest_k{low}_{typ}.json')
                original=read(name)['basis']
                # Frozen k7/k8 correction ABI uses a direct tuple swap;
                # k9 follows the separately audited signed-complement ABI.
                sign=-1 if degree==9 else 1
                vectors=[[[active,radical,pair(sign*q(v))]
                          for radical,active,v in vector] for vector in original]
            values=old.evaluate(query,typ,vectors,len(target))
            flat=[[x for row in col for x in row] for col in values]
            assert all(len(col)==2*len(target) for col in flat)
            if kind=='old':
                for copy,col in enumerate(flat):
                    index=old_index[degree,typ,branch,copy]
                    old_append[index][offset:offset+len(col)]=col
            elif kind=='high':
                for copy,col in enumerate(flat):
                    index=high_index[degree,typ,branch,copy]
                    high_append[index][offset:offset+len(col)]=col
            else:
                for free,terms in source_terms.items():
                    for copy,col in enumerate(flat):
                        factor=terms.get((degree,typ,branch,copy),Fraction(0))
                        if factor:
                            index=free-44
                            for i,value in enumerate(col):
                                six_append[index][offset+i]+=factor*value
            support[f'j{j}/{kind}/{degree}/{branch}']={
                'query_cells':sum(len(r) for r in query.values()),
                'basis_copies':len(vectors)}
            print('BLOCK',j,kind,degree,branch,
                  support[f'j{j}/{kind}/{degree}/{branch}'],flush=True)
    # Exact normalization canaries against the archived selected j7 and j8
    # rows for all 235 old nuisance columns and all six source columns.
    select7=[copy*18+i for i in range(18) for copy in (1,3)]+list(range(72,125))
    assert len(select7)==89
    def selected(col):
        j7=col[:356];j8=col[356:]
        return [j7[2*i+p] for i in select7 for p in (0,1)]+[
            j8[2*i+p]-j8[2*(i+24)+p]
            for i in range(12) for p in (0,1)]
    old_columns=[[q(x) for x in col] for col in old_matrix['nuisance_columns']]
    for n,(original,append) in enumerate(zip(old_columns,old_append)):
        got=selected(append);want=original[226:428]
        if got!=want:
            first=next(i for i,(a,b) in enumerate(zip(got,want)) if a!=b)
            raise AssertionError(('old ABI',n,first,got[first],want[first]))
    source_map={int(label):[q(x) for x in col]
                for label,col in zip(old_sources['source_labels'],old_sources['source_columns'])}
    for free,append in zip(range(44,50),six_append):
        got=selected(append);want=source_map[free][226:428]
        if got!=want:
            first=next(i for i,(a,b) in enumerate(zip(got,want)) if a!=b)
            raise AssertionError(('source ABI',free,first,got[first],want[first]))
    high_columns=[[q(x) for x in col] for col in joint['highgrade_column_rows']]
    for n,(original,append) in enumerate(zip(high_columns,high_append)):
        got=selected(append);want=original[226:428]
        if got!=want:
            first=next(i for i,(a,b) in enumerate(zip(got,want)) if a!=b)
            raise AssertionError(('high ABI',n,first,got[first],want[first]))
    checkpoint_path=BASE/'theta12_six_full_j7_j8_append_checkpoint_v1.json'
    checkpoint_path.write_text(json.dumps({
        'schema':'strict330-six-full-j7-j8-append-checkpoint-v1',
        'passed':True,'selected_projection_abi_columns':235+119+6,
        'selected_j7_permutation_preflight_sha256':digest(
            BASE/'theta12_j7_selected_permutation_preflight_v1.json'),
        'old_append':[[pair(x) for x in col] for col in old_append],
        'high_append':[[pair(x) for x in col] for col in high_append],
        'six_append':[[pair(x) for x in col] for col in six_append],
        'query_support':support,
    },sort_keys=True,separators=(',',':'))+'\n')
    print('CHECKPOINT',digest(checkpoint_path),flush=True)
    # Append complete invariant j7/j8 equations to the older 428 selected
    # equations and the already sealed j9/j10 equations.
    corrections=[col[:428]+append+[Fraction(0)]*156
                 for col,append in zip(old_columns,old_append)]
    corrections += [col[:428]+append+col[428:]
                    for col,append in zip(high_columns,high_append)]
    sources=[]
    for free,append in zip(range(44,50),six_append):
        highpart=[]
        for grade in ('9','10'):
            block=high['responses'][grade]
            sparse={i:(q(re),q(im)) for i,re,im
                    in block['nonzero_by_free'][str(free)]}
            for row in range(block['targets']):
                highpart.extend(sparse.get(row,(Fraction(0),Fraction(0))))
        sources.append(source_map[free]+append+highpart)
    print('ASSEMBLED',len(corrections),len(sources),
          sorted(set(len(c) for c in corrections+sources)),flush=True)
    assert len(corrections)==354 and all(len(c)==1172 for c in corrections+sources)
    ranks={str(p):{'correction':modrank(corrections,p),
                   'with_six_sources':modrank(corrections+sources,p)}
           for p in (65521,65537,65539)}
    report={'schema':'strict330-theta12-six-full-j7-j10-mod-v1','passed':True,
            'scope':'Complete Spin9-invariant j7/j8 extension of selected j6 and complete j9/j10 coupled correction equations for six source-only selected-kernel lines. Full j6 source/target, j11 correction spill and characteristic-zero membership remain separate. Modular ranks only.',
            'target_real_rows':1172,'old_corrections':235,'high_corrections':119,
            'source_labels':list(range(44,50)),'query_support':support,
            'selected_j7_j8_old_abi_canary_columns':235+119+6,
            'selected_j7_permutation_preflight_sha256':digest(
                BASE/'theta12_j7_selected_permutation_preflight_v1.json'),
            'append_checkpoint_sha256':digest(checkpoint_path),
            'modular_ranks':ranks,
            'full_j7_j8_old_append_columns':[[pair(x) for x in col]
                                             for col in old_append],
            'full_j7_j8_high_append_columns':[[pair(x) for x in col]
                                              for col in high_append],
            'full_j7_j8_six_append_columns':[[pair(x) for x in col]
                                             for col in six_append],
            'bindings':{str((BASE/name).relative_to(ROOT)):digest(BASE/name)
                        for name in ('theta10_j0123_lift_relation_basis.json',
                                     'theta12_j6_j8_fixed2_joint_matrix_v1.json',
                                     'theta12_j6_j8_whole38_joint_matrix_v1.json',
                                     'theta12_j8_j9_j10_six_coupled_mod_v1.json',
                                     'theta10_six_highgrade_momentum_v1.json',
                                     'theta12_lift_preflight.json')},
            'script_sha256':digest(Path(__file__))}
    path=BASE/'theta12_six_full_j7_j10_mod_v1.json'
    path.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(path.relative_to(ROOT)),
                      'sha256':digest(path),'ranks':ranks,'support':support}))

if __name__=='__main__':main()
