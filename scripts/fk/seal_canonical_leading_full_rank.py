#!/usr/bin/env python3
"""Seal the exact canonical leading rank from complete fused or resident outputs."""

import argparse
import hashlib
from pathlib import Path
import tempfile

import numpy as np

from audit_canonical_primal_covariant_merge import compare_ref,read_refs,status_path
from audit_canonical_primal_p3_publication import audit, PRIMES
from audit_canonical_primal_prefix_rank import check_all,rowminor,verify_rank
from export_primal_p2_rank_rows import ROWS,collect,load
from run_frozen_flat_top_leading import put,sh
from select_canonical_leading_pairs import eliminate
from verify_canonical_leading_stream import PLAN,shard_report
from verify_canonical_projected_word_pruning import check_pruned_shard,support


def run(overlay,canonical,refs,prior,calibration,shards,ranker,out,replacement,isolated,
        partial=False,pairs=None,full_shards=None,projection_canary=None,
        pruned_shards=None,reciprocal_ledger=None,pruning_canary=None,
        compact_shards=None,compact_canary=None,matrix_output=None):
    stat=load(prior);C=load(calibration)
    assert stat['complete_through_group']==26 and not stat['pending_B5_replacement_groups']
    assert C['full_group_output_matches_both_paths'] and C['later_bounded_output_matches_both_paths']
    assert C['plan_sha256']==PLAN
    if pairs is not None:
        assert pairs==sorted(set(pairs)) and all(0<=j<66 for j in pairs)
        assert projection_canary is not None
        P=load(projection_canary)
        assert P['pairs']==pairs and P['selected_rows_byte_identical'] and P['outside_projection_zero']
        assert P['group']==32 and P['words']==2 and P['source_transcript_unchanged']
        use=np.flatnonzero(np.isin((np.arange(ROWS)//64)%66,pairs))
    else:
        assert full_shards is None and projection_canary is None
        use=np.arange(ROWS)
    mf=Path('probe-output/p3-production-manifest.json')
    m=load(overlay/mf)
    assert m['manifest_sha256']==stat['manifest_sha256'] and sh(overlay/mf)==stat['manifest_file_sha256']
    labels={a['group_index']:a['global_ordinals'] for a in m['jobs'] if a['prime_index']==0}
    D=None
    if pruned_shards is not None:
        assert pairs is not None and reciprocal_ledger is not None and pruning_canary is not None
        D=load(pruning_canary)
        assert D['schema']=='11d-canonical-projected-word-pruning-audit-v1'
        assert D['manifest_sha256']==m['manifest_sha256'] and D['manifest_file_sha256']==sh(overlay/mf)
        assert D['pairs']==pairs
        assert {(k['group'],k['end'],k['group_words']) for k in D['matched']
                if k['rows_byte_identical'] is True}=={(0,6,6),(32,2,116),(36,483,483)}
    else:
        assert reciprocal_ledger is None and pruning_canary is None
    if compact_shards is not None:
        assert D is not None and compact_canary is not None
        H=load(compact_canary)
        assert H['schema']=='11d-compact-resident-leading-exact-replay-v1'
        M,=H['replays']
        assert M['group']==36 and M['ordinals']==labels[36] and M['words']==[0,483]
        assert M['checked_algebraic_fields_identical'] and M['gaussian_cells']==3*ROWS
        before,=[q for q in D['matched'] if q['group']==36]
        assert M['baseline_report_sha256']==before['projected_report_sha256']
        assert M['rows_sha256']==before['rows_sha256']
    else:
        assert compact_canary is None
    refs=read_refs(refs)
    private={}
    for x in isolated:
        g,r=x.split(':',1);g=int(g)
        assert g in labels and g not in private and g>26
        private[g]=Path(r)
    streams={}
    comparisons={}
    base_streams=[(shards,pairs,'unpruned')]
    if full_shards is not None:base_streams.append((full_shards,None,'unpruned'))
    if pruned_shards is not None:base_streams.append((pruned_shards,pairs,'pruned'))
    if compact_shards is not None:base_streams.append((compact_shards,pairs,'compact'))
    for folder,mask,mode in base_streams:
        pruned=mode!='unpruned'
        found=set()
        for a in folder.glob('leading-g*-w*.json'):
            z=load(a);g=z['group'];k=z['word_count_total']
            assert g in labels and g not in found and g>26
            found.add(g)
            z,b=shard_report(a,labels[g],k,True,mask)
            assert z['source_momentum_chart']=='default'
            assert z.get('compact_resident_leading_hook',False)==(mode=='compact')
            if pruned:
                s=reciprocal_ledger/f'pair-support-g{g:02d}.json'
                assert sh(s)==D['support_files_sha256'][s.name]
                check_pruned_shard(z,b,support(s,labels,pairs),pairs,complete=True)
            else:
                assert z.get('source_transcript_scope','all-words-in-range')=='all-words-in-range'
            r=np.frombuffer(b,dtype='<u4').reshape(3,len(labels[g]),ROWS,2)
            if mask is not None:
                assert not np.any(r[:,:,np.setdiff1d(np.arange(ROWS),use)])
            r=r[:,:,use]
            if g in streams:
                _,old,v=streams[g]
                assert np.array_equal(v,r)
                for key in ('source_pbw_plan_sha256','source_group_sha256','source_reciprocal_sha256'):
                    assert old[key]==z[key]
                if (z.get('source_transcript_scope','all-words-in-range')
                        ==old.get('source_transcript_scope','all-words-in-range')):
                    assert old['source_sha256_by_lane']==z['source_sha256_by_lane']
                if pruned:
                    comparisons.setdefault(g,{})['matching_'+mode+'_sha256']=sh(a)
                    continue
            streams[g]=(a,z,r)
    fused=[];resident={};evidence={}
    def succeeded(root,group):
        if root is None:
            return False
        f=status_path(root,group)
        if not f.is_file():
            return False
        x=load(f)
        return x['state']=='succeeded' and x['event']=='terminal'

    for g,cols in labels.items():
        if g in refs:
            r=next((q for q in replacement if succeeded(q,g)),None)
            if r is None:
                raise ValueError(f'missing successful B5 replacement for group {g}')
        elif g<=26:
            r=overlay
        else:
            r=None
            for q in [private.get(g),canonical]:
                if succeeded(q,g):
                    r=q;break
        if r is None:
            if g not in streams:
                assert partial,'missing fully published group '+str(g)
                continue
            f,s,b=streams[g];resident[g]=b
            assert all(not np.any(resident[g][j]>=p) for j,p in enumerate(PRIMES))
            evidence[g]=dict(mode='complete canonical resident stream',rows_sha256=s['rows_sha256'],
                report_sha256=sh(f),source_sha256=s['source_sha256_by_lane'],source_pbw_sha256=s['source_pbw_plan_sha256'],
                source_transcript_scope=s.get('source_transcript_scope','all-words-in-range'))
            evidence[g].update(comparisons.get(g,{}))
            if s.get('source_transcript_scope')=='projected-active-words':
                evidence[g]['reciprocal_ledger_sha256']=D['support_files_sha256'][f'pair-support-g{g:02d}.json']
            if s.get('compact_resident_leading_hook'):
                evidence[g]['compact_resident_leading_hook']=True
            continue
        assert (r/mf).read_bytes()==(overlay/mf).read_bytes()
        report=audit(r,g,cols,expected_words=refs[g][0]['next_word'] if g in refs else None)
        f=status_path(r,g)
        if g in refs:
            want=compare_ref(report,refs[g])
            assert want==stat['verified_B5_replacements'][str(g)]['source_binding']
        ck=load(f.with_name('checkpoint.json'));pr=report['terminal']['result']
        fused.append((ck,pr))
        evidence[g]=dict(mode='fused terminal',checkpoint_sha256=report['checkpoint_file_sha256'],
            root=str(r),source_sha256=pr[0]['source_terms_sha256'],source_pbw_sha256=pr[0]['pbw_plan_sha256'])
        if g in streams:
            a,z,b=streams[g]
            for key,term in (('source_pbw_plan_sha256','pbw_plan_sha256'),('source_group_sha256','source_group_sha256')):
                assert z[key]==pr[0][term]
            if z.get('source_transcript_scope')!='projected-active-words':
                assert z['source_sha256_by_lane']==pr[0]['source_terms_sha256']
                assert z['raw_terms_by_lane']==pr[0]['raw_terms_per_column']
            # Independent fused output and resident output must agree if both published.
            expected=b''.join(collect(m,[(ck,pr)],p)[c] for p in PRIMES for c in cols)
            shape=(3,len(cols),ROWS,2)
            assert np.array_equal(b,np.frombuffer(expected,dtype='<u4').reshape(shape)[:,:,use])
            evidence[g]['matching_resident_sha256']=sh(a)
            evidence[g].update(comparisons.get(g,{}))
    ords=sorted(c for g in evidence for c in labels[g])
    expected=list(range(77))
    if not partial:assert ords==expected
    if matrix_output is not None:
        assert pairs is not None and ords==expected
        matrix_output.mkdir(exist_ok=False)
    report={}
    with tempfile.TemporaryDirectory(prefix='canonical-leading-exact-') as d:
        for i,p in enumerate(PRIMES):
            rows={c:np.frombuffer(w,dtype='<u4').reshape(ROWS,2)[use] for c,w in collect(m,fused,p).items()}
            for g,v in resident.items():
                for c,one in zip(labels[g],v[i],strict=True):
                    assert c not in rows
                    rows[c]=one
            assert sorted(rows)==ords
            X=np.stack([rows[c] for c in ords],axis=1)
            if pairs is None:
                report[str(p)]=verify_rank(X,p,ords,ranker.resolve(strict=True),Path(d))
            else:
                ids,rr=eliminate(X,p)
                det,bases=rowminor(X[rr],ids,p)
                total=check_all(X,bases,p)
                report[str(p)]=dict(exact_finite_field_rank=len(ids),column_count=len(ords),row_count=len(X),
                    original_pivot_rows=use[rr].tolist(),pivot_ordinals=[ords[j] for j in ids],
                    independent_pivot_minor_value=det,selected_matrix_sha256=hashlib.sha256(X.tobytes()).hexdigest(),
                    right_kernel_columns=bases,independent_full_projected_kernel_residuals=total)
                if matrix_output is not None:
                    assert X.dtype==np.dtype('<u4')
                    with (matrix_output/f'p{p}.rows').open('xb') as f:
                        f.write(X.tobytes())
    witnesses=[int(p) for p,q in report.items() if q['exact_finite_field_rank']==77]
    lift=ords==expected and bool(witnesses)
    put(out,dict(schema='11d-canonical-leading-fixed-77-rank-v1',canonical_plan_sha256=PLAN,
        manifest_sha256=m['manifest_sha256'],covered_ordinals=ords,rank_checks=report,groups=evidence,
        hybrid_source_and_checkpoint_scope_explicit=True,calibration_sha256=sh(calibration),
        exact_momentum_pair_projection=pairs,projection_canary_sha256=sh(projection_canary) if projection_canary else None,
        pruning_canary_sha256=sh(pruning_canary) if pruning_canary else None,
        compact_canary_sha256=sh(compact_canary) if compact_canary else None,
        full_rank_witness_primes=witnesses,exact_zero_canonical_joint_kernel=lift,
        full_cubic_computed=False,physical_F_K_claim=False))


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('overlay','canonical','refs','prior','calibration','shards','ranker','out'):
        a.add_argument(k,type=Path)
    a.add_argument('--replacement',type=Path,action='append',required=True)
    a.add_argument('--isolated',action='append',default=[])
    a.add_argument('--partial',action='store_true')
    a.add_argument('--pairs',type=int,nargs='+')
    a.add_argument('--full-shards',type=Path)
    a.add_argument('--projection-canary',type=Path)
    a.add_argument('--pruned-shards',type=Path)
    a.add_argument('--reciprocal-ledger',type=Path)
    a.add_argument('--pruning-canary',type=Path)
    a.add_argument('--compact-shards',type=Path)
    a.add_argument('--compact-canary',type=Path)
    a.add_argument('--matrix-output',type=Path,help='Export all 77 selected row arrays to a new directory')
    run(**vars(a.parse_args()))
