import argparse
import json
from pathlib import Path
from audit_canonical_primal_p3_publication import audit
from audit_canonical_primal_covariant_merge import blocks_key, compare_ref, read_refs

p=argparse.ArgumentParser()
for name in ('legacy','adapter','references'):
    p.add_argument(name,type=Path)
a=p.parse_args()
latest=read_refs(a.references)
m={}
for g,c,k in [(0,0,6),(16,21,1)]:
    base=audit(a.adapter/'plain',g,[c],expected_words=k)
    fast=audit(a.adapter/'fast',g,[c],expected_words=k)
    assert blocks_key(base)==blocks_key(fast)
    def semantics(x):
        return [{k:r[k] for k in ('source_group_sha256','pbw_plan_sha256','source_terms_sha256',
                    'flat_plan_sha256','raw_terms_per_column','expanded_contributions_per_column',
                    'reduced_expanded_contributions_per_column','p2_rows_sha256')}
                for r in x['terminal']['result']]
    assert semantics(base)==semantics(fast)
    binding=compare_ref(fast,latest[g]) if g==16 else None
    if g==0:
        legacy=audit(a.legacy,g,[c],expected_words=k)
        assert blocks_key(base)==blocks_key(legacy) and semantics(base)==semantics(legacy)
    m[g]={'word_count':k,'expanded_terms':fast['terminal']['result'][0]['raw_terms_per_column'],
          'sha256s':blocks_key(fast),'source_binding':binding,
          'plain_cubic_event_ms':base['terminal']['result'][0]['kernel_milliseconds'],
          'native_cubic_event_ms':fast['terminal']['result'][0]['kernel_milliseconds']}
print(json.dumps({'schema':'11d-primal-covariant-B5-adapter-real-canary-v1','groups':m,
                  'verified_legacy_zero_group':True,
                  'verified_corrected_group16_native_plain_exact':True},indent=2,sort_keys=True))
