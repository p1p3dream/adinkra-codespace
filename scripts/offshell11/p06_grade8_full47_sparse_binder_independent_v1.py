#!/usr/bin/env python3
"""Bind independent remote sparse replay to complete grade-eight source provenance."""
from __future__ import annotations

from hashlib import sha256
import json
from pathlib import Path


ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/'docs/11d-offshell-work/P06'
REMOTE=P06/'actual-image-curvature-fourform-grade8-full47-remote-sparse-independent-v1.json'
SCRIPT=ROOT/'scripts/offshell11/p06_grade8_full47_remote_sparse_independent_v1.py'
SOURCE=P06/'actual-image-curvature-fourform-grade8-full47-source-manifest-independent-v1.json'
MANIFEST=P06/'actual-image-curvature-fourform-grade8-full47-allcharge-gpu-manifest-v1.json'
HASHES=P06/'actual-image-curvature-fourform-grade8-full47-allcharge-gpu-remote-hashes-v1.json'
RANK=P06/'actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json'
PRODUCER=P06/'actual-image-curvature-fourform-grade8-full47-allcharge-gpu-rank-binder-v1.json'
OUT=P06/'actual-image-curvature-fourform-grade8-full47-sparse-binder-independent-v1.json'


def sha(p):return sha256(p.read_bytes()).hexdigest()


def main():
 assert not OUT.exists()
 remote,source,manifest,hashes,rank,producer=[json.loads(p.read_text()) for p in
  (REMOTE,SOURCE,MANIFEST,HASHES,RANK,PRODUCER)]
 assert all(x['passed'] for x in (remote,source,manifest,hashes,rank,producer))
 assert len(remote['columns'])==len(hashes['entries'])==len(manifest['ordered_columns'])==47
 assert remote['manifest_sha256']==sha(MANIFEST)
 assert remote['remote_hashes_sha256']==sha(HASHES)
 assert remote['remote_rank_sha256']==sha(RANK)
 assert manifest['input_sha256'][str(SOURCE.relative_to(ROOT))]==sha(SOURCE)
 assert producer['input_sha256'][str(RANK.relative_to(ROOT))]==sha(RANK)
 for i,(local,inventory,ordered) in enumerate(zip(remote['columns'],hashes['entries'],manifest['ordered_columns'])):
  assert local['index']==inventory['index']==ordered['index']==i
  assert local['degree']==inventory['degree']==ordered['formal_degree']
  assert local['normal_replay_sha256']==inventory['normal_binary_sha256']
  assert local['channel_counts']==[inventory['image_nonzero'],*inventory['membership_nonzero']]
 for sign in ('plus','minus'):
  data=remote['branches'][sign]
  assert data['C_exact_rank']==3 and data['C_kernel_dimension']==44
  assert data['C_rows_checked_exactly']==rank['branches'][sign]['C_nonzero_rows_checked_exactly']==60612
  assert data['joint_witness_rows']==47 and data['Fhat_rank_on_C_kernel']==44
  assert all(x==47 for x in data['joint_modular_ranks'].values())
 result={'schema':'p06-grade8-full47-sparse-binder-independent-v1','passed':True,
         'complete_source_channels':47,'allcharge':True,
         'branches':{sign:remote['branches'][sign] for sign in ('plus','minus')},
         'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in
          (REMOTE,SCRIPT,SOURCE,MANIFEST,HASHES,RANK,PRODUCER)},
         'scope':'Hash-bound independent complete grade-eight allcharge source/image triage: C rank3/kernel44 and Fhat rank44 on C kernel. This does not assert a null-selector-compatible source or global parent theorem.'}
 OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
 print(OUT.relative_to(ROOT),sha(OUT))


if __name__=='__main__':main()
