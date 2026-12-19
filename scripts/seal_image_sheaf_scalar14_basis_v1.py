#!/usr/bin/env python3
"""Seal the bounded invariant tensor prerequisite and its explicit scope."""
import hashlib,json
from pathlib import Path
root=Path(__file__).resolve().parent.parent
folder=root/'results/image_sheaf_scalar14_basis_v1'
records={}
def bind(p,expected=None):
    with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
    if expected is not None and h!=expected:raise ValueError('Hash mismatch: '+str(p))
    records[str(p.relative_to(root))]=h
v=json.loads((folder/'validation_report.json').read_text())
if not v['passed'] or [s['mode'] for s in v['stages']]!=['memcheck','synccheck','normal','replay']:raise ValueError('Incomplete validation')
bind(folder/'validation_report.json')
for p,h in v['source_and_binary_hashes'].items():bind(root/p,h)
for stage in v['stages']:
    r=stage['result']
    if r['rank']!=14 or r['join_gram_scale']!=4 or r['gram']!=[3782915136,1197504,78382080,1163973888,33312384,2257403904,-82301184] or r['mixed_gram_determinant_mod_1000000007']!=326363140:raise ValueError('Wrong exact result')
    for k in ['fock_physical_256_join_checked','operator_compression_computed','image_lattice_computed','socle_test_completed','irreducibility_proved']:
        if r[k]:raise ValueError('Scope overclaim')
    for suffix,key in [('.json','report_sha256'),('.log','log_sha256'),('.json.bin','payload_sha256')]:bind(folder/(stage['mode']+suffix),stage[key])
for p in ['docs/constrained-construction-image-sheaf-socle-compression-contract-20260913.md','docs/constrained-construction-image-sheaf-scalar14-basis-proof-20260913.md']:bind(root/p)
bind(Path(__file__).resolve())
report={'passed':True,'ambient_scalar_invariant_rank':14,'physical_active_radical_spinor_join_checked':True,'physical_active_radical_join_gram_scale':4,'fock_physical_256_join_checked':False,'operator_compression_computed':False,'image_lattice_computed':False,'socle_test_completed':False,'irreducibility_proved':False,'prior_scope':'Direct physical input payloads and prior producer/report dependencies are hash bound. Prior full character decomposition and physical closure are not freshly replayed.','artifacts':dict(sorted(records.items()))}
p=folder/'sealed_report.json';p.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'passed':True,'artifacts':len(records),'seal_sha256':hashlib.sha256(p.read_bytes()).hexdigest()}))
