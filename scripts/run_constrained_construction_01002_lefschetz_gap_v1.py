#!/usr/bin/env python3
"""Seal the exact primitive-degree grouping of the retained diagram projector."""
import hashlib,json,re,subprocess,time
from pathlib import Path
root=Path(__file__).resolve().parents[1];out=root/'results/constrained_construction_01002_lefschetz_gap_v1'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
p=root/'results/constrained_construction_01002_incoming_loops_v1/sealed_report.json'
assert sha(p)=='7b6ac6d0337e5d2caf6e3da3d5695e29f1f0292c85b0e95fe8840aa765dfbadc'
d=json.loads(p.read_text())
for r in d['inputs']+d['artifacts']:assert sha(root/r['path'])==r['sha256']
seen={p,p.parent/'normal.json',root/'src/eleven_dimensional_prepotential.rs',Path(__file__).resolve(),root/'docs/constrained-construction-01002-lefschetz-gap-frozen-gate-20260914.md'}
for k in range(1,6):seen.add(root/f'data/eleven_dimensional_spinor_bridge/level14_01002_highest_weight_kernel_{k}.i16le')
def include(p):
 if p in seen:return
 seen.add(p)
 for name in re.findall(r'^#include "([^"]+)"',p.read_text(),re.M):include(p.parent/name)
include(root/'cuda/constrained_construction_01002_lefschetz_gap_v1.cu')
records=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(seen)]
(out/'input_bindings.json').write_text(json.dumps(records,indent=2)+'\n');first=None
for mode in ('normal','memcheck','synccheck','replay'):
 p=out/(mode+'.json');log=out/(mode+'.log')
 if p.exists() or log.exists():raise RuntimeError('refusing overwrite')
 cmd=[str(out/'probe'),str(root),str(p)]
 if mode in ('memcheck','synccheck'):cmd=['/usr/local/cuda/bin/compute-sanitizer','--tool',mode,'--error-exitcode','9']+cmd
 start=time.monotonic()
 with log.open('w') as f:subprocess.run(cmd,cwd=root,stdout=f,stderr=subprocess.STDOUT,check=True)
 a=json.loads(p.read_text());assert a['passed'] and a['characteristic_zero'] and not a['full_supermultiplet_split']
 assert a['full_checks']==283790 and a['commutator_checks']==283790 and a['mutation_residuals']>0
 if mode in ('memcheck','synccheck'):assert 'ERROR SUMMARY: 0 errors' in log.read_text()
 if first is None:first=a
 assert a==first and sha(Path(str(p)+'.bin'))==sha(out/'normal.json.bin')
 print(json.dumps({'mode':mode,'seconds':time.monotonic()-start,'fixture_join_passed':a['fixture_join_passed']}),flush=True)
for r in records:assert sha(root/r['path'])==r['sha256']
artifacts=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(out.glob('*')) if p.suffix in ('.json','.bin','.log') and p.name not in ('run.log','sealed_report.json')]
r={'schema':'constrained-construction-lefschetz-gap-v1','passed':True,'fixture_join_passed':first['fixture_join_passed'],'inputs':records,'artifacts':artifacts,'binary_sha256':sha(out/'probe'),'boundary':'Fixture-level primitive-degree grouping only. The six-arrow projector is not a full supermultiplet splitting.'}
(out/'sealed_report.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
