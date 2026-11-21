#!/usr/bin/env python3
"""Seal two exact adjacent exports sharing the four-copy20010 source."""
import hashlib,json,re,subprocess,time
from pathlib import Path
root=Path(__file__).resolve().parents[1];out=root/'results/constrained_construction_20010_extension_v1';packs=root/'results/constrained_construction_20010_extension_inputs_v1'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();seen=set()
for family,h in [('01002_incoming_loops','7b6ac6d0337e5d2caf6e3da3d5695e29f1f0292c85b0e95fe8840aa765dfbadc'),('01002_lefschetz_gap','8350f3dca772463860f65551c16e963095a7ebc70d7f0bebf5adc00dbca73314')]:
 p=root/f'results/constrained_construction_{family}_v1/sealed_report.json';assert sha(p)==h
 d=json.loads(p.read_text())
 for r in d['inputs']+d['artifacts']:assert sha(root/r['path'])==r['sha256']
 seen.add(p)
for r in json.loads((packs/'bindings.json').read_text()):
 p=root/r['path'];assert sha(p)==r['sha256'];seen.add(p)
seen.update(packs.glob('*'))
prior=root/'results/adynkra_11d_first_momentum_kernels.json';d=json.loads(prior.read_text());assert d['passed'];system=next(s for s in d['systems'] if s['dynkin_label']=='20010');assert system['expected_kernel_dimension']==4 and system['source_weight_space_columns']==47096
assert len(system['exact_kernel_vectors'])==4 and all(s['exact_kernel_verified'] and s['nonzero_residual_rows']==0 for s in system['exact_kernel_vectors'])
fixtures=[root/f'data/eleven_dimensional_spinor_bridge/level14_20010_highest_weight_kernel_{k}.i32le' for k in range(1,5)]
seen.update(fixtures+[prior,Path(__file__).resolve(),root/'docs/constrained-construction-20010-extension-frozen-gate-20260914.md',root/'src/eleven_dimensional_prepotential.rs',root/'src/eleven_dimensional_level16_couplings.rs'])
def include(p):
 if p in seen:return
 seen.add(p)
 for n in re.findall(r'^#include "([^"]+)"',p.read_text(),re.M):include(p.parent/n)
include(root/'cuda/constrained_construction_20010_extension_v1.cu')
records=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(seen)];(out/'input_bindings.json').write_text(json.dumps(records,indent=2)+'\n')
for target,names in [('11001',['11001_12.bin','11001_18.bin']),('30001',['30001.bin','30001.bin'])]:
 directory=out/target;directory.mkdir(exist_ok=True);first=None
 for mode in ('normal','memcheck','synccheck','replay'):
  p=directory/(mode+'.json');log=directory/(mode+'.log')
  if p.exists() or log.exists():raise RuntimeError('refusing overwrite')
  cmd=[str(out/'probe')]+[str(packs/n) for n in names]+[str(p) for p in fixtures]+[target,str(p)]
  if mode in ('memcheck','synccheck'):cmd=['/usr/local/cuda/bin/compute-sanitizer','--tool',mode,'--error-exitcode','9']+cmd
  start=time.monotonic()
  with log.open('w') as f:subprocess.run(cmd,cwd=root,stdout=f,stderr=subprocess.STDOUT,check=True)
  a=json.loads(p.read_text());assert a['passed'] and a['characteristic_zero'] and not a['projector_extension_decided']
  assert a['source_copies']==4 and a['zero_padding_columns']==1 and a['checks']==5*a['dimension'] and a['row_replay_checks']==a['dimension'] and a['mutation_residuals']>0
  if mode in ('memcheck','synccheck'):assert 'ERROR SUMMARY: 0 errors' in log.read_text()
  if first is None:first=a
  assert a==first and sha(Path(str(p)+'.bin'))==sha(directory/'normal.json.bin')
  print(json.dumps({'target':target,'mode':mode,'seconds':time.monotonic()-start,'rank':a['rank']}),flush=True)
for r in records:assert sha(root/r['path'])==r['sha256']
artifacts=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(out.rglob('*')) if p.is_file() and p.suffix in ('.json','.bin','.log') and p.name not in ('run.log','sealed_report.json')]
r={'schema':'constrained-construction-20010-extension-exports-v1','passed':True,'inputs':records,'artifacts':artifacts,'binary_sha256':sha(out/'probe'),'boundary':'Two exact degree15 exterior channels from four20010 copies, with zero padding. Shared-target projector extension remains a separate calculation.'}
(out/'sealed_report.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
