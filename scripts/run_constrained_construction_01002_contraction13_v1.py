#!/usr/bin/env python3
"""Validate an exact single-channel wedge multiplicity matrix."""
import hashlib,json,re,subprocess,time
from pathlib import Path
root=Path(__file__).resolve().parents[1];out=root/'results/constrained_construction_01002_contraction13_v1'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
target=root/'results/constrained_construction_01002_wedge15_v1/sealed_report.json'
assert sha(target)=='ae97d54a1241a7a362fdd5c1e149e767a8246339db7707d05b3caed3caee55ec'
prior=json.loads(target.read_text())
for rec in prior['inputs']+prior['artifacts']:assert sha(root/rec['path'])==rec['sha256']
word_dir=root/'results/constrained_construction_01002_wedge15_v1'
words=json.loads((word_dir/'word_bindings.json').read_text())
for rec in words:assert sha(root/rec['path'])==rec['sha256']
targets=[root/f'data/eleven_dimensional_bridge/level13_01001_highest_weight_kernel_{i}.i16le' for i in (1,2)]
for p,h in zip(targets,['910f7ad2c05f518fe509b1d28b73c9be99f7f31483b4dc9821f4569f05695c8e','168e9ca333dfc33bfdd75ee9250cb9d62defb6039f022e1c20e75220904889d4']):assert sha(p)==h
old=root/'results/adynkra_11d_level15_bridge_validation.json'
assert sha(old)=='a60f45da974b999beb9f66efadd84ad7e821243f4b7ee8ef0edb461cee128387'
assert json.loads(old.read_text())['passed']
a=json.loads((root/'results/adynkra_11d_first_momentum_01001_from_01002_abstract.json').read_text());assert a['passed'] and a['multiplicity_one'] and a['kernel_dimension']==1
fixtures=[root/f'data/eleven_dimensional_spinor_bridge/level14_01002_highest_weight_kernel_{i}.i16le' for i in range(1,6)]
seen=set()
def include(p):
 if p in seen:return
 seen.add(p)
 for q in re.findall(r'^#include "([^"]+)"',p.read_text(),re.M):include(p.parent/q)
include(root/'cuda/constrained_construction_01002_contraction13_v1.cu')
seen.update(fixtures+[target,word_dir/'words.bin',word_dir/'word_bindings.json',Path(__file__).resolve(),root/'docs/constrained-construction-01002-contraction13-frozen-gate-20260913.md',root/'results/adynkra_11d_first_momentum_kernels.json',root/'src/eleven_dimensional_level16_couplings.rs',old])
seen.update(targets)
seen.update(root/r['path'] for r in words)
records=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(seen)]
(out/'input_bindings.json').write_text(json.dumps(records,indent=2)+'\n')
args=[word_dir/'words.bin']+targets+fixtures
first=None
for mode in ('normal','memcheck','synccheck','replay'):
 dest=out/(mode+'.json');log=out/(mode+'.log')
 if dest.exists() or log.exists():raise RuntimeError('refusing overwrite')
 cmd=[str(out/'probe')]+list(map(str,args))+[str(dest)]
 if mode in ('memcheck','synccheck'):cmd=['/usr/local/cuda/bin/compute-sanitizer','--tool',mode,'--error-exitcode','9']+cmd
 start=time.monotonic()
 (out/'progress.json').write_text(json.dumps({'state':'running','mode':mode})+'\n')
 with log.open('w') as f:subprocess.run(cmd,cwd=root,stdout=f,stderr=subprocess.STDOUT,check=True)
 value=json.loads(dest.read_text());assert value['passed'] and value['characteristic_zero'] and not value['full_Q_matrix_exported'] and not value['irreducibility_proved']
 assert value['checks']==807160 and value['raising_checks']==2379005 and value['target_raising_checks']==951602 and value['metric_checks']==10240 and value['prefixes']==661 and value['control']==1
 if mode in ('memcheck','synccheck'):assert 'ERROR SUMMARY: 0 errors' in log.read_text()
 if first is None:first=value
 assert value==first and sha(Path(str(dest)+'.bin'))==sha(out/'normal.json.bin')
 print(json.dumps({'mode':mode,'seconds':time.monotonic()-start,'report':value}),flush=True)
for r in records:assert sha(root/r['path'])==r['sha256']
artifacts=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(out.glob('*')) if p.suffix in ('.json','.bin','.log') and p.name not in ('run.log','sealed_report.json','progress.json')]
report={'schema':'constrained-construction-01002-contraction13-v1','passed':True,'inputs':records,'artifacts':artifacts,'binary_sha256':sha(out/'probe'),'boundary':'Complete exact invariant-contraction multiplicity matrix for one degree13 01001 channel across five degree14 01002 copies; not a closed Q module, splitting or irreducibility certificate.'}
(out/'sealed_report.json').write_text(json.dumps(report,indent=2)+'\n');(out/'progress.json').write_text('{"state":"completed","modes":4}\n')
print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
