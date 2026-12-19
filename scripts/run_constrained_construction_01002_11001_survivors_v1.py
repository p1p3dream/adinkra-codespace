#!/usr/bin/env python3
"""Validate an exact single-channel wedge multiplicity matrix."""
import hashlib,json,re,subprocess,time
from pathlib import Path
root=Path(__file__).resolve().parents[1];out=root/'results/constrained_construction_01002_11001_survivors_v1'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
target=root/'results/constrained_construction_01002_contraction13_v1/sealed_report.json'
assert sha(target)=='b71152e03d0954c6e79c8251813ab89fde5a16f7e343566960e5ba6eb8bb9c30'
prior=json.loads(target.read_text())
for rec in prior['inputs']+prior['artifacts']:assert sha(root/rec['path'])==rec['sha256']
words=json.loads((out/'word_bindings.json').read_text())
for rec in words:assert sha(root/rec['path'])==rec['sha256']
for rec in words[:2]:
 raw=json.loads((root/rec['path']).read_text());a=raw.get('certificate',raw);assert raw['passed'] and a['passed'] and a['multiplicity_one'] and a['kernel_dimension']==1
fixtures=[root/f'data/eleven_dimensional_spinor_bridge/level14_01002_highest_weight_kernel_{i}.i16le' for i in range(1,6)]
seen=set()
def include(p):
 if p in seen:return
 seen.add(p)
 for q in re.findall(r'^#include "([^"]+)"',p.read_text(),re.M):include(p.parent/q)
include(root/'cuda/constrained_construction_01002_11001_survivors_v1.cu')
seen.update(fixtures+[target,out/'words12.bin',out/'words18.bin',out/'word_bindings.json',Path(__file__).resolve(),root/'docs/constrained-construction-01002-11001-survivors-frozen-gate-20260913.md',root/'results/adynkra_11d_first_momentum_kernels.json',root/'src/eleven_dimensional_level16_couplings.rs',root/'results/constrained_construction_01002_wedge15_v1/sealed_report.json'])
seen.update(root/r['path'] for r in words)
records=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(seen)]
(out/'input_bindings.json').write_text(json.dumps(records,indent=2)+'\n')
args=[out/'words12.bin',out/'words18.bin']+fixtures
first=None
for mode in ('normal','memcheck','synccheck','replay'):
 dest=out/(mode+'.json');log=out/(mode+'.log')
 if dest.exists() or log.exists():raise RuntimeError('refusing overwrite')
 cmd=[str(out/'probe')]+list(map(str,args))+[str(dest)]
 if mode in ('memcheck','synccheck'):cmd=['/usr/local/cuda/bin/compute-sanitizer','--tool',mode,'--error-exitcode','9']+cmd
 start=time.monotonic()
 (out/'progress.json').write_text(json.dumps({'state':'running','mode':mode})+'\n')
 with log.open('w') as f:subprocess.run(cmd,cwd=root,stdout=f,stderr=subprocess.STDOUT,check=True)
 value=json.loads(dest.read_text());assert value['passed'] and value['characteristic_zero'] and not value['full_target_multiplicity_matrix_exported'] and not value['irreducibility_proved']
 assert value['checks']==524375 and value['raising_checks']==1410055 and value['prefixes']==114 and value['record_checks']==6092 and value['restriction_checks']==209750 and value['control']==1
 if mode in ('memcheck','synccheck'):assert 'ERROR SUMMARY: 0 errors' in log.read_text()
 if first is None:first=value
 assert value==first and sha(Path(str(dest)+'.bin'))==sha(out/'normal.json.bin')
 print(json.dumps({'mode':mode,'seconds':time.monotonic()-start,'report':value}),flush=True)
for r in records:assert sha(root/r['path'])==r['sha256']
artifacts=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(out.glob('*')) if p.suffix in ('.json','.bin','.log') and p.name not in ('run.log','sealed_report.json','progress.json')]
report={'schema':'constrained-construction-01002-11001-survivors-v1','passed':True,'inputs':records,'artifacts':artifacts,'binary_sha256':sha(out/'probe'),'boundary':'Complete ambient11001 wedge outputs and exact rank of the remaining two source combinations; not a closed Q module, splitting or irreducibility certificate.'}
(out/'sealed_report.json').write_text(json.dumps(report,indent=2)+'\n');(out/'progress.json').write_text('{"state":"completed","modes":4}\n')
print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
