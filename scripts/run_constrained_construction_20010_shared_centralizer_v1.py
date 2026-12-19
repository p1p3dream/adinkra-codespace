#!/usr/bin/env python3
"""Certify the shared-target extension decision in four exact GPU modes."""
import hashlib,json,re,subprocess,time
from pathlib import Path
root=Path(__file__).resolve().parents[1];out=root/'results/constrained_construction_20010_shared_centralizer_v1';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();seen=set()
for family,h in [('01002_incoming_loops','7b6ac6d0337e5d2caf6e3da3d5695e29f1f0292c85b0e95fe8840aa765dfbadc'),('20010_extension','89e45508fe12101fd6155c72f7b690ea06942cf33048b71079dbf46a92f74cbd'),('01002_11001_survivors','95d1cbfdc43ff1f005c1b7149131874aa8d282ab08d16b3c883b7b02097e6b18')]:
 p=root/f'results/constrained_construction_{family}_v1/sealed_report.json';assert sha(p)==h;d=json.loads(p.read_text())
 for r in d['inputs']+d['artifacts']:assert sha(root/r['path'])==r['sha256']
 seen.add(p)
for p in ['results/constrained_construction_01002_11001_survivors_v1/normal.json.bin','results/constrained_construction_20010_extension_v1/11001/normal.json.bin','results/constrained_construction_20010_extension_v1/30001/normal.json.bin']:
 seen.add(root/p)
for k in range(1,5):seen.add(root/f'data/eleven_dimensional_spinor_bridge/level14_20010_highest_weight_kernel_{k}.i32le')
def include(p):
 if p in seen:return
 seen.add(p)
 for n in re.findall(r'^#include "([^"]+)"',p.read_text(),re.M):include(p.parent/n)
include(root/'cuda/constrained_construction_20010_shared_centralizer_v1.cu')
seen.update([Path(__file__).resolve(),root/'docs/constrained-construction-20010-shared-centralizer-frozen-gate-20260914.md'])
records=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(seen)];(out/'input_bindings.json').write_text(json.dumps(records,indent=2)+'\n');first=None
for mode in ('normal','memcheck','synccheck','replay'):
 p=out/(mode+'.json');log=out/(mode+'.log')
 if p.exists() or log.exists():raise RuntimeError('refusing overwrite')
 cmd=[str(out/'probe'),str(root),str(p)]
 if mode in ('memcheck','synccheck'):cmd=['/usr/local/cuda/bin/compute-sanitizer','--tool',mode,'--error-exitcode','9']+cmd
 start=time.monotonic()
 with log.open('w') as f:subprocess.run(cmd,cwd=root,stdout=f,stderr=subprocess.STDOUT,check=True)
 a=json.loads(p.read_text());assert a['passed'] and not a['full_supermultiplet_commutant'] and not a['irreducibility_proved']
 assert a['gram_ranks']==[4,3,3,3] and a['mask_checks']==104875 and a['identity_checks']==88 and a['mutation_residuals']>0
 assert a['scalar_commutant_proved']==(a['modular_rank']==33) and a['characteristic_zero_decision']==a['scalar_commutant_proved']
 if mode in ('memcheck','synccheck'):assert 'ERROR SUMMARY: 0 errors' in log.read_text()
 if first is None:first=a
 assert a==first and sha(Path(str(p)+'.bin'))==sha(out/'normal.json.bin')
 print(json.dumps({'mode':mode,'seconds':time.monotonic()-start,'rank':a['modular_rank'],'scalar_commutant':a['scalar_commutant_proved']}),flush=True)
for r in records:assert sha(root/r['path'])==r['sha256']
artifacts=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(out.glob('*')) if p.suffix in ('.json','.bin','.log') and p.name not in ('run.log','sealed_report.json')]
r={'schema':'constrained-construction-shared20010-centralizer-v1','passed':True,'scalar_commutant_proved':first['scalar_commutant_proved'],'inputs':records,'artifacts':artifacts,'binary_sha256':sha(out/'probe'),'boundary':'Expanded ten-arrow exterior multiplicity diagram only. No full momentum-dependent supermultiplet or irreducibility theorem.'}
(out/'sealed_report.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
