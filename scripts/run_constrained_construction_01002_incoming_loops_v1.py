#!/usr/bin/env python3
"""Validate exact Gram and six-arrow loop-centralizer certificates."""
import hashlib,json,re,subprocess,time
from pathlib import Path
root=Path(__file__).resolve().parents[1]
out=root/'results/constrained_construction_01002_incoming_loops_v1'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
seals={
 '01001_target15':'b1220beb0f9e93185dca091b4748090312518f813f27335e07750a8d731bf386',
 '01002_wedge15':'ae97d54a1241a7a362fdd5c1e149e767a8246339db7707d05b3caed3caee55ec',
 '01002_contraction13':'b71152e03d0954c6e79c8251813ab89fde5a16f7e343566960e5ba6eb8bb9c30',
 '01002_11001_survivors':'95d1cbfdc43ff1f005c1b7149131874aa8d282ab08d16b3c883b7b02097e6b18',
 '01002_three_channel_commutant':'8e8daa17f9790a70b16e2e614c6cd388e50ada3a5ff4b56710c5cee6f912c4d7'}
seen=set()
for family,h in seals.items():
 p=root/f'results/constrained_construction_{family}_v1/sealed_report.json'
 assert sha(p)==h
 d=json.loads(p.read_text())
 for r in d['inputs']+d['artifacts']:assert sha(root/r['path'])==r['sha256']
 seen.update([p,p.parent/'normal.json.bin'])
for k in range(1,6):seen.add(root/f'data/eleven_dimensional_spinor_bridge/level14_01002_highest_weight_kernel_{k}.i16le')
def include(p):
 if p in seen:return
 seen.add(p)
 for name in re.findall(r'^#include "([^"]+)"',p.read_text(),re.M):include(p.parent/name)
include(root/'cuda/constrained_construction_01002_incoming_loops_v1.cu')
seen.update([Path(__file__).resolve(),root/'docs/constrained-construction-01002-incoming-loop-frozen-gate-20260914.md',root/'src/eleven_dimensional_prepotential.rs',root/'src/eleven_dimensional_level16_couplings.rs'])
records=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(seen)]
(out/'input_bindings.json').write_text(json.dumps(records,indent=2)+'\n')
first=None
for mode in ('normal','memcheck','synccheck','replay'):
 p=out/(mode+'.json');log=out/(mode+'.log')
 if p.exists() or log.exists():raise RuntimeError('refusing overwrite')
 cmd=[str(out/'probe'),str(root),str(p)]
 if mode in ('memcheck','synccheck'):cmd=['/usr/local/cuda/bin/compute-sanitizer','--tool',mode,'--error-exitcode','9']+cmd
 start=time.monotonic()
 with log.open('w') as f:subprocess.run(cmd,cwd=root,stdout=f,stderr=subprocess.STDOUT,check=True)
 a=json.loads(p.read_text())
 assert a['passed'] and a['characteristic_zero'] and not a['full_Q_commutant'] and not a['irreducibility_proved']
 assert a['gram_ranks']==[5,2,2,3,2,2,3]
 assert a['modular_rank']+a['dimension']==50 and a['basis_rank']==a['dimension']
 assert a['full_checks']==100*a['dimension'] and a['metric_checks']==10240 and a['mutation_residuals']>0
 assert a['pairing_checks']==sum([56758,252162,161432,104875,252162,161432,104875])
 if mode in ('memcheck','synccheck'):assert 'ERROR SUMMARY: 0 errors' in log.read_text()
 if first is None:first=a
 assert a==first and sha(Path(str(p)+'.bin'))==sha(out/'normal.json.bin')
 print(json.dumps({'mode':mode,'seconds':time.monotonic()-start,'dimension':a['dimension'],'projector_rank':a['projector_rank']}),flush=True)
for r in records:assert sha(root/r['path'])==r['sha256']
artifacts=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(out.glob('*')) if p.suffix in ('.json','.bin','.log') and p.name not in ('run.log','sealed_report.json')]
d={'schema':'constrained-construction-incoming-loops-v1','passed':True,'inputs':records,'artifacts':artifacts,'binary_sha256':sha(out/'probe'),'boundary':'Exact commutant and reported projector only for the declared six-arrow exterior multiplicity diagram, not the full supercharge module.'}
(out/'sealed_report.json').write_text(json.dumps(d,indent=2)+'\n')
print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
