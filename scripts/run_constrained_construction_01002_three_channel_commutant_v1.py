#!/usr/bin/env python3
"""Seal thin exact row-space and outgoing-commutant certificates."""
import hashlib,json,re,struct,subprocess,time
from pathlib import Path
root=Path(__file__).resolve().parents[1];out=root/'results/constrained_construction_01002_three_channel_commutant_v1';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
seals={'11001_survivors':'95d1cbfdc43ff1f005c1b7149131874aa8d282ab08d16b3c883b7b02097e6b18','wedge15':'ae97d54a1241a7a362fdd5c1e149e767a8246339db7707d05b3caed3caee55ec','contraction13':'b71152e03d0954c6e79c8251813ab89fde5a16f7e343566960e5ba6eb8bb9c30'}
seen=set()
for name,h in seals.items():
 p=root/f'results/constrained_construction_01002_{name}_v1/sealed_report.json';assert sha(p)==h;d=json.loads(p.read_text())
 for r in d['inputs']+d['artifacts']:assert sha(root/r['path'])==r['sha256']
 seen.add(p)
packed=b'TWO2X501'
for name in ('wedge15','contraction13'):
 p=root/f'results/constrained_construction_01002_{name}_v1/normal.json';a=json.loads(p.read_text());assert a['denominator']==1;packed+=struct.pack('<10q',*a['numerators']);seen.add(p)
assert (out/'channel_matrices.bin').read_bytes()==packed
source=root/'results/constrained_construction_01002_11001_survivors_v1/normal.json.bin'
def include(p):
 if p in seen:return
 seen.add(p)
 for name in re.findall(r'^#include "([^"]+)"',p.read_text(),re.M):include(p.parent/name)
include(root/'cuda/constrained_construction_01002_three_channel_commutant_v1.cu')
seen.update([source,out/'channel_matrices.bin',Path(__file__).resolve(),root/'docs/constrained-construction-01002-three-channel-commutant-frozen-gate-20260913.md',root/'cuda/constrained_construction_01002_11001_survivors_v1.cu'])
records=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(seen)];(out/'input_bindings.json').write_text(json.dumps(records,indent=2)+'\n')
first=None
for mode in ('normal','memcheck','synccheck','replay'):
 p=out/(mode+'.json');log=out/(mode+'.log')
 if p.exists() or log.exists():raise RuntimeError('refusing overwrite')
 cmd=[str(out/'probe'),str(source),str(out/'channel_matrices.bin'),str(p)]
 if mode in ('memcheck','synccheck'):cmd=['/usr/local/cuda/bin/compute-sanitizer','--tool',mode,'--error-exitcode','9']+cmd
 start=time.monotonic()
 with log.open('w') as f:subprocess.run(cmd,cwd=root,stdout=f,stderr=subprocess.STDOUT,check=True)
 a=json.loads(p.read_text());assert a['passed'] and a['characteristic_zero'] and not a['full_Q_commutant'] and not a['irreducibility_proved']
 assert a['source_rank']==3 and a['source_kernel_dimension']==2 and a['constraint_rank']==16 and a['commutant_dimension']==9 and a['row_checks']==104875 and a['kernel_checks']==209750 and a['commutant_checks']==162 and a['mutation_residuals']>0
 if mode in ('memcheck','synccheck'):assert 'ERROR SUMMARY: 0 errors' in log.read_text()
 if first is None:first=a
 assert a==first and sha(Path(str(p)+'.bin'))==sha(out/'normal.json.bin')
 print(json.dumps({'mode':mode,'seconds':time.monotonic()-start,'report':a}),flush=True)
for r in records:assert sha(root/r['path'])==r['sha256']
files=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(out.glob('*')) if p.suffix in ('.json','.bin','.log') and p.name not in ('run.log','sealed_report.json')]
r={'schema':'constrained-construction-three-outgoing-channel-commutant-v1','passed':True,'inputs':records,'artifacts':files,'binary_sha256':sha(out/'probe'),'boundary':'Exact 9-dimensional commutant for three outgoing arrows only; incoming adjoints and full supercharges are not included.'};(out/'sealed_report.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
