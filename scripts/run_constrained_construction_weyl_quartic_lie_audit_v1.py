#!/usr/bin/env python3
"""Validate and seal the bounded covariant-D Weyl source quartic."""
import hashlib,json,re,subprocess,time
from pathlib import Path
root=Path(__file__).resolve().parents[1]
out=root/'results/constrained_construction_weyl_quartic_lie_audit_v1';out.mkdir(exist_ok=True)
binary=out/'probe';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
source=root/'results/constrained_construction_weyl_quartic_source_v1/normal.json.bin'
join=root/'results/constrained_construction_fock256_join_v1/normal.json.bin'
if sha(join)!='07f9205cd5c80c85d8e1955e968f0e14715d41a747cb523487857d81e3893780':raise RuntimeError('join payload')
if sha(source)!='54f8e5025a7defb1003bed790952a055ab272cbddc5172e8500185a2e209f6fa':raise RuntimeError('gamma binding')
prior=root/'results/constrained_construction_fock256_join_v1/sealed_report.json'
if sha(prior)!='755fb426995529bc33fb01eb413f52a7660929f7b8c25968467078ccdc0e9014':raise RuntimeError('join binding')
seen=set()
def bind(p):
    if p in seen:return
    seen.add(p)
    for name in re.findall(r'^#include "([^"]+)"',p.read_text(),re.M):bind(p.parent/name)
bind(root/'cuda/constrained_construction_weyl_quartic_lie_audit_v1.cu')
seen.update([source,join,root/'results/constrained_construction_weyl_quartic_source_v1/sealed_report.json',prior,Path(__file__).resolve(),root/'docs/constrained-construction-weyl-quartic-lie-audit-frozen-gate-20260913.md',root/'src/eleven_dimensional_prepotential.rs'])
records=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(seen)]
(out/'input_bindings.json').write_text(json.dumps(records,indent=2)+'\n')
values=[]
for mode in ('normal','memcheck','synccheck','replay'):
    path=out/(mode+'.json');log=out/(mode+'.log')
    if path.exists() or log.exists():raise RuntimeError('refusing overwrite')
    cmd=[str(binary),str(source),str(join),str(path)]
    if mode in ('memcheck','synccheck'):cmd=['/usr/local/cuda/bin/compute-sanitizer','--tool',mode,'--error-exitcode','9']+cmd
    (out/'progress.json').write_text(json.dumps({'state':'running','mode':mode,'completed':len(values)})+'\n')
    start=time.monotonic()
    with log.open('w') as f:subprocess.run(cmd,cwd=root,stdout=f,stderr=subprocess.STDOUT,check=True)
    value=json.loads(path.read_text())
    if not value['implementation_passed'] or not value['characteristic_zero'] or value['intended_covariance_passed'] or not value['intended_cartan_bad']:raise RuntimeError('scope/gate')
    if mode in ('memcheck','synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():raise RuntimeError('sanitizer marker')
    values.append(value)
    if value!=values[0] or sha(Path(str(path)+'.bin'))!=sha(out/'normal.json.bin'):raise RuntimeError('replay drift')
    print(json.dumps({'mode':mode,'wall_seconds':time.monotonic()-start,'report':value}),flush=True)
for rec in records:
    if sha(root/rec['path'])!=rec['sha256']:raise RuntimeError('input drift')
files=list(out.glob('*.json'))+list(out.glob('*.bin'))+list(out.glob('*.log'))
report={'schema':'constrained-construction-weyl-quartic-lie-audit-v1','passed':True,'inputs':records,'artifacts':[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(files) if p.name not in ('run.log','sealed_report.json','progress.json')],'binary_sha256':sha(binary),'boundary':'Exact negative convention audit: intended Weyl quartic polarization fails the saved coefficient Lie action.'}
(out/'sealed_report.json').write_text(json.dumps(report,indent=2)+'\n')
(out/'progress.json').write_text(json.dumps({'state':'completed','modes':4})+'\n')
print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
