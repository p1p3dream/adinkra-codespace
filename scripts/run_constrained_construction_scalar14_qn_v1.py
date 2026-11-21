#!/usr/bin/env python3
"""Seal exact scalar operator compression with source and variance bindings."""
import hashlib,json,re,subprocess,time
from pathlib import Path
root=Path(__file__).resolve().parents[1]
out=root/'results/constrained_construction_scalar14_qn_v1';out.mkdir(exist_ok=True)
binary=out/'probe';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
spec=[('results/image_sheaf_scalar14_basis_v1/normal.json.bin','2fe9c1b0ffe43218139b0af78b07b4a1e9189d49b889150601f7077648a27a7c'),('results/constrained_construction_fock256_join_v1/normal.json.bin','07f9205cd5c80c85d8e1955e968f0e14715d41a747cb523487857d81e3893780'),('results/physical_null_graviton_arrow_v1/device_report.json.bin','b1d12e54191faa0c362d991ee6c985a5a30cd6d07c8dc99671567452957b3378'),('results/physical_null_susy_closure_v1/device_report.json.bin','69891cf1e52815a03b0140617985204440de16c8b6acbf8e1d6a9b8b774482a6')]
inputs=[root/p for p,h in spec]
for p,h in spec:
    if sha(root/p)!=h:raise RuntimeError('input binding '+p)
priors=[root/p for p in ('results/image_sheaf_scalar14_basis_v1/sealed_report.json','results/constrained_construction_fock256_join_v1/sealed_report.json','results/physical_null_susy_closure_v1/report.json')]
for p in priors:
    if not json.loads(p.read_text())['passed']:raise RuntimeError('prior gate')
seen=set()
def bind(p):
    if p in seen:return
    seen.add(p)
    for name in re.findall(r'^#include "([^"]+)"',p.read_text(),re.M):bind(p.parent/name)
bind(root/'cuda/constrained_construction_scalar14_qn_v1.cu')
seen.update(inputs+priors+[Path(__file__).resolve(),root/'docs/constrained-construction-scalar14-qn-frozen-gate-20260913.md',root/'docs/constrained-construction-scalar14-sl2-compression-audit-20260913.md'])
records=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(seen)]
(out/'input_bindings.json').write_text(json.dumps(records,indent=2)+'\n')
values=[]
for mode in ('normal','memcheck','synccheck','replay'):
    path=out/(mode+'.json');log=out/(mode+'.log')
    if path.exists() or log.exists():raise RuntimeError('refusing overwrite')
    if path.resolve() in [p.resolve() for p in inputs] or Path(str(path)+'.bin').resolve() in [p.resolve() for p in inputs]:raise RuntimeError('output aliases input')
    cmd=[str(binary),*map(str,inputs),str(path)]
    if mode in ('memcheck','synccheck'):cmd=['/usr/local/cuda/bin/compute-sanitizer','--tool',mode,'--error-exitcode','9']+cmd
    (out/'progress.json').write_text(json.dumps({'state':'running','mode':mode,'completed':len(values)})+'\n')
    start=time.monotonic()
    with log.open('w') as f:subprocess.run(cmd,cwd=root,stdout=f,stderr=subprocess.STDOUT,check=True)
    value=json.loads(path.read_text())
    if not value['passed'] or not value['characteristic_zero'] or value['primitive_A_evaluated'] or value['image_lattice_computed'] or value['physical_socle_verified'] or value['irreducibility_proved']:raise RuntimeError('scope/gate')
    if mode in ('memcheck','synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():raise RuntimeError('sanitizer marker')
    values.append(value)
    if value!=values[0] or sha(Path(str(path)+'.bin'))!=sha(out/'normal.json.bin'):raise RuntimeError('replay drift')
    print(json.dumps({'mode':mode,'wall_seconds':time.monotonic()-start,'passed':True,'q_denominator':value['q_denominator'],'N_denominator':value['N_denominator'],'casimir_trace':value['casimir_trace']}),flush=True)
for rec in records:
    if sha(root/rec['path'])!=rec['sha256']:raise RuntimeError('input drift')
files=list(out.glob('*.json'))+list(out.glob('*.bin'))+list(out.glob('*.log'))
report={'schema':'constrained-construction-scalar14-qn-v1','passed':True,'inputs':records,'artifacts':[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(files) if p.name not in ('run.log','sealed_report.json','progress.json')],'binary_sha256':sha(binary),'boundary':'Exact q14/N14 compression, grading and sl2 identities only; no primitive sign or physical socle.'}
(out/'sealed_report.json').write_text(json.dumps(report,indent=2)+'\n')
(out/'progress.json').write_text(json.dumps({'state':'completed','modes':4})+'\n')
print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
