#!/usr/bin/env python3
"""Seal exact scalar operator compression with source and variance bindings."""
import hashlib,json,re,subprocess,time
from pathlib import Path
root=Path(__file__).resolve().parents[1]
out=root/'results/constrained_construction_weyl_theta22_overlap_v1';out.mkdir(exist_ok=True)
binary=out/'probe';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
spec=[('results/constrained_construction_scalar14_qn_v1/normal.json.bin','2aa92464b0542bd76145bee5ac6d9f2c9be35dbcd53ec6654d5b3bc60171d8b7'),('results/constrained_construction_fock256_join_v1/normal.json.bin','07f9205cd5c80c85d8e1955e968f0e14715d41a747cb523487857d81e3893780'),('results/constrained_construction_weyl_quartic_source_v1/normal.json.bin','54f8e5025a7defb1003bed790952a055ab272cbddc5172e8500185a2e209f6fa'),('results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin','330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b'),('results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin','9e93baf58e60ccd9b4e2be2eab2ca722a03c770dfabacb6619056ae901ce2044')]
inputs=[root/p for p,h in spec]
for p,h in spec:
    if sha(root/p)!=h:raise RuntimeError('input binding '+p)
priors=[root/p for p in ('results/constrained_construction_scalar14_qn_v1/sealed_report.json','results/constrained_construction_fock256_join_v1/sealed_report.json','results/constrained_construction_scalar14_image_generator_v1/sealed_report.json','results/constrained_construction_weyl_quartic_source_v1/sealed_report.json','results/constrained_construction_new_graviton_theta28_v1/sealed_report.json')]
if sha(root/'results/constrained_construction_scalar14_image_generator_v1/sealed_report.json','results/constrained_construction_weyl_quartic_source_v1/sealed_report.json','results/constrained_construction_new_graviton_theta28_v1/sealed_report.json')!='71db30337cadbae2b8eabab378de025dce2308b84f70cbd1dcbb67f8de22e658':raise RuntimeError('hardcoded preimage binding')
for p in priors:
    if not json.loads(p.read_text())['passed']:raise RuntimeError('prior gate')
seen=set()
def bind(p):
    if p in seen:return
    seen.add(p)
    for name in re.findall(r'^#include "([^"]+)"',p.read_text(),re.M):bind(p.parent/name)
bind(root/'cuda/constrained_construction_weyl_theta22_overlap_v1.cu')
seen.update(inputs+priors+[Path(__file__).resolve(),root/'docs/constrained-construction-weyl-theta22-scalar-overlap-frozen-gate-20260913.md',root/'docs/constrained-construction-scalar14-operator-coordinate-contract-20260913.md',root/'cuda/constrained_construction_scalar14_qn_v1.cu',root/'cuda/scalar_120_null_symbol_v3.cu',root/'cuda/primitive_degree16_scalar.cu',root/'docs/constrained-construction-scalar14-sl2-compression-audit-20260913.md'])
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
    if not value['passed'] or not value['characteristic_zero'] or value['raw_source_C_membership_proved'] or value['full_image_equals_physical_S'] or value['irreducibility_proved']:raise RuntimeError('scope/gate')
    if mode in ('memcheck','synccheck') and 'ERROR SUMMARY: 0 errors' not in log.read_text():raise RuntimeError('sanitizer marker')
    values.append(value)
    if value!=values[0] or sha(Path(str(path)+'.bin'))!=sha(out/'normal.json.bin'):raise RuntimeError('replay drift')
    print(json.dumps({'mode':mode,'wall_seconds':time.monotonic()-start,'passed':True,'nonzero_right_columns':value['nonzero_right_columns'],'norm':value['norm_numerator'],'ratio_real':value['physical_line_ratio_real_num'],'ratio_imag':value['physical_line_ratio_imag_num'],'ratio_den':value['physical_line_ratio_den']}),flush=True)
for rec in records:
    if sha(root/rec['path'])!=rec['sha256']:raise RuntimeError('input drift')
files=list(out.glob('*.json'))+list(out.glob('*.bin'))+list(out.glob('*.log'))
report={'schema':'constrained-construction-weyl-theta22-overlap-v1','passed':True,'inputs':records,'artifacts':[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(files) if p.name not in ('run.log','sealed_report.json','progress.json')],'binary_sha256':sha(binary),'boundary':'Complete scalar-unit retention projection for the explicit theta22 Weyl seed; no raw C membership or entire-image equality claim.'}
(out/'sealed_report.json').write_text(json.dumps(report,indent=2)+'\n')
(out/'progress.json').write_text(json.dumps({'state':'completed','modes':4})+'\n')
print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}),flush=True)
