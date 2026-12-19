#!/usr/bin/env python3
"""Seal the repaired actual-source global superspin selector theorem."""
import hashlib
import json
from pathlib import Path

root=Path(__file__).resolve().parents[1]
out=root/'results/constrained_construction_global_superspin_selector_v2'
out.mkdir(exist_ok=True)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def write_new(path,value):
    if path.exists():raise RuntimeError(f'refusing overwrite: {path}')
    tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(value,indent=2)+'\n');tmp.replace(path)

premises=[
 root/'docs/constrained-construction-global-superspin-selector-theorem-v2-20260913.md',
 root/'docs/constrained-construction-global-selector-actual-c-basechange-repair-20260913.md',
 root/'docs/constrained-construction-global-superspin-selector-independent-audit-20260913.md',
 root/'results/constrained_construction_global_superspin_convention_v1/sealed_report.json',
 root/'results/constrained_construction_global_superspin_selector_v1/sealed_report.json',
 root/'results/constrained_construction_generic_null_socle_v1/sealed_report.json',
 root/'results/constrained_construction_physical_socle_actual_c_v1/sealed_report.json',
 root/'results/constrained_construction_physical_source_defects_v1/sealed_report.json',
 root/'results/constrained_construction_physical_bundle_descent_v1/sealed_report.json',
 root/'results/constrained_construction_actual_c_real_descent_v1/sealed_report.json',
 root/'results/constrained_construction_fock256_join_v1/sealed_report.json',
 root/'results/constrained_construction_scalar14_image_generator_v1/sealed_report.json',
 root/'results/fock_little_group_scalar_spectrum_v2/validation_report.json',
 Path(__file__).resolve(),
]
expected={
 'docs/constrained-construction-global-superspin-selector-independent-audit-20260913.md':'e2c696a4c9c659edcfbc7a25f01966ba235933a66602b1d6be8deb400a8fab4a',
 'results/constrained_construction_global_superspin_convention_v1/sealed_report.json':'54364197459e3b6996e260c9b3b1f207564517e4c20e91005048cd377aef055d',
 'results/constrained_construction_global_superspin_selector_v1/sealed_report.json':'6733938f56ad156cd6620df8f10eee3395fd59b2460d1d34cf17c09b12db1f00',
 'results/constrained_construction_generic_null_socle_v1/sealed_report.json':'0d5ba98896e8dfa6d9e5a0574e3a2c1f1a25f1e4de5011ed6244561cb71555cf',
 'results/constrained_construction_physical_socle_actual_c_v1/sealed_report.json':'5423aabebccc62df63dd92151f292c7b836b562c7ea0c2526c11ca94e13e3a98',
 'results/constrained_construction_physical_bundle_descent_v1/sealed_report.json':'e98c72ab3f37593b4a920d717e309b035ec470f501c72c0f0981be5d67b13b5b',
 'results/constrained_construction_actual_c_real_descent_v1/sealed_report.json':'56e089446603fc77369957c9c45fc38ea36f10c59cf062df468f18ee52ef460e',
}
for p in premises:
    if not p.is_file():raise RuntimeError(f'missing premise: {p}')
    rel=str(p.relative_to(root))
    if rel in expected and sha(p)!=expected[rel]:raise RuntimeError(f'premise drift: {rel}')
    if p.suffix=='.json' and not json.loads(p.read_text()).get('passed',False):raise RuntimeError(f'failed premise: {rel}')
bindings=[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in sorted(premises)]
write_new(out/'input_bindings.json',bindings)
receipt={'schema':'constrained-construction-global-superspin-selector-v2','passed':True,'supersedes_v1_for_actual_source_equality':True,'v1_defect':'Invalid assumption that M_C/sM_C injects into M/sM.','repair':'Equality of the entire active-Morita Spin9 type-1 image lattices before specialization, so the specialization kernel has no selector-solution type.','whole_specialized_inclusion_proved_injective':False,'carrier':'both actual two-constraint ordinary scalar source image branches over the complex nonzero null cone','equations':['p^2=0','H(p)Q=0','Delta_abc=p_[a J_bc]+(1/48)(Gamma_abc C)_ij Q_i Q_j=0'],'joint_kernel_rank':256,'joint_kernel_content':'(44+84|128)','joint_kernel_equals_existing_physical_subbundle':True,'complex_nonzero_null_cone_global':True,'pointwise_Majorana_real':True,'origin_controlled':False,'raw_origin_kernel_saturated':False,'free_gauge_resolution_constructed':False,'off_shell_irreducibility_proved':False,'nonlinear_field_equations_derived':False,'bindings':bindings}
write_new(out/'analytic_receipt.json',receipt)
artifacts=[out/'input_bindings.json',out/'analytic_receipt.json']
seal={'schema':'constrained-construction-global-superspin-selector-seal-v2','passed':True,'inputs':bindings,'artifacts':[{'path':str(p.relative_to(root)),'sha256':sha(p)} for p in artifacts],'boundary':'Repaired exact global polynomial joint-kernel selector on both actual constrained-image branches over the complex nonzero null cone. Whole-fiber injectivity, origin saturation/base change, off-shell splitting, and nonlinear dynamics remain unproved.'}
write_new(out/'sealed_report.json',seal);print(json.dumps({'sealed':True,'sha256':sha(out/'sealed_report.json')}))
