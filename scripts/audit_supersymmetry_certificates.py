#!/usr/bin/env python3
"""Verify retrieved exact replay artifacts and their source provenance."""
import argparse
import hashlib
import json
from pathlib import Path


_HASH_CACHE = {}


def sha(path):
    # Replayed coefficient files can be verified hardlinks to the same inode.
    # Cache only within this process, and reject mutation during the read.
    st = path.stat()
    key = (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns)
    if key not in _HASH_CACHE:
        with path.open('rb') as stream:
            digest = hashlib.file_digest(stream, 'sha256').hexdigest()
        after = path.stat()
        if key != (after.st_dev, after.st_ino, after.st_size,
                   after.st_mtime_ns, after.st_ctime_ns):
            raise ValueError(f'Artifact changed while hashing: {path}')
        _HASH_CACHE[key] = digest
    return _HASH_CACHE[key]


def run(root, include_constrained_source=False, include_polynomial_seed=False, include_curvature_chain=False,
        include_gravitino_lift=False, include_graviton_lift=False, include_saturation=False, include_gauge_dual=False, include_gauge_benchmark=False, include_theta29=False, include_theta28=False, include_dressed_theta28=False, include_weyl_theta28=False, include_theta27=False, include_dressed_theta27=False, include_theta26=False, include_two_derivative_theta26=False, include_weyl_theta26=False, include_theta25=False, include_two_derivative_theta24=False, include_theta24_inventory=False, include_theta24_obstruction=False, include_two_derivative_weyl_theta24=False, include_theta23=False, include_theta22_weyl=False, include_theta22=False, include_theta21=False, include_theta20_weyl=False, include_theta20=False, include_theta19=False, include_theta18_weyl=False, include_theta18=False, include_theta17=False, include_theta16_weyl=False, include_theta16=False, include_theta15=False, include_theta14_zero_weyl=False, include_theta14=False, include_two_derivative_assembly=False, include_fourform_presentation=False, include_physical_generation=False, include_cartan_gauge=False, include_parameter_susy=False, include_module_regularity=False, include_fourform_resolution=False, include_fermion_resolution=False, include_weyl_resolution=False, include_fourform_seed=False, include_susy_arity=False, include_fw_chain=False, include_gf_chain=False, include_fg_chain=False, include_fermion_quadratic=False, include_wf_chain=False, include_gw_closure=False, include_gg_homotopy=False, include_ff_homotopy=False, include_weyl_constant=False, include_ww_homotopy=False, include_wg_homotopy=False, include_charge_orbits=False, include_fg_cubic=False, include_quartic_orbits=False, include_higher_action=False):
    root = root.resolve()
    suites = {
        'h_spinor_1760_physical_join_v1': 'physical_join',
        'fourd_chiral_splitting_benchmark_v1': 'benchmark',
        'fourd_supergravity_gauge_benchmark_v1': 'benchmark',
        'supersymmetry_volume_projector_v1': 'volume_projector',
        'massless_cl16_positive_control_v1': 'massless_cl16',
        'physical_null_graviton_arrow_v1': 'physical_null_arrow',
        'physical_null_susy_closure_v1': 'physical_null_susy',
        'null_offshell_closure_defect_v1': 'null_offshell',
        'spinor_1760_bosonic_channels_v1': 'bosonic_channels',
        'auxiliary_hook_image_probe_v1': 'auxiliary_hook_probe',
        'euler_factor_26_v1': 'euler_factor',
        'euler_factor_null_replay_v1': 'null_factor',
        'euler_factor_canonical14_v1': 'canonical14',
        'vector_spinor_covariant_algebra_v1': 'vsalg',
        'timelike_common_parent_obstruction_v1': 'parent_obstruction',
    }
    constrained = {
        'chiral_parent_boundary_control_v1': 'chiral_control',
        'physical_spin9_covariance_v1': 'spin9_covariance',
        'scalar_null_subquotient_v1': 'scalar_null',
    }
    if include_constrained_source:
        suites.update(constrained)
    if include_polynomial_seed:
        suites['scalar_null_covariant_seed_v1'] = 'covariant_seed'
    if include_curvature_chain:
        suites['physical_curvature_chain_map_v1'] = 'curvature_chain'
    if include_gravitino_lift:
        suites['scalar_gravitino_polynomial_lift_v1'] = 'gravitino_lift'
    if include_graviton_lift:
        suites['scalar_graviton_polynomial_lift_v1'] = 'graviton_lift'
    if include_saturation:
        suites['scalar_source_saturation_homotopy_v1'] = 'saturation_homotopy'
    if include_gauge_dual:
        suites['scalar_source_gauge_dual_v1'] = 'gauge_dual'
    if include_gauge_benchmark:
        suites['scalar_gauge_section_benchmark_v1'] = 'gauge_benchmark'
    if include_theta29:
        suites['scalar_theta29_curvature_extension_v1'] = 'theta29_extension'
    if include_theta28:
        suites['scalar_theta28_character_inventory_v1'] = 'character_inventory'
        suites['scalar_theta28_ambient_obstruction_v1'] = 'theta28_obstruction'
    if include_dressed_theta28:
        suites['scalar_theta28_dressed_inventory_v1'] = 'dressed_inventory'
        suites['scalar_theta28_dressed_fourform_v1'] = 'dressed_fourform'
    if include_weyl_theta28:
        suites['scalar_theta28_weyl_extension_v1'] = 'weyl_extension'
    if include_theta27:
        suites['scalar_theta27_character_inventory_v1'] = 'character_inventory'
        suites['scalar_theta27_ambient_obstruction_v1'] = 'ambient_obstruction'
    if include_dressed_theta27:
        suites['scalar_theta27_dressed_fermion_v1'] = 'dressed_fermion'
    if include_theta26:
        suites['scalar_theta26_character_inventory_v1'] = 'character_inventory'
        suites['scalar_theta26_dressed_obstruction_v1'] = 'dressed_obstruction'
    if include_two_derivative_theta26:
        suites['scalar_theta26_two_derivative_fourform_v1'] = 'two_derivative_fourform'
    if include_weyl_theta26:
        suites['scalar_theta26_dressed_weyl_v1'] = 'dressed_weyl'
    if include_theta25:
        suites['scalar_theta25_two_derivative_fermion_v1'] = 'two_derivative_fermion'
    if include_two_derivative_theta24:
        suites['scalar_theta24_two_derivative_fourform_v1'] = 'two_derivative_fourform'
    if include_theta24_inventory:
        suites['scalar_theta24_character_inventory_v1'] = 'character_inventory'
    if include_theta24_obstruction:
        suites['scalar_theta24_dressed_obstruction_v1'] = 'dressed_obstruction'
    if include_two_derivative_weyl_theta24:
        suites['scalar_theta24_two_derivative_weyl_v1'] = 'two_derivative_weyl'
    if include_theta23:
        suites['scalar_theta23_two_derivative_fermion_v1'] = 'two_derivative_fermion'
    if include_theta22_weyl:
        suites['scalar_theta22_weyl_v1'] = 'curvature'
    if include_theta22:
        suites['scalar_theta22_fourform_v1'] = 'curvature'
    if include_theta21:
        suites['scalar_theta21_two_derivative_fermion_v1'] = 'two_derivative_fermion'
    if include_theta20_weyl:
        suites['scalar_theta20_weyl_v1'] = 'curvature'
    if include_theta20:
        suites['scalar_theta20_fourform_v1'] = 'curvature'
    if include_theta19:
        suites['scalar_theta19_two_derivative_fermion_v1'] = 'two_derivative_fermion'
    if include_theta18_weyl:
        suites['scalar_theta18_weyl_v1'] = 'curvature'
    if include_theta18:
        suites['scalar_theta18_fourform_v1'] = 'curvature'
    if include_theta17:
        suites['scalar_theta17_two_derivative_fermion_v1'] = 'two_derivative_fermion'
    if include_theta16_weyl:
        suites['scalar_theta16_weyl_v1'] = 'curvature'
    if include_theta16:
        suites['scalar_theta16_fourform_v1'] = 'curvature'
    if include_theta15:
        suites['scalar_theta15_two_derivative_fermion_v1'] = 'two_derivative_fermion'
    if include_theta14_zero_weyl:
        suites['scalar_theta14_zero_weyl_v1'] = 'zero_weyl'
    if include_theta14:
        suites['scalar_theta14_fourform_v1'] = 'curvature'
    if include_two_derivative_assembly:
        suites['scalar_two_derivative_assembly_v1'] = 'assembly'
    if include_fourform_presentation:
        suites['fourform_polynomial_generator_join_v1'] = 'generator_join'
    if include_physical_generation:
        suites['physical_polynomial_section_generators_v1'] = 'section_generators'
    if include_cartan_gauge:
        suites['physical_cartan_gauge_relations_v1'] = 'cartan_relations'
    if include_parameter_susy:
        suites['physical_parameter_susy_lifts_v1'] = 'parameter_susy'
    if include_module_regularity:
        suites['physical_module_regularity_v1'] = 'regularity'
    if include_fourform_resolution:
        suites['fourform_higher_gauge_resolution_v1'] = 'higher_gauge'
    if include_fermion_resolution:
        suites['fermion_finite_gauge_resolution_v1'] = 'finite_fermion'
    if include_weyl_resolution:
        suites['weyl_finite_gauge_resolution_v1'] = 'finite_weyl'
    if include_fourform_seed:
        suites['fourform_finite_seed_homotopy_v1'] = 'finite_seed'
    if include_susy_arity:
        suites['physical_susy_arity_bound_v1'] = 'arity_bound'
    if include_fw_chain:
        suites['fermion_weyl_susy_chain_v1'] = 'fw_chain'
    if include_gf_chain:
        suites['fourform_fermion_susy_chain_v1'] = 'gf_chain'
    if include_fg_chain:
        suites['fermion_fourform_susy_chain_v1'] = 'fg_chain'
    if include_fermion_quadratic:
        suites['fermion_quadratic_lifting_inverse_v1'] = 'quadratic_inverse'
    if include_wf_chain:
        suites['weyl_fermion_susy_chain_v1'] = 'wf_chain'
    if include_gw_closure:
        suites['fourform_weyl_strict_closure_v1'] = 'gw_closure'
    if include_gg_homotopy:
        suites['fourform_quadratic_closure_homotopy_v1'] = 'gg_homotopy'
    if include_ff_homotopy:
        suites['fermion_quadratic_closure_homotopy_v1'] = 'ff_homotopy'
    if include_weyl_constant:
        suites['weyl_constant_lifting_inverse_v1'] = 'weyl_inverse'
    if include_ww_homotopy:
        suites['weyl_quadratic_closure_homotopy_v1'] = 'ww_chain'
    if include_wg_homotopy:
        suites['weyl_fourform_quadratic_homotopy_v1'] = 'wg_chain'
    if include_charge_orbits:
        suites['higher_charge_orbits_v1'] = 'charge_orbits'
    if include_fg_cubic:
        suites['fermion_fourform_cubic_homotopy_v1'] = 'fg_cubic'
    if include_quartic_orbits:
        suites['quartic_charge_orbits_v1'] = 'quartic_orbits'
    if include_higher_action:
        suites['complete_higher_susy_action_v1'] = 'higher_action'
    index = []
    for name, binary in suites.items():
        out = root / 'results' / name
        report = json.loads((out / 'report.json').read_text())
        if not report['passed']:
            raise ValueError(f'{name}: failed run')
        checked = []
        for key in ('sources', 'historical_sources', 'artifacts'):
            for record in report.get(key, []):
                if sha(root / record['path']) != record['sha256']:
                    raise ValueError(f'Hash mismatch: {record["path"]}')
                checked.append(record)
        if sha(out / binary) != report['binary_sha256']:
            raise ValueError(f'{name}: binary drift')
        if 'runner_sha256' in report:
            if sha(root / report.get('runner_path', 'scripts/run_supersymmetry_projector_benchmarks.py')) != report['runner_sha256']:
                raise ValueError(f'{name}: runner drift')
        if 'physical_join_report_sha256' in report:
            join = root / 'results/h_spinor_1760_physical_join_v1/report.json'
            if sha(join) != report['physical_join_report_sha256']:
                raise ValueError(f'{name}: join provenance drift')
        if report.get('physical_basis_sha256'):
            basis = root / 'results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin'
            if sha(basis) != report['physical_basis_sha256']:
                raise ValueError(f'{name}: physical basis drift')
        device = json.loads((out / 'device_report.json').read_text())
        if not device['passed'] or device != json.loads((out / 'replay_report.json').read_text()):
            raise ValueError(f'{name}: replay mismatch')
        if name in ('scalar_theta25_two_derivative_fermion_v1', 'scalar_theta24_two_derivative_fourform_v1', 'scalar_theta24_dressed_obstruction_v1', 'scalar_theta24_two_derivative_weyl_v1', 'scalar_theta23_two_derivative_fermion_v1', 'scalar_theta22_weyl_v1', 'scalar_theta22_fourform_v1', 'scalar_theta21_two_derivative_fermion_v1', 'scalar_theta20_weyl_v1', 'scalar_theta20_fourform_v1', 'scalar_theta19_two_derivative_fermion_v1', 'scalar_theta18_weyl_v1', 'scalar_theta18_fourform_v1', 'scalar_theta17_two_derivative_fermion_v1', 'scalar_theta16_weyl_v1', 'scalar_theta16_fourform_v1', 'scalar_theta15_two_derivative_fermion_v1', 'scalar_theta14_zero_weyl_v1', 'scalar_theta14_fourform_v1', 'scalar_two_derivative_assembly_v1', 'fourform_polynomial_generator_join_v1', 'physical_polynomial_section_generators_v1', 'physical_cartan_gauge_relations_v1', 'physical_parameter_susy_lifts_v1', 'physical_module_regularity_v1', 'fourform_higher_gauge_resolution_v1', 'fermion_finite_gauge_resolution_v1', 'weyl_finite_gauge_resolution_v1', 'fourform_finite_seed_homotopy_v1', 'physical_susy_arity_bound_v1', 'fermion_weyl_susy_chain_v1', 'fourform_fermion_susy_chain_v1', 'fermion_fourform_susy_chain_v1', 'fourform_weyl_strict_closure_v1', 'higher_charge_orbits_v1', 'quartic_charge_orbits_v1'):
            if device.get('shared_memory_kernels') != 0 or not (out / 'synccheck.log').exists():
                raise ValueError(f'{name}: zero-shared-memory synchronization validation missing')
        if name in ('fermion_quadratic_lifting_inverse_v1', 'weyl_fermion_susy_chain_v1', 'fourform_quadratic_closure_homotopy_v1', 'fermion_quadratic_closure_homotopy_v1', 'weyl_quadratic_closure_homotopy_v1', 'weyl_fourform_quadratic_homotopy_v1', 'fermion_fourform_cubic_homotopy_v1'):
            if device.get('custom_shared_memory_kernels') != 0 or not (out / 'synccheck.log').exists():
                raise ValueError(f'{name}: custom-kernel/library synchronization receipt missing')
        if name == 'complete_higher_susy_action_v1':
            required = ('full_size_memcheck_and_synccheck', 'full_A3_exported', 'full_A4_exported',
                        'full_higher_susy_action_exported', 'constant_residuals_algebraically_deduced')
            for value in (report, device):
                if not all(value.get(key) for key in required):
                    raise ValueError('Incomplete higher-action receipt')
                if value.get('full_11D_off_shell_irreducibility_proven') is not False or value.get('quintic_sextic_arrays_materialized') is not False:
                    raise ValueError('Incorrect higher-action theorem scope')
            if not (out / 'synccheck.log').exists():
                raise ValueError('Missing higher-action synchronization receipts')
            for mode in ('memcheck', 'synccheck', 'replay'):
                if sha(out / f'{mode}_report.json.bin') != sha(out / 'device_report.json.bin'):
                    raise ValueError('Higher-action content-index mismatch')
            contents = device['content_index']
            if len(contents) != 19 or [r.get('level') for r in contents if r['family'] == 'cubic_WF'] != list(range(9)) or [r.get('level') for r in contents if r['family'] == 'quartic_WG'] != list(range(6)):
                raise ValueError('Incomplete higher-action payload inventory')
            for family in ('weights', 'deduction', 'raw_spinor', 'cubic_level1_join'):
                if sum(r['family'] == family for r in contents) != 1:
                    raise ValueError('Missing auxiliary closure receipt')
            available = {r['sha256']: root / r['path'] for r in report['artifacts']}
            for entry in contents:
                path = available.get(entry['sha256'])
                if path is None or path.stat().st_size != entry['bytes']:
                    raise ValueError('Content index is not backed by coefficient artifacts')
        sanitizer = []
        for check, success in (
            ('memcheck', 'ERROR SUMMARY: 0 errors'),
            ('synccheck', 'ERROR SUMMARY: 0 errors'),
            ('racecheck', 'RACECHECK SUMMARY: 0 hazards displayed (0 errors, 0 warnings)'),
            ('solver_racecheck', 'RACECHECK SUMMARY: 0 hazards displayed (0 errors, 0 warnings)'),
        ):
            log = out / f'{check}.log'
            if check != 'memcheck' and not log.exists():
                if check == 'solver_racecheck' and report.get('racecheck_scope') and not (out / 'racecheck.log').exists():
                    raise ValueError(f'{name}: declared racecheck receipt missing')
                continue
            if success not in log.read_text():
                raise ValueError(f'{name}: {check} not successful')
            receipt = out / f'{check}_report.json'
            checked_report = json.loads(receipt.read_text())
            smoke = check == 'racecheck' and checked_report.get('racecheck_smoke') is True
            if smoke:
                ignored = {'racecheck_smoke', 'unordered_charge_pairs', 'closure_entries_per_parity', 'wrong_flux_sign_residuals'}
                if {k: v for k, v in checked_report.items() if k not in ignored} != {k: v for k, v in device.items() if k not in ignored}:
                    raise ValueError(f'{name}: race smoke report mismatch')
                if checked_report['unordered_charge_pairs'] != 3 or not all(checked_report['wrong_flux_sign_residuals']):
                    raise ValueError(f'{name}: incomplete race smoke')
            elif checked_report != device:
                raise ValueError(f'{name}: {check} report mismatch')
            scope = 'full replay'
            if smoke:
                scope = 'three representative charge pairs, all matrix tiles'
            elif check == 'solver_racecheck':
                scope = report.get('racecheck_scope')
                if not scope:
                    raise ValueError(f'{name}: scoped racecheck lacks scope declaration')
            elif check == 'racecheck':
                scope = report.get('racecheck_scope', scope)
            sanitizer.append({'tool': check, 'log_sha256': sha(log), 'report_sha256': sha(receipt),
                              'scope': scope})
        audit = {
            'schema': 'supersymmetry-certificate-retrieval-audit-v1',
            'passed': True, 'report_sha256': sha(out / 'report.json'),
            'binary_sha256': report['binary_sha256'], 'verified_artifacts': checked,
            'sanitizer': sanitizer,
            'boundary': 'Integrity and exact-replay audit. Mathematical scope remains the scope of each receipt and its accompanying proof.',
        }
        (out / 'retrieval_audit.json').write_text(json.dumps(audit, indent=2) + '\n')
        index.append({'suite': name, 'passed': True, 'report_sha256': audit['report_sha256'],
                      'audit_sha256': sha(out / 'retrieval_audit.json')})
    result = {
        'schema': 'supersymmetry-certificate-index-v1', 'passed': True, 'suites': index,
        'constrained_source_suites_included': include_constrained_source,
        'polynomial_seed_suite_included': include_polynomial_seed,
        'curvature_chain_suite_included': include_curvature_chain,
        'gravitino_lift_suite_included': include_gravitino_lift,
        'graviton_lift_suite_included': include_graviton_lift,
        'saturation_suite_included': include_saturation,
        'gauge_dual_suite_included': include_gauge_dual,
        'gauge_benchmark_suite_included': include_gauge_benchmark,
        'theta29_suite_included': include_theta29,
        'theta28_suites_included': include_theta28,
        'dressed_theta28_suites_included': include_dressed_theta28,
        'weyl_theta28_suite_included': include_weyl_theta28,
        'theta27_suites_included': include_theta27,
        'dressed_theta27_suite_included': include_dressed_theta27,
        'theta26_suites_included': include_theta26,
        'two_derivative_theta26_suite_included': include_two_derivative_theta26,
        'weyl_theta26_suite_included': include_weyl_theta26,
        'theta25_suite_included': include_theta25,
        'two_derivative_theta24_suite_included': include_two_derivative_theta24,
        'theta24_inventory_suite_included': include_theta24_inventory,
        'theta24_obstruction_suite_included': include_theta24_obstruction,
        'two_derivative_weyl_theta24_suite_included': include_two_derivative_weyl_theta24,
        'theta23_suite_included': include_theta23,
        'theta22_weyl_suite_included': include_theta22_weyl,
        'theta22_suites_included': include_theta22,
        'theta21_suite_included': include_theta21,
        'theta20_weyl_suite_included': include_theta20_weyl,
        'theta20_suites_included': include_theta20,
        'theta19_suite_included': include_theta19,
        'theta18_weyl_suite_included': include_theta18_weyl,
        'theta18_suites_included': include_theta18,
        'theta17_suite_included': include_theta17,
        'theta16_weyl_suite_included': include_theta16_weyl,
        'theta16_suites_included': include_theta16,
        'theta15_suite_included': include_theta15,
        'theta14_zero_weyl_suite_included': include_theta14_zero_weyl,
        'theta14_suites_included': include_theta14,
        'two_derivative_assembly_suite_included': include_two_derivative_assembly,
        'fourform_polynomial_presentation_suite_included': include_fourform_presentation,
        'physical_polynomial_generation_suite_included': include_physical_generation,
        'physical_cartan_gauge_suite_included': include_cartan_gauge,
        'physical_parameter_susy_suite_included': include_parameter_susy,
        'physical_module_regularity_suite_included': include_module_regularity,
        'fourform_higher_resolution_suite_included': include_fourform_resolution,
        'fermion_finite_resolution_suite_included': include_fermion_resolution,
        'weyl_finite_resolution_suite_included': include_weyl_resolution,
        'fourform_finite_seed_suite_included': include_fourform_seed,
        'physical_susy_arity_suite_included': include_susy_arity,
        'fermion_weyl_chain_suite_included': include_fw_chain,
        'fourform_fermion_chain_suite_included': include_gf_chain,
        'fermion_fourform_chain_suite_included': include_fg_chain,
        'fermion_quadratic_lifting_suite_included': include_fermion_quadratic,
        'weyl_fermion_chain_suite_included': include_wf_chain,
        'fourform_weyl_closure_suite_included': include_gw_closure,
        'fourform_quadratic_homotopy_suite_included': include_gg_homotopy,
        'arity_two_closure_on_fourform_inputs_complete': include_gg_homotopy,
        'fermion_quadratic_homotopy_suite_included': include_ff_homotopy,
        'arity_two_closure_on_fermion_inputs_complete': include_ff_homotopy,
        'weyl_constant_lifting_suite_included': include_weyl_constant,
        'weyl_quadratic_homotopy_suite_included': include_ww_homotopy,
        'all_diagonal_quadratic_blocks_exported': include_ww_homotopy,
        'weyl_fourform_quadratic_homotopy_suite_included': include_wg_homotopy,
        'full_A2_exported': include_wg_homotopy,
        'cubic_charge_orbits_suite_included': include_charge_orbits,
        'fermion_fourform_cubic_suite_included': include_fg_cubic,
        'quartic_charge_orbits_suite_included': include_quartic_orbits,
        'complete_higher_susy_action_suite_included': include_higher_action,
        'full_A3_exported': include_higher_action,
        'full_A4_exported': include_higher_action,
        'full_higher_susy_action_exported': include_higher_action,
        'full_A1_chain_map_exported': include_wf_chain,
        'origin_image_defect_vanishes': include_physical_generation,
        'minimal_derivative_dressing_degree_fixed_contract': 2 if include_two_derivative_assembly else None,
        'not_audited_in_this_index': (
            ([] if include_constrained_source else list(constrained))
            + ([] if include_polynomial_seed else ['scalar_null_covariant_seed_v1'])
            + ([] if include_curvature_chain else ['physical_curvature_chain_map_v1'])
            + ([] if include_gravitino_lift else ['scalar_gravitino_polynomial_lift_v1'])
            + ([] if include_graviton_lift else ['scalar_graviton_polynomial_lift_v1'])
            + ([] if include_saturation else ['scalar_source_saturation_homotopy_v1'])
            + ([] if include_gauge_dual else ['scalar_source_gauge_dual_v1'])
            + ([] if include_gauge_benchmark else ['scalar_gauge_section_benchmark_v1'])
            + ([] if include_theta29 else ['scalar_theta29_curvature_extension_v1'])
            + ([] if include_theta28 else ['scalar_theta28_character_inventory_v1', 'scalar_theta28_ambient_obstruction_v1'])
            + ([] if include_dressed_theta28 else ['scalar_theta28_dressed_inventory_v1', 'scalar_theta28_dressed_fourform_v1'])
            + ([] if include_weyl_theta28 else ['scalar_theta28_weyl_extension_v1'])
            + ([] if include_theta27 else ['scalar_theta27_character_inventory_v1', 'scalar_theta27_ambient_obstruction_v1'])
            + ([] if include_dressed_theta27 else ['scalar_theta27_dressed_fermion_v1'])
            + ([] if include_theta26 else ['scalar_theta26_character_inventory_v1', 'scalar_theta26_dressed_obstruction_v1'])
            + ([] if include_two_derivative_theta26 else ['scalar_theta26_two_derivative_fourform_v1'])
            + ([] if include_weyl_theta26 else ['scalar_theta26_dressed_weyl_v1'])
            + ([] if include_theta25 else ['scalar_theta25_two_derivative_fermion_v1'])
            + ([] if include_two_derivative_theta24 else ['scalar_theta24_two_derivative_fourform_v1'])
            + ([] if include_theta24_inventory else ['scalar_theta24_character_inventory_v1'])
            + ([] if include_theta24_obstruction else ['scalar_theta24_dressed_obstruction_v1'])
            + ([] if include_two_derivative_weyl_theta24 else ['scalar_theta24_two_derivative_weyl_v1'])
            + ([] if include_theta23 else ['scalar_theta23_two_derivative_fermion_v1'])
            + ([] if include_theta22_weyl else ['scalar_theta22_weyl_v1'])
            + ([] if include_theta22 else ['scalar_theta22_fourform_v1'])
            + ([] if include_theta21 else ['scalar_theta21_two_derivative_fermion_v1'])
            + ([] if include_theta20_weyl else ['scalar_theta20_weyl_v1'])
            + ([] if include_theta20 else ['scalar_theta20_fourform_v1'])
            + ([] if include_theta19 else ['scalar_theta19_two_derivative_fermion_v1'])
            + ([] if include_theta18_weyl else ['scalar_theta18_weyl_v1'])
            + ([] if include_theta18 else ['scalar_theta18_fourform_v1'])
            + ([] if include_theta17 else ['scalar_theta17_two_derivative_fermion_v1'])
            + ([] if include_theta16_weyl else ['scalar_theta16_weyl_v1'])
            + ([] if include_theta16 else ['scalar_theta16_fourform_v1'])
            + ([] if include_theta15 else ['scalar_theta15_two_derivative_fermion_v1'])
            + ([] if include_theta14_zero_weyl else ['scalar_theta14_zero_weyl_v1'])
            + ([] if include_theta14 else ['scalar_theta14_fourform_v1'])
            + ([] if include_two_derivative_assembly else ['scalar_two_derivative_assembly_v1'])
            + ([] if include_fourform_presentation else ['fourform_polynomial_generator_join_v1'])
            + ([] if include_physical_generation else ['physical_polynomial_section_generators_v1'])
            + ([] if include_cartan_gauge else ['physical_cartan_gauge_relations_v1'])
            + ([] if include_parameter_susy else ['physical_parameter_susy_lifts_v1'])
            + ([] if include_module_regularity else ['physical_module_regularity_v1'])
            + ([] if include_fourform_resolution else ['fourform_higher_gauge_resolution_v1'])
            + ([] if include_fermion_resolution else ['fermion_finite_gauge_resolution_v1'])
            + ([] if include_weyl_resolution else ['weyl_finite_gauge_resolution_v1'])
            + ([] if include_fourform_seed else ['fourform_finite_seed_homotopy_v1'])
            + ([] if include_susy_arity else ['physical_susy_arity_bound_v1'])
            + ([] if include_fw_chain else ['fermion_weyl_susy_chain_v1'])
            + ([] if include_gf_chain else ['fourform_fermion_susy_chain_v1'])
            + ([] if include_fg_chain else ['fermion_fourform_susy_chain_v1'])
            + ([] if include_fermion_quadratic else ['fermion_quadratic_lifting_inverse_v1'])
            + ([] if include_wf_chain else ['weyl_fermion_susy_chain_v1'])
            + ([] if include_gw_closure else ['fourform_weyl_strict_closure_v1'])
            + ([] if include_gg_homotopy else ['fourform_quadratic_closure_homotopy_v1'])
            + ([] if include_ff_homotopy else ['fermion_quadratic_closure_homotopy_v1'])
            + ([] if include_weyl_constant else ['weyl_constant_lifting_inverse_v1'])
            + ([] if include_ww_homotopy else ['weyl_quadratic_closure_homotopy_v1'])
            + ([] if include_wg_homotopy else ['weyl_fourform_quadratic_homotopy_v1'])
            + ([] if include_charge_orbits else ['higher_charge_orbits_v1'])
            + ([] if include_fg_cubic else ['fermion_fourform_cubic_homotopy_v1'])
            + ([] if include_quartic_orbits else ['quartic_charge_orbits_v1'])
            + ([] if include_higher_action else ['complete_higher_susy_action_v1'])
        ),
        'proofs': [{'path': p, 'sha256': sha(root / p)} for p in (
            'docs/adynkra-11d-1760-target-extension-20260911.md',
            'docs/adynkra-11d-local-versus-rational-splitting-20260911.md',
            'docs/adynkra-11d-massless-positive-control-20260911.md',
            'docs/adynkra-11d-null-physical-graviton-arrow-20260911.md',
            'docs/adynkra-11d-physical-closure-and-auxiliary-defect-20260911.md',
            'docs/adynkra-11d-1760-bosonic-channel-maps-20260911.md',
            'docs/adynkra-11d-gamma-trace-auxiliary-obstruction-20260911.md',
            'docs/adynkra-11d-euler-factor-identity-20260911.md',
            'docs/adynkra-11d-canonical-euler-factor-worknote-20260911.md',
            'docs/adynkra-11d-vector-spinor-finite-algebra-20260911.md',
            'docs/adynkra-11d-generic-parent-obstruction-worknote-20260911.md',
            *(['docs/adynkra-11d-scalar-null-comparison-proof-20260912.md'] if include_constrained_source else []),
            *(['docs/adynkra-11d-polynomial-null-seed-contract-20260912.md'] if include_polynomial_seed else []),
            *(['docs/adynkra-11d-polynomial-curvature-chain-map-20260912.md'] if include_curvature_chain else []),
            *(['docs/adynkra-11d-polynomial-gravitino-descendant-20260912.md'] if include_gravitino_lift else []),
            *(['docs/adynkra-11d-polynomial-graviton-descendant-20260912.md'] if include_graviton_lift else []),
            *(['docs/adynkra-11d-scalar-source-saturation-bound-20260912.md',
               'docs/adynkra-11d-scalar-curvature-descent-proof-20260912.md'] if include_saturation else []),
            *(['docs/adynkra-11d-scalar-gauge-saturation-presentation-20260912.md',
               'docs/adynkra-11d-quadric-saturation-refinement-20260912.md'] if include_gauge_dual else []),
            *(['docs/scalar-gauge-section-benchmark-20260912.md'] if include_gauge_benchmark else []),
            *(['docs/adynkra-11d-theta29-curvature-extension-20260912.md'] if include_theta29 else []),
            *(['docs/adynkra-11d-theta28-ambient-obstruction-20260912.md',
               'docs/adynkra-11d-physical-quotient-global-scope-20260912.md'] if include_theta28 else []),
            *(['docs/adynkra-11d-theta28-dressed-fourform-20260912.md',
               'docs/adynkra-11d-covariant-derivative-dressing-contract-20260912.md'] if include_dressed_theta28 else []),
            *(['docs/adynkra-11d-theta28-weyl-extension-20260912.md'] if include_weyl_theta28 else []),
            *(['docs/adynkra-11d-theta27-ambient-obstruction-20260912.md'] if include_theta27 else []),
            *(['docs/adynkra-11d-theta27-dressed-fermion-20260912.md'] if include_dressed_theta27 else []),
            *(['docs/adynkra-11d-theta26-dressed-obstruction-20260912.md'] if include_theta26 else []),
            *(['docs/adynkra-11d-theta26-two-derivative-fourform-20260912.md'] if include_two_derivative_theta26 else []),
            *(['docs/adynkra-11d-theta26-dressed-weyl-20260912.md'] if include_weyl_theta26 else []),
            *(['docs/adynkra-11d-theta25-two-derivative-fermion-20260912.md'] if include_theta25 else []),
            *(['docs/adynkra-11d-theta24-two-derivative-fourform-20260912.md'] if include_two_derivative_theta24 else []),
            *(['docs/adynkra-11d-theta24-character-inventory-20260912.md'] if include_theta24_inventory else []),
            *(['docs/adynkra-11d-theta24-dressed-obstruction-20260912.md'] if include_theta24_obstruction else []),
            *(['docs/adynkra-11d-theta24-two-derivative-weyl-20260912.md',
               'docs/adynkra-11d-null-boost-support-reduction-20260912.md'] if include_two_derivative_weyl_theta24 else []),
            *(['docs/adynkra-11d-theta23-two-derivative-fermion-20260912.md'] if include_theta23 else []),
            *(['docs/adynkra-11d-theta22-weyl-20260912.md'] if include_theta22_weyl else []),
            *(['docs/adynkra-11d-theta22-fourform-20260912.md'] if include_theta22 else []),
            *(['docs/adynkra-11d-theta21-two-derivative-fermion-20260912.md'] if include_theta21 else []),
            *(['docs/adynkra-11d-theta20-weyl-20260912.md'] if include_theta20_weyl else []),
            *(['docs/adynkra-11d-theta20-fourform-20260912.md'] if include_theta20 else []),
            *(['docs/adynkra-11d-theta19-two-derivative-fermion-20260912.md'] if include_theta19 else []),
            *(['docs/adynkra-11d-theta18-weyl-20260912.md'] if include_theta18_weyl else []),
            *(['docs/adynkra-11d-theta18-fourform-20260912.md'] if include_theta18 else []),
            *(['docs/adynkra-11d-theta17-two-derivative-fermion-20260912.md'] if include_theta17 else []),
            *(['docs/adynkra-11d-theta16-weyl-20260912.md'] if include_theta16_weyl else []),
            *(['docs/adynkra-11d-theta16-fourform-20260912.md'] if include_theta16 else []),
            *(['docs/adynkra-11d-theta15-two-derivative-fermion-20260912.md'] if include_theta15 else []),
            *(['docs/adynkra-11d-theta14-zero-weyl-20260912.md'] if include_theta14_zero_weyl else []),
            *(['docs/adynkra-11d-theta14-fourform-20260912.md'] if include_theta14 else []),
            *(['docs/adynkra-11d-all-level-two-derivative-comparison-20260912.md'] if include_two_derivative_assembly else []),
            *(['docs/adynkra-11d-fourform-polynomial-presentation-20260912.md'] if include_fourform_presentation else []),
            *(['docs/adynkra-11d-physical-polynomial-generation-20260912.md'] if include_physical_generation else []),
            *(['docs/adynkra-11d-physical-cartan-gauge-presentation-20260912.md'] if include_cartan_gauge else []),
            *(['docs/adynkra-11d-physical-parameter-supersymmetry-20260912.md'] if include_parameter_susy else []),
            *(['docs/adynkra-11d-physical-module-regularity-20260912.md'] if include_module_regularity else []),
            *(['docs/adynkra-11d-fourform-higher-gauge-resolution-20260912.md'] if include_fourform_resolution else []),
            *(['docs/adynkra-11d-fermion-finite-gauge-resolution-20260912.md'] if include_fermion_resolution else []),
            *(['docs/adynkra-11d-weyl-finite-gauge-resolution-20260912.md'] if include_weyl_resolution else []),
            *(['docs/adynkra-11d-fourform-finite-seed-homotopy-20260912.md'] if include_fourform_seed else []),
            *(['docs/adynkra-11d-finite-supersymmetry-homotopy-bound-20260912.md'] if include_susy_arity else []),
            *(['docs/adynkra-11d-fermion-weyl-supersymmetry-chain-20260912.md'] if include_fw_chain else []),
            *(['docs/adynkra-11d-fourform-fermion-supersymmetry-chain-20260912.md'] if include_gf_chain else []),
            *(['docs/adynkra-11d-fermion-fourform-supersymmetry-chain-20260912.md'] if include_fg_chain else []),
            *(['docs/adynkra-11d-fermion-quadratic-lifting-inverses-20260912.md'] if include_fermion_quadratic else []),
            *(['docs/adynkra-11d-weyl-fermion-supersymmetry-chain-20260912.md'] if include_wf_chain else []),
            *(['docs/adynkra-11d-fourform-weyl-strict-closure-20260912.md'] if include_gw_closure else []),
            *(['docs/adynkra-11d-fourform-quadratic-closure-homotopy-20260912.md'] if include_gg_homotopy else []),
            *(['docs/adynkra-11d-fermion-quadratic-closure-homotopy-20260912.md'] if include_ff_homotopy else []),
            *(['docs/adynkra-11d-weyl-constant-lifting-inverses-20260912.md'] if include_weyl_constant else []),
            *(['docs/adynkra-11d-weyl-quadratic-closure-homotopy-20260912.md'] if include_ww_homotopy else []),
            *(['docs/adynkra-11d-weyl-fourform-quadratic-homotopy-20260912.md'] if include_wg_homotopy else []),
            *(['docs/adynkra-11d-higher-charge-orbits-20260912.md'] if include_charge_orbits else []),
            *(['docs/adynkra-11d-fermion-fourform-cubic-homotopy-20260912.md'] if include_fg_cubic else []),
            *(['docs/adynkra-11d-quartic-charge-orbits-20260912.md'] if include_quartic_orbits else []),
            *(['docs/adynkra-11d-complete-curved-resolution-proof-20260912.md'] if include_higher_action else []),
        )],
        'full_11D_off_shell_irreducibility_proven': False,
    }
    path = root / 'results/supersymmetry_volume_projector_v1/session_certificate_index.json'
    path.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({'passed': True, 'audited_suites': len(index), 'index': str(path)}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('root', type=Path)
    parser.add_argument('--include-constrained-source', action='store_true',
                        help='Require all three constrained-source suites; fail if any receipt is missing.')
    parser.add_argument('--include-polynomial-seed', action='store_true',
                        help='Also require the polynomial seed suite and all constrained-source suites.')
    parser.add_argument('--include-curvature-chain', action='store_true',
                        help='Also require the curvature chain suite and all preceding suites.')
    parser.add_argument('--include-gravitino-lift', action='store_true',
                        help='Also require the gravitino lift suite and all preceding suites.')
    parser.add_argument('--include-graviton-lift', action='store_true',
                        help='Also require the graviton lift suite and all preceding suites.')
    parser.add_argument('--include-saturation', action='store_true',
                        help='Also require the saturation homotopy suite and all preceding suites.')
    parser.add_argument('--include-gauge-dual', action='store_true',
                        help='Also require the gauge-dual suite and all preceding suites.')
    parser.add_argument('--include-gauge-benchmark', action='store_true',
                        help='Also require the small gauge benchmark and all preceding suites.')
    parser.add_argument('--include-theta29', action='store_true',
                        help='Also require the theta-29 extension and all preceding suites.')
    parser.add_argument('--include-theta28', action='store_true',
                        help='Also require the theta-28 character and obstruction suites and all preceding suites.')
    parser.add_argument('--include-dressed-theta28', action='store_true',
                        help='Also require the derivative-dressed theta-28 suites and all preceding suites.')
    parser.add_argument('--include-weyl-theta28', action='store_true',
                        help='Also require the theta-28 Weyl extension and all preceding suites.')
    parser.add_argument('--include-theta27', action='store_true',
                        help='Also require the theta-27 character and obstruction suites and all preceding suites.')
    parser.add_argument('--include-dressed-theta27', action='store_true',
                        help='Also require the derivative-dressed theta-27 extension and all preceding suites.')
    parser.add_argument('--include-theta26', action='store_true',
                        help='Also require the theta-26 inventory and obstruction and all preceding suites.')
    parser.add_argument('--include-two-derivative-theta26', action='store_true',
                        help='Also require the two-derivative theta-26 four-form and all preceding suites.')
    parser.add_argument('--include-weyl-theta26', action='store_true',
                        help='Also require the theta-26 Weyl extension and all preceding suites.')
    parser.add_argument('--include-theta25', action='store_true',
                        help='Also require the two-derivative theta-25 extension and all preceding suites.')
    parser.add_argument('--include-two-derivative-theta24', action='store_true',
                        help='Also require the two-derivative theta-24 four-form and all preceding suites.')
    parser.add_argument('--include-theta24-inventory', action='store_true', help='Require theta-24 characters and preceding suites.')
    parser.add_argument('--include-theta24-obstruction', action='store_true', help='Require theta-24 one-derivative obstruction and preceding suites.')
    parser.add_argument('--include-two-derivative-weyl-theta24', action='store_true', help='Require the global theta-24 Weyl certificate and preceding suites.')
    parser.add_argument('--include-theta23', action='store_true', help='Require theta-23 fermion comparison and preceding suites.')
    parser.add_argument('--include-theta22-weyl', action='store_true', help='Require theta-22 Weyl comparison and preceding suites.')
    parser.add_argument('--include-theta22', action='store_true', help='Require both theta-22 comparisons and preceding suites.')
    parser.add_argument('--include-theta21', action='store_true', help='Require theta-21 fermion comparison and preceding suites.')
    parser.add_argument('--include-theta20-weyl', action='store_true', help='Require theta-20 Weyl comparison and preceding suites.')
    parser.add_argument('--include-theta20', action='store_true', help='Require both theta-20 comparisons and preceding suites.')
    parser.add_argument('--include-theta19', action='store_true', help='Require theta-19 fermion comparison and preceding suites.')
    parser.add_argument('--include-theta18-weyl', action='store_true', help='Require theta-18 Weyl comparison and preceding suites.')
    parser.add_argument('--include-theta18', action='store_true', help='Require both theta-18 comparisons and preceding suites.')
    parser.add_argument('--include-theta17', action='store_true', help='Require theta-17 fermion comparison and preceding suites.')
    parser.add_argument('--include-theta16-weyl', action='store_true', help='Require theta-16 Weyl comparison and preceding suites.')
    parser.add_argument('--include-theta16', action='store_true', help='Require both theta-16 comparisons and preceding suites.')
    parser.add_argument('--include-theta15', action='store_true', help='Require theta-15 fermion comparison and preceding suites.')
    parser.add_argument('--include-theta14-zero-weyl', action='store_true', help='Require zero theta-14 Weyl target and preceding suites.')
    parser.add_argument('--include-theta14', action='store_true', help='Require both theta-14 comparisons and preceding suites.')
    parser.add_argument('--include-two-derivative-assembly', action='store_true', help='Require optimal all-level derivative assembly and preceding suites.')
    parser.add_argument('--include-fourform-presentation', action='store_true', help='Require complete polynomial four-form presentation and preceding suites.')
    parser.add_argument('--include-physical-generation', action='store_true', help='Require complete polynomial physical-section generation and preceding suites.')
    parser.add_argument('--include-cartan-gauge', action='store_true', help='Require complete first Cartan gauge relations and preceding suites.')
    parser.add_argument('--include-parameter-susy', action='store_true', help='Require polynomial free-parameter supersymmetry and preceding suites.')
    parser.add_argument('--include-module-regularity', action='store_true', help='Require finite physical-module regularity and preceding suites.')
    parser.add_argument('--include-fourform-resolution', action='store_true', help='Require the explicit complete four-form gauge resolution and preceding suites.')
    parser.add_argument('--include-fermion-resolution', action='store_true', help='Require the finite fermion gauge resolution and preceding suites.')
    parser.add_argument('--include-weyl-resolution', action='store_true', help='Require the finite Weyl gauge resolution and preceding suites.')
    parser.add_argument('--include-fourform-seed', action='store_true', help='Require the finite four-form seed/nullhomotopy and preceding suites.')
    parser.add_argument('--include-susy-arity', action='store_true', help='Require the finite supersymmetry homotopy bound and preceding suites.')
    parser.add_argument('--include-fw-chain', action='store_true', help='Require the complete F-to-W chain block and preceding suites.')
    parser.add_argument('--include-gf-chain', action='store_true', help='Require the complete G-to-F chain block and preceding suites.')
    parser.add_argument('--include-fg-chain', action='store_true', help='Require the complete F-to-G chain block and preceding suites.')
    parser.add_argument('--include-fermion-quadratic', action='store_true', help='Require the degree-two fermion lifting inverses and preceding suites.')
    parser.add_argument('--include-wf-chain', action='store_true', help='Require the final W-to-F block and all preceding suites.')
    parser.add_argument('--include-gw-closure', action='store_true', help='Require strict G-to-W quadratic cancellation and preceding suites.')
    parser.add_argument('--include-gg-homotopy', action='store_true', help='Require the G-to-G A2 homotopy and preceding suites.')
    parser.add_argument('--include-ff-homotopy', action='store_true', help='Require the F-to-F A2 homotopy and preceding suites.')
    parser.add_argument('--include-weyl-constant', action='store_true', help='Require the constant Weyl lifting inverses and preceding suites.')
    parser.add_argument('--include-ww-homotopy', action='store_true', help='Require the W-to-W A2 homotopy and preceding suites.')
    parser.add_argument('--include-wg-homotopy', action='store_true', help='Require the W-to-G A2 homotopy and preceding suites.')
    parser.add_argument('--include-charge-orbits', action='store_true', help='Require cubic finite-subgroup reconstruction and preceding suites.')
    parser.add_argument('--include-fg-cubic', action='store_true', help='Require complete F-to-G cubic homotopies and preceding suites.')
    parser.add_argument('--include-quartic-orbits', action='store_true', help='Require complete quartic finite-subgroup reconstruction and preceding suites.')
    parser.add_argument('--include-higher-action', action='store_true', help='Require the complete scoped higher-action certificate and all preceding suites.')
    args = parser.parse_args()
    quartic_orbits = args.include_quartic_orbits or args.include_higher_action
    fg_cubic = args.include_fg_cubic or quartic_orbits
    charge_orbits = args.include_charge_orbits or fg_cubic
    wg_homotopy = args.include_wg_homotopy or charge_orbits
    ww_homotopy = args.include_ww_homotopy or wg_homotopy
    weyl_constant = args.include_weyl_constant or ww_homotopy
    ff_homotopy = args.include_ff_homotopy or weyl_constant
    gg_homotopy = args.include_gg_homotopy or ff_homotopy
    gw_closure = args.include_gw_closure or gg_homotopy
    wf_chain = args.include_wf_chain or gw_closure
    fermion_quadratic = args.include_fermion_quadratic or wf_chain
    fg_chain = args.include_fg_chain or fermion_quadratic
    gf_chain = args.include_gf_chain or fg_chain
    fw_chain = args.include_fw_chain or gf_chain
    susy_arity = args.include_susy_arity or fw_chain
    fourform_seed = args.include_fourform_seed or susy_arity
    weyl_resolution = args.include_weyl_resolution or fourform_seed
    fermion_resolution = args.include_fermion_resolution or weyl_resolution
    fourform_resolution = args.include_fourform_resolution or fermion_resolution
    module_regularity = args.include_module_regularity or fourform_resolution
    parameter_susy = args.include_parameter_susy or module_regularity
    cartan_gauge = args.include_cartan_gauge or parameter_susy
    physical_generation = args.include_physical_generation or cartan_gauge
    fourform_presentation = args.include_fourform_presentation or physical_generation
    two_derivative_assembly = args.include_two_derivative_assembly or fourform_presentation
    theta14 = args.include_theta14 or two_derivative_assembly
    theta14_zero_weyl = args.include_theta14_zero_weyl or theta14
    theta15 = args.include_theta15 or theta14_zero_weyl
    theta16 = args.include_theta16 or theta15
    theta16_weyl = args.include_theta16_weyl or theta16
    theta17 = args.include_theta17 or theta16_weyl
    theta18 = args.include_theta18 or theta17
    theta18_weyl = args.include_theta18_weyl or theta18
    theta19 = args.include_theta19 or theta18_weyl
    theta20 = args.include_theta20 or theta19
    theta20_weyl = args.include_theta20_weyl or theta20
    theta21 = args.include_theta21 or theta20_weyl
    theta22 = args.include_theta22 or theta21
    theta22_weyl = args.include_theta22_weyl or theta22
    theta23 = args.include_theta23 or theta22_weyl
    two_derivative_weyl_theta24 = args.include_two_derivative_weyl_theta24 or theta23
    theta24_obstruction = args.include_theta24_obstruction or two_derivative_weyl_theta24
    theta24_inventory = args.include_theta24_inventory or theta24_obstruction
    two_derivative_theta24 = args.include_two_derivative_theta24 or theta24_inventory
    theta25 = args.include_theta25 or two_derivative_theta24
    weyl_theta26 = args.include_weyl_theta26 or theta25
    two_derivative_theta26 = args.include_two_derivative_theta26 or weyl_theta26
    theta26 = args.include_theta26 or two_derivative_theta26
    dressed_theta27 = args.include_dressed_theta27 or theta26
    theta27 = args.include_theta27 or dressed_theta27
    weyl_theta28 = args.include_weyl_theta28 or theta27
    dressed_theta28 = args.include_dressed_theta28 or weyl_theta28
    theta28 = args.include_theta28 or dressed_theta28
    theta29 = args.include_theta29 or theta28
    gauge_benchmark = args.include_gauge_benchmark or theta29
    gauge_dual = args.include_gauge_dual or gauge_benchmark
    saturation = args.include_saturation or gauge_dual
    graviton = args.include_graviton_lift or saturation
    gravitino = args.include_gravitino_lift or graviton
    chain = args.include_curvature_chain or gravitino
    seed = args.include_polynomial_seed or chain
    run(args.root, args.include_constrained_source or seed, seed, chain, gravitino, graviton, saturation, gauge_dual, gauge_benchmark, theta29, theta28, dressed_theta28, weyl_theta28, theta27, dressed_theta27, theta26, two_derivative_theta26, weyl_theta26, theta25, two_derivative_theta24, theta24_inventory, theta24_obstruction, two_derivative_weyl_theta24, theta23, theta22_weyl, theta22, theta21, theta20_weyl, theta20, theta19, theta18_weyl, theta18, theta17, theta16_weyl, theta16, theta15, theta14_zero_weyl, theta14, two_derivative_assembly, fourform_presentation, physical_generation, cartan_gauge, parameter_susy, module_regularity, fourform_resolution, fermion_resolution, weyl_resolution, fourform_seed, susy_arity, fw_chain, gf_chain, fg_chain, fermion_quadratic, wf_chain, gw_closure, gg_homotopy, ff_homotopy, weyl_constant, ww_homotopy, wg_homotopy, charge_orbits, fg_cubic, quartic_orbits, args.include_higher_action)
