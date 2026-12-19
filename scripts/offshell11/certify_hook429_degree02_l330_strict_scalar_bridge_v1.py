#!/usr/bin/env python3
"""Compare the hook mixed identity's L330 head with the archived scalar N2 tensor."""

import hashlib
import itertools
import json
from pathlib import Path

import spinor_parent_strict_lowtype_probe as strict


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
PRIMITIVE = BASE / 'hook429_degree02_l330_primitive_export_v1.json'
STRICT = ROOT / 'results/direct_splitting_spinor_parent_strict_lowtype_20261031/receipt.json'
THEOREM = ROOT / 'docs/constrained-construction-physical-socle-actual-two-constraint-bridge-20260913.md'
OUT = BASE / 'hook429_degree02_l330_strict_scalar_bridge_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    primitive = json.loads(PRIMITIVE.read_text())
    prior = json.loads(STRICT.read_text())
    assert primitive['passed'] and prior['passed']
    assert prior['scalar_K1_N2_source_terms'] == 672
    assert sha(THEOREM) == strict.SOURCE_THEOREM_SHA
    ours = {(a, b, physical): (real, imag)
            for a, b, physical, real, imag in primitive['records']}
    assert len(ours) == 672
    gamma, c, h = strict.frame()
    old_to_canonical = strict.cd.charge_dual()
    metric = (c @ gamma[6])[:16, :16]
    prior_tensor = {}
    for physical, triple in enumerate(itertools.combinations(range(9), 3), 44):
        a, b, d = triple
        tensor = metric @ h[a][:16, :16] @ h[b][:16, :16] @ h[d][:16, :16]
        assert (tensor.T == -tensor).all()
        for old_a in range(16):
            for old_b in range(old_a + 1, 16):
                value = tensor[old_a, old_b]
                if not value:
                    continue
                canonical_a, phase_a = old_to_canonical[old_a]
                canonical_b, phase_b = old_to_canonical[old_b]
                sign = phase_a * phase_b
                if canonical_a > canonical_b:
                    canonical_a, canonical_b = canonical_b, canonical_a
                    sign = -sign
                real, imag = strict.zint(value)
                key = canonical_a, canonical_b, physical
                assert key not in prior_tensor
                prior_tensor[key] = sign * real, sign * imag
    assert len(prior_tensor) == 672
    assert set(ours) == set(prior_tensor)
    assert all(ours[key] == tuple(-z for z in prior_tensor[key])
               for key in ours)
    first = next(iter(ours))
    mutant = dict(ours)
    mutant[first] = mutant[first][0] + 1, mutant[first][1]
    assert any(mutant[key] != tuple(-z for z in prior_tensor[key])
               for key in mutant)
    report = {
        'schema': 'hook429_degree02_l330_strict_scalar_bridge_v1',
        'passed': True,
        'physical_tensor_cells_checked': len(ours),
        'exact_ratio_to_archived_scalar_K1_N2_tensor': [-1, 0],
        'one_coefficient_mutation_detected': True,
        'archived_scalar_source_componentwise_C_sigma_membership': True,
        'proof': 'The archived physical three-form/radical-two gamma tensor is reconstructed directly from pinned gamma matrices and the charge-dual map. After exact canonical radical transport, all 672 support keys agree and every Gaussian coefficient is the negative of the primitive hook-parent L330 output.',
        'boundary': 'Equality of raw null-symbol scalar tensors only. The archived scalar line is C_sigma-allowed as an ordinary scalar source, but this does not place each old four-form coefficient field of the hook mixed identity in C_sigma, compute intrinsic Fhat L330, or establish a physical head.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (PRIMITIVE, STRICT, THEOREM, strict.cd.GAMMA,
                          strict.cd.SCREEN, Path(strict.__file__),
                          Path(strict.cd.__file__), Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'cells': len(ours), 'ratio': -1}))


if __name__ == '__main__':
    main()
