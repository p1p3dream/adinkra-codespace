#!/usr/bin/env python3
"""Independent Fock-product and high-rank audit for the strict pure 01001 carrier."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import vector_spinor320_pure_k9n1_high_probe as gate


ROOT = Path(__file__).resolve().parents[2]
K9 = ROOT / "results/direct_splitting_vector_spinor320_k9n1_20261031"
SIX = ROOT / "results/direct_splitting_vector_spinor320_six_k9_20261031"
HIGH = ROOT / "results/direct_splitting_vector_spinor320_pure_k9n1_high_20261031"
SCALAR = ROOT / "results/direct_splitting_vector_spinor320_cubic_null_20261031/pure01001/dual_longitudinal/receipt.json"
THEOREM = ROOT / "docs/constrained-construction-physical-socle-actual-two-constraint-bridge-20260913.md"
TRANSFER = ROOT / "docs/direct-splitting-grade14-vector-odd16-head-obstruction-20261031.md"
CANARY = ROOT / "results/direct_splitting_vector_spinor320_k9n1_constraint_canary_20261031/receipt.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def independent_product(operator, sources):
    """Apply two Fock Clifford factors rather than a 16-bit exterior union."""
    output = {}
    for i in range(9):
        for gamma, active_mask, left in operator[i]:
            for (fock, radial), right in sources[i].items():
                radial_sign, radial_out = gate.cd.prime_act(gamma, radial)
                active_sign, active_out = gate.cd.active_word(active_mask, fock)
                if not radial_sign * active_sign:
                    continue
                assert 0 <= radial_out < 256
                key = (active_out << 8) | radial_out
                product = gate.raw.zmul(left, right)
                product = (radial_sign * active_sign * product[0],
                           radial_sign * active_sign * product[1])
                output[key] = gate.raw.zadd(output.get(key, (0, 0)), product)
    return {key: value for key, value in output.items() if value != (0, 0)}


def main() -> None:
    k9_receipt = json.loads((K9 / "receipt.json").read_text())
    six_receipt = json.loads((SIX / "receipt.json").read_text())
    high_receipt = json.loads((HIGH / "receipt.json").read_text())
    scalar_receipt = json.loads(SCALAR.read_text())
    canary = json.loads(CANARY.read_text())
    assert all(x["passed"] for x in (k9_receipt, six_receipt, high_receipt, scalar_receipt))
    assert six_receipt["rank_mod_primes"] == {"65521": 6, "65537": 6}
    assert high_receipt["source_payload_sha256"] == sha(K9 / "source-fock.json")
    assert high_receipt["coupling_payload_sha256"] == sha(SIX / "couplings.json")
    assert high_receipt["complete_s_series_radical_parity"] == {
        "4": {"s0_r1": 446, "s1_r3": 146, "s2_r1": 9},
        "5": {"s0_r1": 342},
    }
    variance_path = K9 / "label_variance_independent_audit.json"
    variance = json.loads(variance_path.read_text())
    assert variance["intertwiner_nonzero_residual_counts"] == {
        "canonical_primal_S": 0, "canonical_dual_S": 640,
        "canonical_dual_TS": 0, "canonical_primal_TS": 640,
    }
    assert canary["passed"] and canary["source_Fock_sha256"] == sha(K9 / "source-fock.json")
    assert canary["mixed_672_control_detected"]

    _, inverse = gate.cd.read_join()
    fused_sources = gate.k9_sources(inverse)
    original_terms = gate.k9_source_terms(inverse)
    columns = json.loads((SIX / "couplings.json").read_text())["columns"]
    used = {(vector, spin) for k in (4, 5)
            for alpha, _, vector, spin, _, _ in columns[k] if alpha == 0}
    gamma, physical, lower, charge, transverse = gate.cubic.frame()
    triples, cache = gate.coefficient_cache(gamma, physical, lower, charge, transverse, used, gamma[1])

    projected = []
    supports = []
    for channel in (4, 5):
        operator, exterior_n, pure_n, pbw_n, contraction = gate.operator_for_channel(
            columns[channel], triples, cache, charge, gate.cd.charge_dual())
        assert sum(len(x) for x in operator) == pbw_n
        assert exterior_n == pure_n and contraction == 135
        direct = independent_product(operator, fused_sources)
        weyl = gate.action(operator, original_terms, 7)
        # The W2 contraction part cancels on these complete type-16 inputs.
        assert direct == weyl
        assert all(0 <= (key & 255) < 256 for key in direct)
        assert all((key >> 8).bit_count() % 2 == 1 for key in direct)
        high = gate.high.project6(direct)
        assert len(high) == 64
        projected.append(high)
        supports.append({"channel": channel, "raw": len(direct), "P6": len(high)})
    minor = gate.long.first_rank_two(projected)
    assert minor == [1, 110, 1, 158,
                     294507001214655594825880334884877107200000, 0]
    assert high_receipt["P6_rank2_witness"] == {"channels": [4, 5], "minor": minor}
    assert gate.cd.prime_act(15, 6) == (-1, 7)
    assert (6 | (1 << 15)) == 32774  # Former mistyped bit-union action.

    inputs = [K9 / "source.json", K9 / "source-fock.json", K9 / "receipt.json",
              variance_path, SIX / "couplings.json", SIX / "receipt.json",
              HIGH / "receipt.json", SCALAR, THEOREM, TRANSFER, CANARY]
    receipt = {
        "schema": "strict320-pure01001-K9-high-independent-audit-v1",
        "passed": True,
        "source_type": "K9,N1 is a nine-dimensional scalar Morita type inside physical128 tensor radical Lambda1, not a naked physical128. Every external320 component is a linear combination of its nine columns.",
        "componentwise_constraint_basis": "The pinned two-constraint theorem annihilates the complete scalar Morita type9 over the split DVR for both branches.",
        "finite_constraint_canary_scope": "Two columns at one prime agree with the type9 theorem and detect a mixed672 control; the canary is not the all-O membership proof.",
        "spin9_hom_dimension": "320|Spin9 = 4*16 + 2*128 and 9*16 = 16 + 128, hence six. The sealed six columns have rank six at two primes.",
        "corrected_fock_action_canary": {"generator": 15, "input_radial_state": 6,
                                         "clifford_step": [-1, 7], "invalid_bit_union": 32774},
        "independent_two_stage_vs_W2_equal": True,
        "channel_supports": supports,
        "operator_radical_parity": "All nonzero s-series terms for channels 4 and 5 have odd radical PBW degree; acting on K9,N1 gives even radical degree at every order.",
        "exact_P6_minor": minor,
        "conclusion": "The two strict source maps have independent leading P6 high lines. With the pinned nonzero N2 overlaps and Fhat scaling, they generate the old even-N odd16 image lattice by Nakayama. The separately certified scalar unit identifies scalar image lattices. The old incoming radical obstruction therefore survives, excluding a physical quotient for this specified pure01001 strict carrier over the split generic-null DVR in both branches.",
        "scope": "This is not a global decomposition, an arbitrary-parent no-go, an off-shell action, or an Einstein-equation construction.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in inputs},
    }
    output = HIGH / "independent_audit.json"
    output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(output))


if __name__ == "__main__":
    main()
