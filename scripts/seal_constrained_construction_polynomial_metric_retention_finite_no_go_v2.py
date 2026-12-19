#!/usr/bin/env python3
"""Seal the analytic finite no-go theorem for unrestricted metric insertions."""
import hashlib
import json
from pathlib import Path

root = Path(__file__).resolve().parents[1]
out = root / "results/constrained_construction_polynomial_metric_retention_finite_no_go_v2"
out.mkdir(exist_ok=True)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_new(path: Path, value: object) -> None:
    if path.exists():
        raise RuntimeError(f"refusing overwrite: {path}")
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2) + "\n")
    temporary.replace(path)


premises = [
    root / "docs/constrained-construction-polynomial-metric-retention-finite-no-go-proof-20260913.md",
    root / "docs/constrained-construction-regular-cyclic-source-bridge-independent-audit-20260913.md",
    root / "docs/constrained-construction-scalar-image-outgoing-weight-audit-20260913.md",
    root / "results/constrained_construction_regular_cyclic_source_bridge_v1/sealed_report.json",
    root / "results/constrained_construction_generic_null_socle_v1/sealed_report.json",
    root / "results/constrained_construction_scalar14_image_generator_v1/sealed_report.json",
    root / "results/constrained_construction_physical_socle_actual_c_v1/sealed_report.json",
    root / "results/constrained_construction_physical_source_defects_v1/sealed_report.json",
    root / "results/scalar_theta26_character_inventory_v1/retrieval_audit.json",
    root / "results/scalar_theta28_character_inventory_v1/retrieval_audit.json",
    Path(__file__).resolve(),
]

expected_bridge = "f60e0f05db0da65bf9e6258778984b26fc293addbbe5a6f27c8e5803505d64c4"
bridge = root / "results/constrained_construction_regular_cyclic_source_bridge_v1/sealed_report.json"
if sha(bridge) != expected_bridge:
    raise RuntimeError("regular cyclic bridge seal drift")

for path in premises:
    if not path.is_file():
        raise RuntimeError(f"missing premise: {path}")
    if path.suffix == ".json":
        value = json.loads(path.read_text())
        if not value.get("passed", False):
            raise RuntimeError(f"failed premise: {path}")

bindings = [
    {"path": str(path.relative_to(root)), "sha256": sha(path)}
    for path in sorted(premises)
]
write_new(out / "input_bindings.json", bindings)

receipt = {
    "schema": "constrained-construction-polynomial-metric-retention-finite-no-go-v2",
    "passed": True,
    "supersedes_v1_for_audit_binding_refresh": True,
    "characteristic": 0,
    "source_parent": "ordinary unconstrained scalar superfield",
    "input_representation": "unrestricted Lorentz tracefree symmetric metric 20000 of dimension 65",
    "operator_class": "all Lorentz-equivariant local polynomial momentum maps, all theta levels and derivative degrees",
    "bridge_same_physical_momentum": True,
    "radical_degree_formula": "N0=(32-n)/2+d",
    "mixed_weight_one_word_valuation": "s^((N0+r-3)/2)",
    "finite_low_N_momentum_degrees": [0, 1, 2, 3],
    "low_N_surviving_screen_channels": 0,
    "conclusion": "No map in the stated operator class has Lorentz/Q-generated image containing the constructed physical socle in its intrinsic null image fiber.",
    "excludes_other_parents": False,
    "excludes_compensators": False,
    "excludes_nonlocal_maps": False,
    "off_shell_irreducibility_proved": False,
    "bindings": bindings,
}
write_new(out / "analytic_receipt.json", receipt)

artifacts = [out / "input_bindings.json", out / "analytic_receipt.json"]
seal = {
    "schema": "constrained-construction-polynomial-metric-retention-finite-no-go-seal-v2",
    "passed": True,
    "inputs": bindings,
    "artifacts": [
        {"path": str(path.relative_to(root)), "sha256": sha(path)}
        for path in artifacts
    ],
    "boundary": "Universal only for unrestricted Lorentz-equivariant local polynomial tracefree-metric insertions into the ordinary scalar parent. No claim about other parents, compensators, nonlocal maps, or off-shell irreducibility.",
}
write_new(out / "sealed_report.json", seal)
print(json.dumps({"sealed": True, "sha256": sha(out / "sealed_report.json")}))
