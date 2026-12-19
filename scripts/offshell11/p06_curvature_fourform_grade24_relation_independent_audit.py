#!/usr/bin/env python3
"""Independent exact old four-form relation audit for the grade-24 map."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OLD = ROOT / "docs/adynkra-11d-fourform-polynomial-presentation-20260912.md"
FULL = BASE / "actual-image-curvature-fourform-grade24-full-hom-positive.json"
NULL = BASE / "actual-image-curvature-fourform-grade24-null84-scalar-gate.json"
COMP = BASE / "actual-image-curvature-fourform-grade24-complementary-old-input.json"
AUX = BASE / "actual-image-curvature-fourform-grade24-old-gauge-obstruction.json"
RESTRICT = BASE / "actual-image-curvature-fourform-grade24-restricted-curvature-gate.json"
OUT = BASE / "actual-image-curvature-fourform-grade24-relation-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def wedge(a: dict[tuple[int, ...], int], b: dict[tuple[int, ...], int]) -> dict[tuple[int, ...], int]:
    out: dict[tuple[int, ...], int] = {}
    for left, x in a.items():
        for right, y in b.items():
            if len(set(left + right)) < len(left) + len(right):
                continue
            sign = -1 if sum(u > v for u in left for v in right) & 1 else 1
            key = tuple(sorted(left + right))
            out[key] = out.get(key, 0) + sign * x * y
    return {k: v for k, v in out.items() if v}


def contract(p: dict[int, int], a: dict[tuple[int, ...], int]) -> dict[tuple[int, ...], int]:
    # Labels 0=v1, 1=w1, 2=v2, 3=v3, 4=v4; g(v1,w1)=1/2.
    # Return twice the contraction to keep the calculation integral.
    out: dict[tuple[int, ...], int] = {}
    for index, coefficient in p.items():
        dual = 1 - index if index < 2 else index
        metric2 = 1 if index < 2 else 2
        for word, value in a.items():
            for pos, label in enumerate(word):
                if label == dual:
                    key = word[:pos] + word[pos + 1:]
                    out[key] = out.get(key, 0) + (-1 if pos & 1 else 1) * metric2 * coefficient * value
    return {k: v for k, v in out.items() if v}


def main() -> None:
    old = OLD.read_text()
    assert "--K=(epsilon,iota)-->" in old and "--P=epsilon iota-->" in old
    assert "ker P=im K globally" in old
    full, null, comp, aux, restrict = (json.loads(p.read_text()) for p in (FULL, NULL, COMP, AUX, RESTRICT))
    assert all(x["passed"] for x in (full, null, comp, aux, restrict))
    assert full["unique_primitive_constrained_coefficients"] == [-3, -10, -2, 26, 0, 154]
    assert null["source_jet_orders_0_to_2"][0] == {"order": 0, "terms": 364, "radical_degrees": [3]}
    assert null["scalar_beta_first_nonzero"] == [86, -1152, 0]
    assert null["physical_right_factor_support"] == [[48, 0, 18432], [95, 0, 18432], [118, 0, 18432]]
    assert null["scalar_N13_input_exponents"] == {"N3": 3, "N5": 4, "N1": "absent scalar source type"}
    assert comp["beta_first_nonzero"] == [86, -960, 0]
    assert restrict["fixed_null_scalar_source"].endswith("[86,-576,0]")
    assert restrict["fixed_null_right_factor"] == [[48, 0, 9216], [95, 0, 9216], [118, 0, 9216]]
    assert restrict["homogeneity"].endswith("S_G has n-2(q+2)=20 and scales t^6")

    e = {i: {(i,): 1} for i in range(5)}
    b = wedge(wedge(e[2], e[3]), e[4])
    gauge = wedge(e[0], b)
    complementary = wedge(e[1], b)
    assert contract({0: 1}, gauge) == {}
    assert contract({0: 1}, complementary) == {tuple(sorted(next(iter(b)))): 1}
    assert wedge(e[0], contract({0: 1}, complementary)) == gauge
    # The contraction above is doubled. Thus P_G(complementary)=gauge/2.
    # For p=v1+s w1, 2 i_p(p wedge B)=2s B, hence P_G(p wedge B)=s(p wedge B).
    assert contract({0: 1, 1: 1}, wedge({(0,): 1, (1,): 1}, b)) == {tuple(sorted(next(iter(b)))): 2}

    receipt = {
        "schema": "p06-grade24-old-gauge-independent-audit-v1",
        "passed": True,
        "exact_relation": "At p=v1, A=v1 wedge B lies in im epsilon and i_p A=0; for p(s)=v1+s w1, epsilon iota(epsilon B)=s epsilon B.",
        "complementary_control": "For A'=w1 wedge B, 2 i_v1 A'=B and 2 P_G(A')=v1 wedge B, so A' is not the tested gauge relation.",
        "typed_variance": "The pinned old four-form parameter and grade24 source both use the physical A in Lambda4 V. The gamma-source Z uses the metric-dual Gamma_upper adapter, which does not change the A parameter or epsilon input.",
        "nonzero_class": "The grade24 gauge input has only the q0 N3 source at s0. Its complete scalar beta coefficient at row86 is -1152, and the right-factor transform has three nonzero 84 entries. The scalar image line starts at ambient s3; N1 has no scalar projection and later N3/N5 jets start at s4/s5 in the N13 output. Thus the scalar component is nonzero in full I/sI and hence the constrained image class is nonzero in I_C/sI_C.",
        "restricted_curvature_map": "The physical curvature module G4=im P_G is a submodule of Omega4. Restricting the already polynomial constrained source map T to G4 is well-defined. In old parameter coordinates it is T composed with P_G, so ker P_G is killed identically. At p=v1, P_G(2 w1 wedge B)=v1 wedge B, whose T image has the nonzero intrinsic scalar component above.",
        "restricted_curvature_fiber": "At nonzero null p the physical G4 fiber is irreducible Spin9 84. Equivariance and the nonzero image of v1 wedge B make T restricted to G4 injective on this 84 fiber. This is retention, not selector membership or a supersymmetry chain map.",
        "verdict": "T on the unrestricted parameter A does not factor through the old parameter quotient by ker P_G. This does not prohibit, and in fact supplies, the distinct restricted map T|G4 from the physical curvature submodule G4=im P_G.",
        "scope": "Only this old relation and this bounded grade24 six-channel source family. No full selector membership, chain map, other grade, compensator, or off-shell construction is claimed.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (OLD, FULL, NULL, COMP, AUX, RESTRICT)},
    }
    OUT.write_text(json.dumps(receipt, sort_keys=True, indent=2) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
