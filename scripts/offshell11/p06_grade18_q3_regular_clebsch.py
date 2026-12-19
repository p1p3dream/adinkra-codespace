#!/usr/bin/env python3
"""Exact source-category identification of grade18 q3 theta24 20100."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

from p06_psi_q2_hom_inventory import VECTOR, add, decompose, sym_weights, tensor
from p06_curvature_fourform_grade26_hom_independent import fixture

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
FIELD = BASE / "actual-image-curvature-fourform-grade20-q3-20100-field-pairing-independent-audit.json"
ABSTRACT = BASE / "actual-image-curvature-fourform-grade20-q3-20100-abstract-clebsch.json"
SOURCE = BASE / "actual-image-curvature-fourform-grade18-q3-20100-longitudinal.json"
KOSZUL = BASE / "actual-image-curvature-fourform-koszul-finite-presentation.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mult(k: int, m: int, label: str) -> int:
    form = Counter(add(*(VECTOR[i] for i in indices))
                   for indices in itertools.combinations(range(11), k))
    harmonic = sym_weights(m) - sym_weights(m - 2) if m >= 2 else sym_weights(m)
    return decompose(tensor(harmonic, form)).get(label, 0)


def main() -> None:
    target = fixture(24)
    assert target["20100"] == 1
    assert mult(4, 3, "20100") == 1
    assert mult(3, 2, "20100") == 1
    koszul = json.loads(KOSZUL.read_text())
    assert koszul["passed"]
    assert next(r["multiplicity"] for r in koszul["regular_G4_primitive_by_theta_and_momentum"]
                if r["theta"] == 24 and r["momentum_degree"] == 3) == 1
    assert next(r["multiplicity"] for r in koszul["regular_G4_primitive_by_theta_and_momentum"]
                if r["theta"] == 24 and r["momentum_degree"] == 1) == 1
    field = json.loads(FIELD.read_text())
    abstract = json.loads(ABSTRACT.read_text())
    source = json.loads(SOURCE.read_text())
    assert field["passed"] and abstract["passed"] and source["passed"]
    assert abstract["physical_longitudinal_coefficient"] == 72
    # B5 20100 has orthogonal highest (3,1,1,0,0). On Spin10, the
    # regular transverse 4-form is 210 with highest (1,1,1,1,0).
    # Interlacing fails at λ4=0<μ4=1, so the 20100 map kills ker(i_p)
    # for generic nonnull p; polynomiality extends the identity globally.
    lam = (3, 1, 1, 0, 0)
    mu = (1, 1, 1, 1, 0)
    assert lam[3] < mu[3]
    report = {
        "schema": "p06-grade18-q3-20100-regular-clebsch-v1", "passed": True,
        "theta_degree": 24, "momentum_degree": 3, "grade": 18,
        "E4_H3_Lambda4_20100_multiplicity": 1,
        "E3_H2_Lambda3_20100_multiplicity": 1,
        "theta24_20100_multiplicity": 1,
        "D4_q3_total_multiplicity": 2,
        "D4_q3_primitive_split": "one q3 primitive plus s times one q1 primitive",
        "longitudinal_physical_projection_coefficient": 72,
        "branching_20100_lambda": lam, "transverse210_mu": mu,
        "interlacing_failure": "lambda4=0<mu4=1, so no transverse210 in 20100 at nonnull p",
        "regular_descent": "The unique E4 20100 map kills the Spin10 transverse210 regular ker(i_p), hence polynomially factors through i_p. It matches the unique E3 20100 channel up to nonzero scale by Koszul exactness.",
        "source_payload_sha256": source["payload_sha256"],
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (FIELD, ABSTRACT, SOURCE, KOSZUL)},
        "scope": "Exact q3 hook category/physical nonzero proof. Other g18 hooks, C_sigma, and null selector remain separate.",
    }
    out = BASE / "actual-image-curvature-fourform-grade18-q3-regular-clebsch.json"
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(out))


if __name__ == "__main__":
    main()
