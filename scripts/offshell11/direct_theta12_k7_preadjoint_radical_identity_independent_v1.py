#!/usr/bin/env python3
"""Independent preadjoint W320 row identity before source highest projection."""

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
W = BASE / "theta9_w320_dual_pairing.json"
ACTION = batch.probe.ACTIONS
OUT = BASE / "theta12_k7_preadjoint_radical_identity_independent_v1.json"
BRANCHES = (("36", "36", 2), ("84", "84p", 3),
            ("84", "84n", 3), ("126", "126", 4))


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def forms(branch, degree):
    exts = list(itertools.combinations(range(9), degree))
    index = {ext: i for i, ext in enumerate(exts)}
    out = defaultdict(list)
    for ext in exts:
        paired, metric = batch.image.inverse_form_metric(ext)
        for form, coefficient in batch.image.vector_transport(ext, branch).items():
            re, im = batch.image.gaussian(metric * coefficient)
            out[batch.FORMS[form]].append((index[paired], re, im))
    return out, len(exts)


def contract(covectors, inverse_action, form_map, betas):
    out = defaultdict(lambda: [0, 0])
    raw_terms = 0
    for sign, covector in ((1, covectors[0]), (-1, covectors[2])):
        for flat, wr, wi in covector:
            a, alpha = divmod(flat, 32)
            for beta in betas:
                for form, ar, ai in inverse_action[a, alpha, beta]:
                    for ext, er, ei in form_map.get(form, ()):
                        re, im = wr * ar - wi * ai, wr * ai + wi * ar
                        slot = out[beta, ext]
                        slot[0] += sign * (er * re - ei * im)
                        slot[1] += sign * (er * im + ei * re)
                        raw_terms += 1
    return {key: tuple(value) for key, value in out.items() if any(value)}, raw_terms


def main():
    assert not OUT.exists()
    w = json.loads(W.read_text())
    assert w["passed"]
    covectors = w["highest_covectors"]["16"]["covector_rows"]
    assert len(covectors) == 4
    _, inverse = batch.probe.actions()
    sectors = []
    for typ, branch, degree in BRANCHES:
        form_map, external_count = forms(branch, degree)
        radical, raw_radical = contract(covectors, inverse, form_map, range(16))
        active, raw_active = contract(covectors, inverse, form_map, range(16, 32))
        assert not radical
        sectors.append({"type": typ, "branch": branch, "external_columns": external_count,
                        "radical_beta_preadjoint_nonzero": len(radical),
                        "radical_beta_raw_terms": raw_radical,
                        "active_beta_preadjoint_nonzero": len(active),
                        "active_beta_raw_terms": raw_active})
    assert [x["active_beta_preadjoint_nonzero"] for x in sectors] == [0, 0, 26, 0]
    # Single coefficient mutation in the W row breaks the 36 radial identity.
    mutated = [[list(entry) for entry in row] for row in covectors]
    mutated[0][0][1] += 1
    fm, _ = forms("36", 2)
    broken, _ = contract(mutated, inverse, fm, range(16))
    assert broken
    report = {
        "schema": "direct-theta12-k7-preadjoint-radical-identity-independent-v1",
        "passed": True,
        "target_w320_row": "highest16 copy0 minus copy2",
        "sectors": sectors,
        "one_coefficient_mutation_nonzero_radical_entries": len(broken),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (W, ACTION)},
        "scope": "Exact physical W320/P320 action contracted with external Hodge/R-J transport before any exterior source basis. The radical-beta contraction is identically zero for all four physical form branches, so k7 correction cannot enter rows built from this W covector difference, independently of k7 highest reconstruction. Other W covectors, j6 rows and complete lift remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
