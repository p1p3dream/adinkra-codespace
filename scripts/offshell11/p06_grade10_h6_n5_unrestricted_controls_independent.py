#!/usr/bin/env python3
"""Direct W5 unrestricted controls for three grade10 h6 correction rows."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_selector_n5_radial_wedge_independent_audit import direct
from p06_selector_n6_radial_wedge_independent_audit import wedge
import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as split


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade10-h6-n5-unrestricted-controls-independent-v1.json"
CASES = [
    (54817, 26898, 38433, -1, 4, 52, (0, 1, 2, 13, 14), -660),
    (6169, 5739, 10647, +1, 128, 160, (0, 1, 2, 14, 15), +330),
    (46241, 27058, 45673, +1, 160, 128, (0, 1, 4, 6, 14), +2640),
]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    _, join = split.read_join()
    rotor = rotor_api.load_h()
    checks = []
    for inp, output, partner, sign, left, right, word, expected in CASES:
        inverse = inverse_api.inverse_phys(inp, rotor)
        total = [Fraction(0), Fraction(0)]
        direct_terms = 0
        wedge_checks = 0
        for (active, radial), coefficient in inverse.items():
            y = join[right].get(active ^ 255)
            if y is None:
                continue
            charge_sign = -1 if (active & 0xaa).bit_count() & 1 else 1
            graded_sign = -1 if active.bit_count() & 1 else 1
            outputs = direct(word, radial)
            assert outputs == dict(wedge(word, radial))
            wedge_checks += 1
            for radial_out, step in outputs.items():
                for left_active, z in join[left].items():
                    basis = physical.physical_basis(left_active, radial_out, rotor)
                    fhat = 660 * (basis.get(output, 0) + sign * basis.get(partner, 0))
                    if not fhat:
                        continue
                    factor = coefficient * charge_sign * graded_sign * step * fhat
                    total[0] += factor * (y[0] * z[0] - y[1] * z[1])
                    total[1] += factor * (y[0] * z[1] + y[1] * z[0])
                    direct_terms += 1
        assert total == [expected, 0]
        checks.append({"literal_row": [inp, output], "fhat_partner": partner,
                       "physical_left_right": [left, right], "radical_word": list(word),
                       "exact_unrestricted_row": [str(x) for x in total],
                       "single_source_coefficient_doubling_delta": [str(x) for x in total],
                       "direct_permutation_vs_recurrence_radial_checks": wedge_checks,
                       "direct_contributions": direct_terms})
    out = {"schema": "p06-grade10-h6-n5-unrestricted-controls-independent-v1",
           "passed": True, "entries": checks,
           "input_sha256": {str(Path(split.__file__).relative_to(ROOT)):
                            sha(Path(split.__file__))},
           "scope": "Three exact unrestricted physical-tensor N5 row controls, each checked by direct 120-permutation exterior action against recurrence and one-record doubling mutation. They do not assert type768, C admissibility or O-integral correction membership."}
    assert not OUT.exists()
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
