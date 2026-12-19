#!/usr/bin/env python3
"""Rebuild the fixed physical joint rank and bind every final null vector to Euler."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from verify_ordinary_null_joint_physical_survivors import accept
from verify_weyl_zero_candidate_physical_euler import verify_shared_couplings


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def basis(rows):
    out = {r["free_column"]: r["vector"] for r in rows}
    assert len(out) == len(rows) and all(0 <= j < 77 for j in out)
    for j, vector in out.items():
        assert len({k for k, _, _ in vector}) == len(vector)
        assert [v for v in vector if v[0] in out] == [[j, 1, 0]]
    return out


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    r = a.root
    family = r / "post-hook-physical-x5-full-joint-77-20261119/B5-10001-correction"
    ordinary = family / "ordinary-null-weyl-77"
    w = ordinary / "full-direct-joint-77"
    adaptive = w / "adaptive-joint-rank"
    files = {
        "adaptive_input": adaptive / "sealed.json",
        "independent_rank": w / "independent-local-replay.json",
        "final_basis": w / "verified-null-kernel.json",
        "Euler_basis": w / "physical-Euler/basis.json",
        "Euler": w / "physical-Euler/sealed.json",
        "Euler_Weyl": w / "literal-Weyl-cancellation/sealed.json",
        "Euler_Weyl_rows": w / "literal-Weyl-cancellation/residual.jsonl",
        "generic_line": w / "unique-generic-line-unchanged-offshell-obstruction.json",
        "normal_factors": r / "physical-fk-corrected-77-normal-smith-20261119/sealed.json",
        "arbitrary_scale": r / "physical-fk-corrected-77-arbitrary-scale-normal-20261120/sealed.json",
    }
    z = {key: read(path) for key, path in files.items() if key != "Euler_Weyl_rows"}
    pin = {key: digest(path) for key, path in files.items()}
    with TemporaryDirectory() as tmp:
        out = Path(tmp) / "rank.json"
        subprocess.run([sys.executable, Path(__file__).with_name("replay_ordinary_null_adaptive_archive.py"),
                        family, adaptive, out], check=True)
        assert out.read_bytes() == files["independent_rank"].read_bytes()
    staged = z["independent_rank"]["Weyl_G4_and_Rarita_ranks"]
    rank = z["independent_rank"]["exact_rank"]
    assert staged == [36, 35, 1] and rank == sum(staged) == z["final_basis"]["exact_rank"]
    assert pin["adaptive_input"] == z["independent_rank"]["adaptively_measured_report_sha256"]
    assert pin["adaptive_input"] == z["Euler_basis"]["joint_input_sha256"] == z["Euler"]["joint_input_sha256"]
    final = basis(z["final_basis"]["proven_joint_kernel_basis"])
    assert len(final) + rank == 77
    assert final == basis(z["adaptive_input"]["proven_joint_kernel_basis"]) == basis(z["Euler_basis"]["vectors"])
    assert set(z["Euler"]["verified_directions"]) == set(map(str, final))
    no_source = {v["free_column"] for v in z["final_basis"]["proven_joint_kernel_basis"]
                 if v["exact_source_zero_by_linearity"]}
    assert no_source == {15, 17, 19, 21}
    (nonzero_source,) = final.keys() - no_source
    packets = ordinary / "exact-weyl/archive"
    literal_weyl = accept(files["Euler_Weyl"].parent, final[nonzero_source],
                          packets / "ordinary-p0-schedule.json", ordinary / "route.txt", packets / "tables.bin")
    assert literal_weyl["zero_Weyl"] and literal_weyl["literal_receipt_sha256"] == pin["Euler_Weyl"]
    prolong = r / "physical-fk-unchanged-descendant-prolongation-20261119"
    couplings = verify_shared_couplings(
        r / "physical-component-curvature-quotient-20261119/chart-checks.json",
        prolong / "prolongation-null-fixture.json",
        r / "physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json",
        prolong / "null-rational-maps-and-minors.json",
        prolong / "reduced-null-physical-module-verification-v2.json",
    )
    assert couplings == z["Euler"]["independent_coupling_replay"]
    for j, vector in final.items():
        physical = z["Euler"]["verified_directions"][str(j)]
        assert physical["vector"] == vector and physical["zero_Weyl"]
        assert physical["physical_curvature_in_coupled_Euler"] == [0, 0, 0]
        if j == nonzero_source:
            assert all(physical[k] == v for k, v in literal_weyl.items())
    assert not z["Euler"]["require_further_Euler_checks"]
    (line,) = z["generic_line"]["generic_kernel"]
    assert [[j, -x, -y] for j, x, y in line if j not in no_source] == final[nonzero_source]
    assert line == z["normal_factors"]["construction"]["global_ordinary_kernel_vector"] == z["arbitrary_scale"]["line"]
    assert z["arbitrary_scale"]["input_sha256"]["factors"] == pin["normal_factors"]
    witness = Fraction(z["generic_line"]["null_Rarita_literal_witness"]["coefficient"])
    assert witness == Fraction(z["arbitrary_scale"]["independent_readout"]["frame_witness_coefficient"]) == Fraction(2816, 3)
    assert not z["arbitrary_scale"]["ordinary_descent_plus_unchanged_descendant_nonzero_frame_survivor"]
    receipt = {
        "schema": "11d-frozen-77-final-null-to-physical-Euler-chain-v1",
        "inputs": pin,
        "ordinary_descent_staged_ranks_at_smooth_null": staged,
        "ordinary_descent_rank_at_smooth_null": rank,
        "kernel_verified_against_literal_coupled_Euler": final,
        "physical_Riemann_G4_Rarita_image_ranks": [0, 0, 0],
        "zero_source_trace_columns": sorted(no_source),
        "independent_Euler_rank_checks": [couplings["metric_selector_diagonal_rank_on_Rarita"],
                                         couplings["reverse_gravitino_flux_rank_on_Maxwell"]],
        "generic_ordinary_survivor_after_descent": line,
        "protected_nonzero_Rarita_witness": str(witness),
        "smooth_normal_nonzero_descended_frame_survives_with_regular_independent_scale": False,
        "scope": "Fixed corrected physical 77 family only. The ranked operator descent and coupled physical verification are separate steps. No construction of the frozen physical F or K.",
    }
    with a.output.open("x") as out:
        json.dump(receipt, out, indent=2, sort_keys=True)
        out.write("\n")


if __name__ == "__main__":
    main()
