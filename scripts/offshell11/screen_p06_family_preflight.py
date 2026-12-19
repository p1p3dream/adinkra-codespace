#!/usr/bin/env python3
"""Exact arithmetic gate for declared finite generic 11D family quotients.

This does not certify the declared generic ranks or a complete family basis.
"""

import argparse
import hashlib
import json
from pathlib import Path


REQUIRED_HYPOTHESES = (
    "finite_generic_quotient",
    "strict_full_charge_closure",
    "nondegenerate_generic_translation_bilinear",
    "complexified_generic_fiber",
)
REQUIRED_CONTRACT = (
    "base_ring_and_real_structure",
    "field_representations",
    "gauge_representations",
    "constraint_representations",
    "gauge_map_and_reducibility",
    "constraint_map_and_TG_witness",
    "generic_rank_certificates",
    "old_class_retention_map",
    "operator_degree_bounds",
    "frozen_and_variable_laws",
    "intertwiner_completeness_certificate",
    "field_redefinition_equivalences",
    "normalization_branches",
)
MIN_GRADED_PARITY = 32768


def contract_arithmetic(contract, counts):
    reps = contract["field_representations"]
    ranks = contract["generic_rank_certificates"]
    raw_from_reps = {
        "bosons": sum(r["dimension"] * r["multiplicity"] for r in reps if r["parity"] == "boson"),
        "fermions": sum(r["dimension"] * r["multiplicity"] for r in reps if r["parity"] == "fermion"),
    }
    raw_declared = {"bosons": ranks["raw_bosons"], "fermions": ranks["raw_fermions"]}
    quotient_from_ranks = {
        parity: ranks[f"raw_{parity}"] - ranks[f"constraint_rank_{parity}"] - ranks[f"gauge_rank_{parity}"]
        for parity in ("bosons", "fermions")
    }
    return {
        "raw_representation_counts": raw_from_reps,
        "raw_rank_declarations": raw_declared,
        "quotient_from_declared_ranks": quotient_from_ranks,
        "raw_counts_match": raw_from_reps == raw_declared,
        "quotient_counts_match": quotient_from_ranks == counts,
        "nonnegative_quotient": all(x >= 0 for x in quotient_from_ranks.values()),
    }


def screen(fixture):
    hypotheses = fixture["hypotheses"]
    counts = fixture["declared_generic_quotient"]
    bosons = counts["bosons"]
    fermions = counts["fermions"]
    if not all(type(x) is int and x >= 0 for x in (bosons, fermions)):
        raise ValueError("generic quotient counts must be nonnegative integers")
    if not all(type(hypotheses[k]) is bool for k in REQUIRED_HYPOTHESES):
        raise ValueError("all gate hypotheses must be explicit booleans")
    charges = fixture["manifest_supercharges"]
    if type(charges) is not int or charges < 1:
        raise ValueError("manifest_supercharges must be a positive integer")

    source_rank_evidence = fixture.get("source_rank_evidence")
    source_rank_arithmetic = None
    if source_rank_evidence is not None:
        source_rank = source_rank_evidence["constrained_source_rank"]
        kernel_rank = source_rank_evidence["kernel_of_image_map_rank"]
        if not all(type(x) is int and x >= 0 for x in (source_rank, kernel_rank)):
            raise ValueError("source rank evidence must contain nonnegative integers")
        source_rank_arithmetic = {
            "source_minus_kernel": source_rank - kernel_rank,
            "matches_declared_quotient_total": source_rank - kernel_rank == bosons + fermions,
            "nonnegative_image_rank": source_rank >= kernel_rank,
        }

    applicable = charges == 32 and all(hypotheses[k] for k in REQUIRED_HYPOTHESES)
    remainders = {"bosons": bosons % MIN_GRADED_PARITY, "fermions": fermions % MIN_GRADED_PARITY}
    deficits = {
        "bosons": (-bosons) % MIN_GRADED_PARITY,
        "fermions": (-fermions) % MIN_GRADED_PARITY,
    }
    size_pass = applicable and bosons > 0 and fermions > 0 and not any(remainders.values())
    supplied = fixture.get("family_contract", {})
    missing = [key for key in REQUIRED_CONTRACT if key not in supplied]
    arithmetic = None
    if not missing:
        try:
            arithmetic = contract_arithmetic(supplied, counts)
        except (KeyError, TypeError, ValueError) as exc:
            arithmetic = {"error": f"{type(exc).__name__}: {exc}"}
    if applicable and not size_pass:
        disposition = "excluded_under_declared_full32_hypotheses"
    elif not applicable:
        disposition = "full32_clifford_gate_not_applicable"
    elif source_rank_arithmetic is not None and not all((source_rank_arithmetic["matches_declared_quotient_total"], source_rank_arithmetic["nonnegative_image_rank"])):
        disposition = "declared_source_rank_arithmetic_failed"
    elif missing:
        disposition = "size_pass_only_contract_incomplete"
    elif "error" in arithmetic:
        disposition = "size_pass_contract_malformed"
    elif not (arithmetic["raw_counts_match"] and arithmetic["quotient_counts_match"] and arithmetic["nonnegative_quotient"]):
        disposition = "size_pass_contract_arithmetic_failed"
    else:
        disposition = "size_pass_contract_fields_present_not_certified"

    return {
        "schema": "off11-p06-preflight-v1",
        "family_id": fixture["family_id"],
        "hypothetical_promotion": fixture.get("hypothetical_promotion", False),
        "count_provenance": fixture["count_provenance"],
        "manifest_supercharges": charges,
        "hypotheses": hypotheses,
        "declared_generic_quotient": counts,
        "source_rank_arithmetic": source_rank_arithmetic,
        "full32_gate_applicable": applicable,
        "required_parity_multiple": MIN_GRADED_PARITY if applicable else None,
        "parity_remainders": remainders if applicable else None,
        "minimum_additional_effective_classes_if_retained": deficits if applicable else None,
        "size_gate_pass": size_pass if applicable else None,
        "missing_complete_family_contract_fields": missing,
        "contract_arithmetic": arithmetic,
        "disposition": disposition,
        "boundary": "Arithmetic necessary condition on declared generic quotient counts only; no rank, map, closure, action, or physical-spectrum certificate.",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("fixture", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    fixture = json.loads(args.fixture.read_text())
    result = screen(fixture)
    if args.self_test:
        partial = json.loads(json.dumps(fixture))
        partial["manifest_supercharges"] = 4
        assert screen(partial)["disposition"] == "full32_clifford_gate_not_applicable"
        full_block = json.loads(json.dumps(fixture))
        full_block["declared_generic_quotient"] = {"bosons": 32768, "fermions": 32768}
        full_block.pop("source_rank_evidence", None)
        assert screen(full_block)["disposition"] == "size_pass_only_contract_incomplete"
        arithmetic_control = json.loads(json.dumps(full_block))
        arithmetic_control["family_contract"] = {key: {} for key in REQUIRED_CONTRACT}
        arithmetic_control["family_contract"]["field_representations"] = [
            {"parity": "boson", "dimension": 32768, "multiplicity": 1},
            {"parity": "fermion", "dimension": 32768, "multiplicity": 1},
        ]
        arithmetic_control["family_contract"]["generic_rank_certificates"] = {
            "raw_bosons": 32768,
            "raw_fermions": 32768,
            "constraint_rank_bosons": 0,
            "constraint_rank_fermions": 0,
            "gauge_rank_bosons": 0,
            "gauge_rank_fermions": 0,
        }
        assert screen(arithmetic_control)["disposition"] == "size_pass_contract_fields_present_not_certified"
        arithmetic_control["family_contract"]["generic_rank_certificates"]["raw_bosons"] += 1
        assert screen(arithmetic_control)["disposition"] == "size_pass_contract_arithmetic_failed"
        tests = {
            "four_charge_control_skips_full32_gate": True,
            "minimal_full32_block_passes_size_but_not_contract": True,
            "synthetic_complete_arithmetic_passes_without_certification": True,
            "synthetic_rank_mutation_detected": True,
        }
        if fixture.get("hypothetical_promotion"):
            assert result["disposition"] == "excluded_under_declared_full32_hypotheses"
            tests["published_unchanged_promotion_excluded"] = True
        if source_rank_evidence := fixture.get("source_rank_evidence"):
            assert result["disposition"] == "size_pass_only_contract_incomplete"
            mutated = json.loads(json.dumps(fixture))
            mutated["source_rank_evidence"]["kernel_of_image_map_rank"] = source_rank_evidence["kernel_of_image_map_rank"] + 1
            assert screen(mutated)["disposition"] == "declared_source_rank_arithmetic_failed"
            tests["source_rank_mutation_detected"] = True
        result["self_test"] = tests
    encoded = (json.dumps(result, indent=2, sort_keys=True) + "\n").encode()
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_bytes(encoded)
    print(encoded.decode(), end="")
    print("receipt_sha256", hashlib.sha256(encoded).hexdigest())


if __name__ == "__main__":
    main()
