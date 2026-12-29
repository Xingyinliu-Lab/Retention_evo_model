#!/usr/bin/env python3
"""Validate packaged five-model and coexist-gl assets."""

from __future__ import annotations

import csv
import json
from pathlib import Path

from Bio import Phylo


ROOT = Path(__file__).resolve().parents[1]
def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def tree_tips(path: Path) -> set[str]:
    return {str(t.name) for t in Phylo.read(str(path), "newick").get_terminals()}


def check_five_model() -> tuple[list[str], dict[str, object]]:
    root = ROOT / "five_model/cases/general_og_33"
    required_ard_code = [
        ROOT / "five_model/engine/ard_transition_contribution/decompose_six_tree_composition_corrected_ARD.py",
        ROOT / "five_model/engine/ard_transition_contribution/compute_ard_contribution_one_case.py",
        ROOT / "five_model/cases/actin_dalp_calp/ARD_transition_contribution/code/decompose_composition_corrected_ARD.py",
        ROOT / "five_model/cases/actin_mreb_alp/code/analyze_pvalues_and_ard_contributions.py",
        ROOT / "five_model/cases/actin_mreb_alp/code/analyze_source_branch_ard_contributions.py",
        ROOT / "five_model/cases/actin_within_calp/code/run_source_branch_length_validation.py",
    ]
    assert all(path.is_file() for path in required_ard_code)
    one_case_ard_code = required_ard_code[1].read_text(encoding="utf-8")
    assert '--branch-scale' in one_case_ard_code
    assert 'source_branch_lengths' in one_case_ard_code
    assert 'expm(generator * length)' in one_case_ard_code
    dalp_ard = ROOT / "five_model/cases/actin_dalp_calp/ARD_transition_contribution/output"
    assert len(read_tsv(dalp_ard / "ARD_transition_contribution_summary_composition_corrected.tsv")) == 12
    assert (dalp_ard / "ARD_transition_contribution_composition_corrected_audit.json").is_file()
    cases = sorted((root / "cases").glob("archaea1338__OG*"))
    assert len(cases) == 33, len(cases)
    ids = [case.name.split("__", 1)[1] for case in cases]
    for case in cases:
        states = read_tsv(case / "input/host_states.tsv")
        hosts = {row["host_id"] for row in states}
        assert hosts == tree_tips(case / "input/species_tree.nwk"), case.name
        unit = read_tsv(case / "results/five_model_fit_GTDB.tsv")
        source = read_tsv(case / "results/source_branch_length_validation/five_model_fit_GTDB_source_branch_lengths.tsv")
        assert len(unit) == 5 and len(source) == 5, case.name
        assert len(read_tsv(case / "results/ARD_transition_contribution_GTDB.tsv")) == 1, case.name
        assert len(read_tsv(case / "results/source_branch_length_validation/ARD_contribution_GTDB_source_branch_lengths.tsv")) == 1, case.name

    rows = read_tsv(root / "FINAL33_CLASSIFICATION.tsv")
    assert len(rows) == 66, len(rows)
    by_id: dict[str, set[str]] = {}
    for row in rows:
        by_id.setdefault(row["og_id"], set()).add(row["final_class"])
    assert set(by_id) == set(ids)
    assert all(len(values) == 1 for values in by_id.values())
    return ids, {
        "cases": 33,
        "unit_fits": 33,
        "source_fits": 33,
        "host_tree_closure": 33,
        "ARD_transition_contribution_code": "present",
        "actin_six_tree_ARD_histories": 12,
    }


def check_coexist(expected_ids: list[str]) -> dict[str, object]:
    root = ROOT / "coexist_gl/cases/general_og_33"
    cases = sorted((root / "cases").glob("archaea1338__OG*"))
    assert len(cases) == 33, len(cases)
    rows: list[dict[str, object]] = []
    for case in cases:
        og = case.name.split("__", 1)[1]
        config = (case / "input/family.yaml").read_text(encoding="utf-8")
        assert "schema_version: coexist_gl_family_v2" in config, case.name
        genes = read_tsv(case / "input/genes.tsv")
        included = [row for row in genes if row["include"] == "1"]
        gene_ids = {row["gene_id"] for row in included}
        hosts = {row["host_id"] for row in included}
        assert gene_ids == tree_tips(case / "input/gene_tree.nwk"), case.name
        assert hosts == tree_tips(case / "input/species_tree.nwk"), case.name
        summary = json.loads((case / "results/summary.json").read_text(encoding="utf-8"))
        assert summary["status"] == "COMPLETE", case.name
        assert summary["contract_version"] == "coexist_gl_v2_no_ale_unit_edge", case.name
        fit = summary["fit"]
        app = summary["applicability"]
        rows.append({
            "case_id": case.name,
            "og_id": og,
            "contract_version": summary["contract_version"],
            "software_version": summary["software_version"],
            "n_genes": len(included),
            "n_hosts": len(hosts),
            "n_single": app["n_single"],
            "n_coexist": app["n_coexist"],
            "p_cluster": summary["clustering"]["p_cluster"],
            "r_hat": fit["free"]["r"],
            "delta_log_likelihood": fit["delta_log_likelihood"],
            "p_persistence_one_sided": fit["p_persistence_one_sided"],
            "fit_status": fit["status"],
            "closure": "PASS",
        })
    assert {row["og_id"] for row in rows} == set(expected_ids)
    actin = ROOT / "coexist_gl/cases/actin_dalp_calp"
    actin_config = (actin / "input/family.yaml").read_text(encoding="utf-8")
    assert "schema_version: coexist_gl_family_v2" in actin_config
    actin_genes = [row for row in read_tsv(actin / "input/genes.tsv") if row["include"] == "1"]
    assert {row["gene_id"] for row in actin_genes} == tree_tips(actin / "input/gene_tree.nwk")
    assert {row["host_id"] for row in actin_genes} == tree_tips(actin / "input/species_tree.nwk")
    actin_summary = json.loads((actin / "results/summary.json").read_text(encoding="utf-8"))
    assert actin_summary["status"] == "COMPLETE"
    assert actin_summary["contract_version"] == "coexist_gl_v2_no_ale_unit_edge"
    return {
        "general_OG_cases": 33,
        "actin_cases": 1,
        "complete": 34,
        "schema_v2": 34,
        "gene_mapping_closure": 34,
        "host_tree_closure": 34,
    }


def main() -> None:
    banned = [p for p in ROOT.rglob("*") if any(token in p.as_posix().lower() for token in ("__pycache__", "automated1", "graphify-out"))]
    assert not banned, [str(p) for p in banned[:10]]
    ids, five = check_five_model()
    coexist = check_coexist(ids)
    audit = {
        "status": "PASS",
        "five_model": five,
        "coexist_gl": coexist,
        "coexist_contract": "coexist_gl_v2_no_ale_unit_edge",
        "coexist_schema": "coexist_gl_family_v2",
        "software_release": "0.1.0",
    }
    print(json.dumps(audit))


if __name__ == "__main__":
    main()
