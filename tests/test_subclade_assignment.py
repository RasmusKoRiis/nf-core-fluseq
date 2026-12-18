"""Exercise the two scripts used by the Nextflow subclade module with short artificial rules."""

import csv
import subprocess
import sys
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
NOM = "Subclade_Nomenclature_"


def write_rules(path, parent, sites):
    lines = [f"name: {path.stem}", f"parent: {parent}", "defining_mutations:"]
    for site, state in sites:
        lines.extend(["- locus: nuc", f"  position: {site}", f"  state: {state}"])
    path.write_text("\n".join(lines) + "\n")


@pytest.fixture
def run_caller(tmp_path):
    profile = tmp_path / "H3N2_HA"
    rules = profile / "subclades"
    rules.mkdir(parents=True)
    (profile / "clades").mkdir()
    write_rules(rules / "K.yml", "none", [(i, "A") for i in range(1, 44)])
    write_rules(rules / "K.3.yml", "K", [(44, "A"), (45, "C"), (46, "C")])
    (profile / "reference.fasta").write_text(">reference\n" + "A" * 43 + "GGG\n")
    subtype = tmp_path / "subtype.txt"
    subtype.write_text("H3N2\n")
    fasta = tmp_path / "sample-HA.fasta"
    raw = tmp_path / "calls.csv"
    output = tmp_path / "characterisation.csv"

    def run(sequence):
        fasta.write_text(">sample-HA\n" + sequence + "\n")
        subprocess.run(
            [
                sys.executable,
                str(ROOT / "bin/subclade_nomenclature.py"),
                "--sample-id",
                "sample",
                "--subtype-file",
                str(subtype),
                "--rules-dir",
                str(tmp_path),
                "--output",
                str(raw),
                str(fasta),
            ],
            check=True,
        )
        subprocess.run(
            [
                sys.executable,
                str(ROOT / "bin/characterise_reference_virus.py"),
                "--input",
                str(raw),
                "--subtype-file",
                str(subtype),
                "--guidelines-dir",
                str(ROOT / "assets/characterisation_guidelines"),
                "--output",
                str(output),
            ],
            check=True,
        )
        with output.open() as handle:
            return next(csv.DictReader(handle))

    return run


def test_exact_parent_keeps_partial_child_evidence(run_caller):
    row = run_caller("A" * 46)
    assert row[NOM + "Subclade"] == row[NOM + "Lineage_Path"] == "K"
    assert row[NOM + "Subclade_Match_Fraction"] == row["Characterisation_Subclade_Match_Fraction"] == "1.000"
    assert row[NOM + "Subclade_Missing_Mutations"] == row["Characterisation_Missing_Subclade_Mutations"] == "NA"
    assert row[NOM + "Closest_Subclade"] == "K.3"
    assert row[NOM + "Closest_Subclade_Match_Fraction"] == "0.957"
    assert row[NOM + "Closest_Subclade_Missing_Mutations"] == "nuc:45C(observed=A);nuc:46C(observed=A)"
    assert "nuc:44A" in row[NOM + "Unique_Mutations"].split(";")
    assert "nuc:44A" not in row[NOM + "Lineage_Key_Mutations"].split(";")
    assert row["Characterisation_Status"] == "Exact reporting category"


def test_exact_child_wins_over_exact_parent(run_caller):
    row = run_caller("A" * 44 + "CC")
    assert row[NOM + "Subclade"] == row[NOM + "Closest_Subclade"] == "K.3"
    assert row[NOM + "Subclade_Match_Fraction"] == row[NOM + "Closest_Subclade_Match_Fraction"] == "1.000"
    assert row[NOM + "Closest_Subclade_Missing_Mutations"] == "NA"


def test_partial_primary_uses_its_own_fraction_and_mismatches(run_caller):
    row = run_caller("T" + "A" * 45)
    assert row[NOM + "Subclade"] == "K"
    assert row[NOM + "Closest_Subclade"] == "K.3"
    assert row[NOM + "Subclade_Match_Fraction"] == "0.977"  # 42/43
    assert row[NOM + "Closest_Subclade_Match_Fraction"] == "0.935"  # 43/46
    assert row["Characterisation_Missing_Subclade_Mutations"] == "nuc:1A(observed=T)"
    assert row["Characterisation_Status"] == "Review - incomplete subclade call"


def test_no_matching_rule_leaves_sample_unassigned(run_caller):
    row = run_caller("N" * 46)
    assert row[NOM + "Subclade"] == "Unassigned"
    assert row[NOM + "Closest_Subclade"] == row[NOM + "Subclade_Match_Fraction"] == "NA"
    assert row["Characterisation_Status"] == "Unassigned"
