"""Check the exported circular pYL models independently of the assembler."""
import csv
from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Restriction import BsaI

BASE = Path(__file__).resolve().parents[1] / "results" / "09_crispr" / "coknock_4cassette"


def rows(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_public_pyl_models():
    out = BASE / "reference_assembly"
    if not (out / "reference_models.gb").exists():
        pytest.skip("Public pYL reference models have not been generated")
    models = SeqIO.to_dict(SeqIO.parse(out / "reference_models.gb", "genbank"))
    fasta = SeqIO.to_dict(SeqIO.parse(out / "reference_models.fasta", "fasta"))
    summary = {r["model"]: r for r in rows(out / "assembly_summary.tsv")}
    plan = rows(BASE / "iteration2" / "vector_plan.tsv")
    assert set(models) == set(fasta) == set(summary) == {
        "COK01_H", "COK01_B", "COK02_H", "COK02_B",
    }
    for key, model in models.items():
        vid, backbone = key.split("_")
        report = summary[key]
        assert model.seq == fasta[key].seq
        assert model.annotations["topology"] == "circular"
        assert BsaI.search(model.seq, linear=False) == []
        assert len(model) == int(report["total_bp"])
        assert len(model) == sum(int(report[k]) for k in ("backbone_bp", "insert_bp")) - int(report["removed_bp"])
        proteins = {p for ft in model.features for p in ft.qualifiers.get("product", [])}
        assert "Cas9" in proteins and not any("ccdb" in p.lower() for p in proteins)
        assert {"H": "hygromycin phosphotransferase", "B": "phosphinothricin N-acetyltransferase"}[backbone] in proteins
        guides = {ft.qualifiers["label"][0]: ft for ft in model.features
                  if ft.qualifiers.get("label", [""])[0].endswith("_spacer")}
        assert len(guides) == 4
        for row in (r for r in plan if r["vector_id"] == vid):
            label = f"{row['cassette']}_{row['promoter']}_{row['candidate']}_spacer"
            ft = guides[label]
            assert ft.location.strand == -1
            spacer = row["protospacer"]
            start = "A" if row["promoter"] == "OsU3" else "G"
            expected = spacer if spacer.startswith(start) else start + spacer
            assert str(ft.extract(model.seq)) == expected
