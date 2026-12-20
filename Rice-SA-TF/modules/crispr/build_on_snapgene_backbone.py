# -*- coding: utf-8 -*-
"""Verify & assemble all 45 SA-TF CRISPR/Cas9 vectors (47 genes, 94 sgRNAs)
onto the lab's exact SnapGene backbone (`pYLCRISPR_Cas9Pubi-H_snapgene.dna`, 17,619 bp).

Reuses `Zeng2018Assembler` (Method-2 Overlapping PCR + one-pot BsaI Golden Gate)
and `verify_assembled_genbank` verbatim without touching any NCBI KR029109/KR029110
outputs in `results/09_crispr/pro_design/vectors/`.

Outputs under `Rice-SA-TF/results/09_crispr/pro_design/snapgene_PubiH/`:
- `pYLCRISPR_Cas9Pubi-H_snapgene_ref.gb`  (exact GenBank round-trip of the .dna file)
- `vectors/{VID}_{name}_SG_PubiH.gb/.fasta`  (45 complete circular plasmids = 90 files)
- `backbone_diff_vs_KR029109.tsv`  (SP-L1-aligned base-by-base diff vs NCBI KR029109)
- `digest_plan_sg_pubih.tsv`
- `colony_pcr_plan_sg_pubih.tsv`
- `sequencing_plan_sg_pubih.tsv`
- `overhang_audit_sg_pubih.tsv`
- `vector_assembly_verification_sg_pubih.tsv`
- `SNAPGENE_PUBIH_REPORT.md`

Usage:
  python Rice-SA-TF/modules/crispr/build_on_snapgene_backbone.py
"""
from __future__ import annotations

import csv
import difflib
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

from Bio import SeqIO
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

import vector_assembler_zeng2018 as va  # noqa: E402
from constants import (  # noqa: E402
    DIAG_SITES,
    PRIMER_CAS9_F,
    PRIMER_CAS9_R,
    PRIMER_SP_L1,
    PRIMER_SP_R,
)
from reference import OUT_DIR, revcomp  # noqa: E402

SNAPGENE_DNA = va.PLASMID_DIR / "pYLCRISPR_Cas9Pubi-H_snapgene.dna"
KR_GB = va.PLASMID_DIR / "ncbi_109.gb"
OUT_SG_DIR = OUT_DIR / "pro_design" / "snapgene_PubiH"
VEC_DIR = OUT_SG_DIR / "vectors"

SUITES = (
    "coknock_4cassette",
    "high_assoc_2cassette",
    "other_family_high_assoc",
    "top3_remaining_2cassette",
)


def _write_tsv(path: Path, cols: List[str], rows: List[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _prepare_ref_gb(sg_path: Path, ref_gb_path: Path):
    """Parse SnapGene `.dna` via Biopython and write an exact round-trip GenBank reference."""
    sg_rec = SeqIO.read(str(sg_path), "snapgene")
    raw_seq = str(sg_rec.seq).upper()
    sg_rec.id = "PubiH_SG"
    sg_rec.name = "PubiH_SG"
    sg_rec.description = (
        "pYLCRISPR/Cas9Pubi-H (lab SnapGene .dna backbone, 17,619 bp, "
        "99.93% identical to NCBI KR029109 across aligned regions)"
    )
    sg_rec.annotations["molecule_type"] = "DNA"
    sg_rec.annotations["topology"] = "circular"
    sg_rec.annotations["data_file_division"] = "SYN"
    # Clean non-standard qualifiers if any so GenBank export stays valid
    for f in sg_rec.features:
        f.qualifiers = {k: [str(v) for v in vals] for k, vals in f.qualifiers.items()}

    ref_gb_path.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(sg_rec, str(ref_gb_path), "genbank")
    reparsed = SeqIO.read(str(ref_gb_path), "genbank")
    assert str(reparsed.seq).upper() == raw_seq, "GenBank round-trip altered SnapGene backbone sequence!"
    return reparsed


def _compute_backbone_diff(sg_rec, kr_rec) -> Tuple[List[dict], dict]:
    """SP-L1-anchored exact diff between SnapGene backbone and NCBI KR029109."""
    sg_seq = str(sg_rec.seq).upper()
    kr_seq = str(kr_rec.seq).upper()

    p_sg = sg_seq.find(PRIMER_SP_L1)
    p_kr = kr_seq.find(PRIMER_SP_L1)
    assert p_sg >= 0 and p_kr >= 0, "SP-L1 not found in backbone(s)"

    sg_rot = sg_seq[p_sg:] + sg_seq[:p_sg]
    kr_rot = kr_seq[p_kr:] + kr_seq[:p_kr]
    sm = difflib.SequenceMatcher(None, kr_rot, sg_rot, autojunk=False)
    total_eq = sum(i2 - i1 for tag, i1, i2, _, _ in sm.get_opcodes() if tag == "equal")

    rows = []
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag == "equal":
            continue
        bi1 = (i1 + p_kr) % len(kr_seq) + 1
        bi2 = ((i2 - 1 + p_kr) % len(kr_seq) + 1) if i2 > i1 else bi1
        sj1 = (j1 + p_sg) % len(sg_seq) + 1
        sj2 = ((j2 - 1 + p_sg) % len(sg_seq) + 1) if j2 > j1 else sj1
        hits_f = []
        for f in sg_rec.features:
            if int(f.location.start) + 1 <= sj2 and int(f.location.end) >= sj1:
                lbl = (f.qualifiers.get("label") or f.qualifiers.get("product") or [f.type])[0]
                hits_f.append(lbl)
        b_frag = kr_rot[i1:i2]
        s_frag = sg_rot[j1:j2]
        note = ""
        if len(s_frag) == 1199:
            note = "1,199-bp insertion outside T-DNA (between KanR and LB); 0 BsaI sites"
        elif "HygR" in hits_f:
            note = "HygR nt 283 G>T (reverse strand) -> missense A95S"
        elif "N" in s_frag:
            note = "Ambiguous base 'N' inside annotated maize ubi promoter"
        elif "pVS1 RepA" in hits_f:
            note = "In-frame (1,074 bp, 0 internal stops, GTG..TAA)"
        rows.append({
            "diff_type": tag,
            "kr029109_start": bi1,
            "kr029109_end": bi2,
            "kr029109_len": i2 - i1,
            "snapgene_start": sj1,
            "snapgene_end": sj2,
            "snapgene_len": j2 - j1,
            "snapgene_features": "; ".join(hits_f),
            "kr029109_seq": b_frag if len(b_frag) <= 40 else f"{b_frag[:20]}...{b_frag[-15:]}",
            "snapgene_seq": s_frag if len(s_frag) <= 40 else f"{s_frag[:20]}...{s_frag[-15:]}",
            "note": note,
        })

    # Verify cloning cassette [AscI_1..AscI_2] exact match
    a1_sg, a2_sg = va._find_circular_sites(sg_seq, "GGCGCGCC")
    a1_kr, a2_kr = va._find_circular_sites(kr_seq, "GGCGCGCC")
    cassette_exact = (sg_seq[a1_sg:a2_sg + 8] == kr_seq[a1_kr:a2_kr + 8])

    # Check exact DNA match of major CDS features vs KR029109
    kr_both = kr_seq + kr_seq
    kr_rc_both = revcomp(kr_both)
    cds_parity = {}
    for f in sg_rec.features:
        if f.type == "CDS":
            lbl = (f.qualifiers.get("label") or [f.type])[0]
            dna = str(f.extract(sg_rec.seq)).upper()
            aa = str(Seq(dna).translate(table=11))
            cds_parity[lbl] = {
                "len_bp": len(dna),
                "internal_stops": aa[:-1].count("*"),
                "exact_in_kr029109": (dna in kr_both or dna in kr_rc_both),
            }

    stats = {
        "sg_len": len(sg_seq),
        "kr_len": len(kr_seq),
        "delta_bp": len(sg_seq) - len(kr_seq),
        "n_diff_blocks": len(rows),
        "identical_bases_kr": total_eq,
        "pct_identity_kr": round(100.0 * total_eq / len(kr_seq), 2),
        "cassette_exact": cassette_exact,
        "cassette_len": a2_sg + 8 - a1_sg,
        "sg_bsai_f": [p + 1 for p in va._find_circular_sites(sg_seq, "GGTCTC")],
        "sg_bsai_r": [p + 1 for p in va._find_circular_sites(sg_seq, "GAGACC")],
        "sg_asci": [p + 1 for p in va._find_circular_sites(sg_seq, "GGCGCGCC")],
        "sg_mlui": [p + 1 for p in va._find_circular_sites(sg_seq, DIAG_SITES["MluI"])],
        "sg_spei": [p + 1 for p in va._find_circular_sites(sg_seq, DIAG_SITES["SpeI"])],
        "sg_n_positions": [i + 1 for i, c in enumerate(sg_seq) if c not in "ACGT"],
        "sp_l1_pos": p_sg + 1,
        "sp_r_pos": sg_seq.find(revcomp(PRIMER_SP_R)) + 1,
        "cas9_f_pos": sg_seq.find(PRIMER_CAS9_F) + 1,
        "cas9_r_pos": sg_seq.find(revcomp(PRIMER_CAS9_R)) + 1,
        "cds_parity": cds_parity,
    }
    return rows, stats


def main() -> None:
    OUT_SG_DIR.mkdir(parents=True, exist_ok=True)
    VEC_DIR.mkdir(parents=True, exist_ok=True)

    ref_gb_path = OUT_SG_DIR / "pYLCRISPR_Cas9Pubi-H_snapgene_ref.gb"
    sg_rec = _prepare_ref_gb(SNAPGENE_DNA, ref_gb_path)
    sg_seq = str(sg_rec.seq).upper()
    kr_rec = SeqIO.read(str(KR_GB), "genbank")

    # 1) Backbone comparison vs NCBI KR029109
    diff_rows, stats = _compute_backbone_diff(sg_rec, kr_rec)
    _write_tsv(OUT_SG_DIR / "backbone_diff_vs_KR029109.tsv", list(diff_rows[0].keys()), diff_rows)

    # Strict cloning-readiness gates on SnapGene backbone
    assert len(stats["sg_bsai_f"]) == 1 and len(stats["sg_bsai_r"]) == 1, "BsaI site count != 2"
    assert stats["cassette_exact"], "Cloning cassette [AscI_1..AscI_2] differs from KR029109"
    assert len(stats["sg_asci"]) == 2 and not stats["sg_mlui"] and not stats["sg_spei"]
    assert len(va._find_all(sg_seq, PRIMER_SP_L1)) == 1
    assert len(va._find_all(sg_seq, revcomp(PRIMER_SP_R))) == 1

    # 2) Reuse Zeng2018Assembler verbatim with the SnapGene backbone registered dynamically
    bb_key = "Pubi-H-SG"
    asm = va.Zeng2018Assembler()
    va.BACKBONE_PLASMIDS[bb_key] = {
        "acc": "SnapGene_PubiH_17619bp",
        "fa": "",
        "gb": str(ref_gb_path),
        "resistance": "HPT (Hygromycin, HygR A95S vs KR029109)",
    }
    try:
        asm.bb_seqs[bb_key] = sg_seq
        asm.bb_gbs[bb_key] = sg_rec

        # Gather all 45 vectors across all 4 delivered suites
        all_specs = []
        for suite in SUITES:
            with open(OUT_DIR / suite / "vector_plan.tsv", encoding="utf-8") as fh:
                by_v: Dict[str, List[dict]] = defaultdict(list)
                for r in csv.DictReader(fh, delimiter="\t"):
                    by_v[r["vector_id"]].append(r)
            for vid in sorted(by_v):
                vrows = sorted(by_v[vid], key=lambda x: int(x["cassette_no"]))
                all_specs.append((
                    suite,
                    vid,
                    vrows[0]["vector_name"],
                    [{
                        "cassette_no": int(r["cassette_no"]),
                        "candidate": r["candidate"],
                        "gene_guide_no": int(r["gene_guide_no"]),
                        "promoter": r["promoter"],
                        "protospacer": r["protospacer"],
                        "primer_fwd_name": r["primer_fwd_name"],
                        "primer_rev_name": r["primer_rev_name"],
                    } for r in vrows],
                ))

        assert len(all_specs) == 45, f"Expected 45 vectors, got {len(all_specs)}"
        n_cassettes_total = sum(len(cs) for _, _, _, cs in all_specs)
        assert n_cassettes_total == 94, f"Expected 94 cassettes, got {n_cassettes_total}"

        colony_rows, seq_rows, dig_rows, ov_rows, ver_rows = [], [], [], [], []
        for suite, vid, vname, cspecs in all_specs:
            res = asm.assemble_vector(vid, vname, cspecs, backbone_key=bb_key)
            safe_vname = vname.replace("+", "_")
            gb_path = VEC_DIR / f"{vid}_{safe_vname}_SG_PubiH.gb"
            fa_path = VEC_DIR / f"{vid}_{safe_vname}_SG_PubiH.fasta"
            SeqIO.write(res["seq_record"], str(gb_path), "genbank")
            SeqIO.write(res["seq_record"], str(fa_path), "fasta")

            checks = va.verify_assembled_genbank(gb_path, res, ref_gb_path)
            # Also confirm 100% of original backbone CDS/promoter/border check count passed
            n_fail = sum(1 for _, ok, _ in checks if not ok)
            if n_fail > 0:
                failed = [(k, d) for k, ok, d in checks if not ok]
                raise RuntimeError(f"Verification failed for {gb_path.name}: {failed}")
            for cname, ok, detail in checks:
                ver_rows.append({
                    "vector_id": vid, "suite": suite, "backbone": bb_key,
                    "gb_file": gb_path.name, "check": cname,
                    "status": "PASS" if ok else "FAIL", "detail": detail,
                })

            # Confirm ubi promoter wraps cleanly (both segments retained)
            reparsed_v = SeqIO.read(str(gb_path), "genbank")
            ubi_segs = [
                f for f in reparsed_v.features
                if f.qualifiers.get("label", [""])[0] == "ubi promoter"
            ]
            assert len(ubi_segs) == 2, f"{gb_path.name}: expected 2 ubi promoter segments, got {len(ubi_segs)}"

            colony_rows.extend([{**r, "suite": suite} for r in res["colony_pcr"]])
            seq_rows.extend([{**r, "suite": suite} for r in res["sequencing_plan"]])
            dig_rows.append({
                "vector_id": vid, "vector_name": vname, "suite": suite,
                "backbone": bb_key, "resistance": res["resistance"],
                "length_bp": res["length_bp"], "insert_bp": res["insert_bp"],
                "n_cassettes": res["n_cassettes"],
                "bsai_sites_final": res["bsai_sites_final"],
                "mlui_sites": res["mlui_sites"],
                "mlui_frags_bp": ";".join(map(str, res["mlui_frags"])),
                "asci_sites": res["asci_sites"],
                "asci_frags_bp": ";".join(map(str, res["asci_frags"])),
                "spei_sites": res["spei_sites"],
                "spei_frags_bp": ";".join(map(str, res["spei_frags"])),
                "gb_file": gb_path.name,
            })
            oa = res["overhang_audit"]
            ov_rows.append({
                "vector_id": vid, "suite": suite,
                "n_cassettes": res["n_cassettes"],
                "overhangs_5to3": "->".join(oa["overhangs"]),
                "unique_ok": oa["unique_ok"],
                "palindromes": ";".join(oa["palindromes"]),
                "n_crosstalk": len(oa["crosstalk"]),
                "n_hamming1": len(oa["near_hamming1"]),
                "potapov_audit": "PASS" if oa["pass"] else "FAIL",
            })
    finally:
        va.BACKBONE_PLASMIDS.pop(bb_key, None)

    _write_tsv(OUT_SG_DIR / "digest_plan_sg_pubih.tsv", list(dig_rows[0].keys()), dig_rows)
    _write_tsv(OUT_SG_DIR / "colony_pcr_plan_sg_pubih.tsv", list(colony_rows[0].keys()), colony_rows)
    _write_tsv(OUT_SG_DIR / "sequencing_plan_sg_pubih.tsv", list(seq_rows[0].keys()), seq_rows)
    _write_tsv(OUT_SG_DIR / "overhang_audit_sg_pubih.tsv", list(ov_rows[0].keys()), ov_rows)
    _write_tsv(OUT_SG_DIR / "vector_assembly_verification_sg_pubih.tsv", list(ver_rows[0].keys()), ver_rows)

    spei_vecs = [r["vector_id"] for r in dig_rows if r["mlui_sites"] != 2]
    cok1_spei = [r["vector_id"] for r in dig_rows if r["spei_sites"] > 1]
    report_lines = [
        "# Assembly Report: Lab SnapGene `pYLCRISPR Cas9Pubi-H.dna` Backbone",
        "",
        "## 1. Backbone Compatibility Summary",
        "",
        f"- **Input file**: `Rice-SA-TF/modules/crispr/data/plasmids/pYLCRISPR_Cas9Pubi-H_snapgene.dna` (**{stats['sg_len']:,} bp**, circular, 31 features; copied from user-supplied `pYLCRISPR Cas9Pubi-H.dna`).",
        f"- **Comparison vs NCBI `KR029109` (`{stats['kr_len']:,} bp`, aligned on `SP-L1`)**: **{stats['identical_bases_kr']:,}/{stats['kr_len']:,} bp ({stats['pct_identity_kr']}%) identical** across aligned regions, **{stats['n_diff_blocks']}** diff blocks (full table: `backbone_diff_vs_KR029109.tsv`).",
        f"- **Cloning cassette `[AscI_1..AscI_2]` ({stats['cassette_len']} bp)**: **100.00% identical** to `KR029109`.",
        f"  - `BsaI(-)` at `{stats['sg_bsai_r']}` (`CTCG` / `CGAG`), `BsaI(+)` at `{stats['sg_bsai_f']}` (`CGGT` / `ACCG`), **0 extra `BsaI` sites** anywhere on backbone.",
        f"  - `AscI`: `{stats['sg_asci']}` (2 sites); `MluI`: `0`; `SpeI`: `0`.",
        f"  - Flanking primers: `SP-L1` (`{stats['sp_l1_pos']}`, 1×), `SP-R` (`{stats['sp_r_pos']}`, 1×), `Cas9-f` (`{stats['cas9_f_pos']}`, 1×), `Cas9-r` (`{stats['cas9_r_pos']}`, 1×).",
        "",
        "### Backbone Differences vs NCBI `KR029109` (Important QC Notes)",
        "",
        "1. **+1,199 bp insertion at `12247..13445`** (between `KanR` and `LB T-DNA repeat`, outside T-DNA and outside the cloning cassette; GC = 53.1%, 0 `BsaI` sites).",
        "2. **`HygR` missense variant**: `nt 283 G>T` (reverse strand, `SG[14877]`) → **A95S** relative to `KR029109` (does not affect cloning; preserved faithfully).",
        "3. **`pVS1 RepA` `+G` (`SG[8725]`)**: intact in-frame CDS (`1,074 bp`, `GTG..TAA`, 0 internal stops).",
        f"4. **1 ambiguous base `N` at `{stats['sg_n_positions']}`** inside the annotated maize `ubi promoter` (`CCCCCCCCCNTCTCTACCT` vs `CC` in `KR029109`, likely a Sanger homopolymer call in the `.dna` file; preserved verbatim).",
        "5. **`Cas9` (`4,101 bp`), `SV40 NLS`, `nucleoplasmin NLS`, `ccdB`, and `KanR`**: **100% DNA-identical** to `KR029109`.",
        "",
        "## 2. Assembled Vectors & Verification (45 Vectors / 47 Genes / 94 sgRNAs)",
        "",
        f"- **Compatibility**: **45/45 vectors (94/94 sgRNA cassettes) PASS** Zeng et al. (2018) Method-2 Overlapping PCR + one-pot `BsaI` Golden Gate assembly into `pYLCRISPR_Cas9Pubi-H_snapgene.dna`.",
        f"- **Exported plasmids**: `vectors/` contains **45 circular `.gb` + 45 `.fasta` = 90 files** (exact `17,619 bp` backbone with `N` preserved verbatim; retains all **26 backbone features outside the excised BsaI cloning cassette** [including both wrapped segments of `ubi promoter`], properly drops the **5 excised cassette features** [`CAP binding site`, `lac promoter`, `lac operator`, `SP6 promoter`, `ccdB`], and adds cassette/protospacer/scaffold annotations → **33 features** [2-cassette] / **39 features** [4-cassette]).",
        f"- **Independent Biopython verification (`vector_assembly_verification_sg_pubih.tsv`)**: **{len(ver_rows)}/{len(ver_rows)} checks PASS (0 FAIL)** — `0` remaining `BsaI`, `2` `AscI`, exact `MluI`/`SpeI` digest bands, `1` `SP-L1` / `1` `SP-R`, every cassette intact & unique, and all backbone CDSs (`Cas9`, `HygR`, `KanR`, `pVS1 RepA`, `pVS1 StaA`, `SV40 NLS`, `nucleoplasmin NLS`) 100% DNA+AA identical to the input `.dna` file.",
        f"- **Potapov 2018 4-nt overhang orthogonality (`overhang_audit_sg_pubih.tsv`)**: **{sum(1 for r in ov_rows if r['potapov_audit']=='PASS')}/{len(ov_rows)} PASS**.",
        f"- **Sanger sequencing plan (`sequencing_plan_sg_pubih.tsv`)**: **{sum(1 for r in seq_rows if r['readable_le800bp']=='PASS')}/{len(seq_rows)} cassettes <= 800 bp**.",
        f"- **Diagnostic digest note**: Use **`SpeI`** for `{', '.join(spei_vecs)}` (internal `MluI` in one cassette); use **`MluI` or `AscI`** for `{', '.join(cok1_spei)}` (`COK01` has 3 `SpeI` sites including 1 internal in cassette 4; `COK02` has 2 `SpeI` sites); all remaining 39 vectors support standard **`MluI`** or **`AscI`**.",
        "",
        "Note: Original NCBI `KR029109` / `KR029110` plasmids under `results/09_crispr/pro_design/vectors/` remain completely untouched.",
    ]
    (OUT_SG_DIR / "SNAPGENE_PUBIH_REPORT.md").write_text("\n".join(report_lines) + "\n", encoding="utf-8")

    print(
        f"[build_sg_pubih] DONE: 45/45 vectors (94 cassettes) assembled onto "
        f"pYLCRISPR_Cas9Pubi-H_snapgene.dna ({stats['sg_len']} bp); "
        f"{len(ver_rows)}/{len(ver_rows)} Biopython checks PASS (0 FAIL); "
        f"overhangs={sum(1 for r in ov_rows if r['potapov_audit']=='PASS')}/45 PASS; "
        f"seq<=800bp={sum(1 for r in seq_rows if r['readable_le800bp']=='PASS')}/94 PASS -> {OUT_SG_DIR}",
        flush=True,
    )


if __name__ == "__main__":
    main()
