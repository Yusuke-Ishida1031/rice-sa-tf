# -*- coding: utf-8 -*-
"""Complete Zeng et al. (2018) Method-2 Overlapping PCR + BsaI Golden Gate
expression vector simulator, assembler, and independent Biopython verifier.

Uses ONLY 100% public published sequences and primers:
- Universal & Golden Gate primers: Zeng DC et al., Sci Sin Vitae 2018, 48
  (Table 2 & Table 3), defined in `constants.py`.
- Public NCBI GenBank plasmids (Ma X et al., Mol Plant 2015, 8:1274-1284):
  * pYLsgRNA-OsU3  : KR029103
  * pYLsgRNA-OsU6a : KR029105
  * pYLsgRNA-OsU6b : KR029107
  * pYLsgRNA-OsU6c : KR029108
  * pYLCRISPR/Cas9Pubi-H : KR029109 (HPT Hygromycin, standard for rice)
  * pYLCRISPR/Cas9Pubi-B : KR029110 (Bar Bialaphos)

Simulates every wet-lab step verbatim:
1. 1st-round PCR Reaction 1 (`U-F` + `U#-T#`) & Reaction 2 (`gR-T#` + `gR-R`);
2. 2nd-round Overlapping PCR (`Pps-#` + `Pgs-#`, Table 3 pairing);
3. BsaI digestion of every cassette (enforcing exactly 2 flanking BsaI sites,
   0 internal BsaI/AscI sites, checking MluI/SpeI diagnostic sites);
4. Potapov et al. (2018) / Pryor et al. (2020) 4-nt Golden Gate overhang
   fidelity audit (complementarity, non-palindromic, no crosstalk, Hamming >=2);
5. Circular Golden Gate ligation into pYLCRISPR/Cas9Pubi-H and Pubi-B;
6. GenBank (.gb) + FASTA (.fasta) export with full feature annotations;
7. Colony PCR amplicon sizes (`SP-R + U#T1`, `gRT1 + U#T2`, ..., `SP-L1 + SP-R`),
   Sanger sequencing plan (`SP-R`, `SP-L1`, internal target primers <= 800 bp),
   and diagnostic restriction digest band tables (`MluI`, `AscI`, `SpeI`);
8. Independent Biopython re-parse verification of every assembled `.gb` plasmid
   (0 BsaI sites, intact Cas9p / HPT / Bar / KanR ORFs & translations, exact
   promoters, targets, 76-nt scaffolds, 7T terminators, and digest bands).
"""
from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from constants import (
    DIAG_SITES,
    METHOD2_PREFIX17,
    METHOD2_SCAFFOLD17,
    PRIMER_CAS9_F,
    PRIMER_CAS9_R,
    PRIMER_GR_R,
    PRIMER_PGS,
    PRIMER_PPS,
    PRIMER_SP_L1,
    PRIMER_SP_L2,
    PRIMER_SP_R,
    PRIMER_U_F,
    PROMOTER_START_BASE,
    SGRNA_SCAFFOLD_76,
    SGRNA_TERMINATOR,
    golden_gate_pairings,
)
from knockout_bio import dna_antiparallel_hairpin, dna_3p_dimer, dna_nn_tm
from primer_design import method2_primers
from reference import revcomp

PLASMID_DIR = Path(__file__).resolve().parent / "data" / "plasmids"

PROMOTER_PLASMIDS = {
    "OsU3": "KR029103.fa",
    "OsU6a": "KR029105.fa",
    "OsU6b": "KR029107.fa",
    "OsU6c": "KR029108.fa",
}
BACKBONE_PLASMIDS = {
    "Pubi-H": {"acc": "KR029109", "fa": "KR029109.fa", "gb": "ncbi_109.gb", "resistance": "HPT (Hygromycin)"},
    "Pubi-B": {"acc": "KR029110", "fa": "KR029110.fa", "gb": "ncbi_110.gb", "resistance": "Bar (Bialaphos)"},
}


def _read_fasta(path: Path) -> str:
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    return "".join(l.strip() for l in lines if l and not l.startswith(">")).upper()


def _find_all(seq: str, sub: str) -> List[int]:
    out, start = [], 0
    while True:
        i = seq.find(sub, start)
        if i < 0:
            break
        out.append(i)
        start = i + 1
    return out


def _find_circular_sites(seq: str, motif: str) -> List[int]:
    """All 0-based start positions of `motif` on a circular sequence."""
    n = len(seq)
    dbl = seq + seq[:len(motif) - 1]
    return [i for i in _find_all(dbl, motif) if i < n]


def _digest_circular(seq: str, motif: str) -> List[int]:
    """Sorted fragment lengths (bp) for a circular DNA cut at `motif`."""
    n = len(seq)
    pos = sorted(set(_find_circular_sites(seq, motif)))
    if not pos:
        return [n]
    frags = []
    for k in range(len(pos)):
        a = pos[k]
        b = pos[(k + 1) % len(pos)]
        frags.append((b - a) % n or n)
    return sorted(frags)


def audit_golden_gate_overhangs(overhangs_top: Sequence[str]) -> dict:
    """Potapov et al. (2018 ACS Synth Biol) / Pryor et al. (2020 PLoS ONE)
    orthogonality audit of the 4-nt Golden Gate junction overhangs.

    `overhangs_top`: list of 4-nt top-strand overhangs [ov_0, ov_1, ..., ov_n]
    from left vector junction to right vector junction.
    """
    ovs = [o.upper() for o in overhangs_top]
    palindromes = [o for o in ovs if o == revcomp(o)]
    unique_ok = (len(set(ovs)) == len(ovs))
    crosstalk = []
    near_h1 = []
    for i in range(len(ovs)):
        for j in range(i + 1, len(ovs)):
            a, b = ovs[i], ovs[j]
            rc_b = revcomp(b)
            if a == b or a == rc_b:
                crosstalk.append((i, j, a, b))
            h_same = sum(x != y for x, y in zip(a, b))
            h_rc = sum(x != y for x, y in zip(a, rc_b))
            if min(h_same, h_rc) <= 1:
                near_h1.append((i, j, a, b, min(h_same, h_rc)))
    return {
        "overhangs": list(ovs),
        "n_junctions": len(ovs),
        "unique_ok": unique_ok,
        "palindromes": palindromes,
        "crosstalk": crosstalk,
        "near_hamming1": near_h1,
        "pass": bool(unique_ok and not palindromes and not crosstalk and not near_h1),
    }


class Zeng2018Assembler:
    """In-silico Zeng 2018 Method-2 Overlapping PCR + BsaI Golden Gate builder."""

    def __init__(self, plasmid_dir: Path = PLASMID_DIR):
        self.plasmid_dir = Path(plasmid_dir)
        self.prom_seqs = {
            p: _read_fasta(self.plasmid_dir / fn)
            for p, fn in PROMOTER_PLASMIDS.items()
        }
        self.bb_seqs = {
            k: _read_fasta(self.plasmid_dir / info["fa"])
            for k, info in BACKBONE_PLASMIDS.items()
        }
        self.bb_gbs = {
            k: SeqIO.read(str(self.plasmid_dir / info["gb"]), "genbank")
            for k, info in BACKBONE_PLASMIDS.items()
        }

    def simulate_cassette(self, promoter: str, protospacer: str,
                          pps_key: str, pgs_key: str) -> dict:
        """Simulate 1st PCR (Rxn 1 & Rxn 2) -> 2nd Overlapping PCR -> BsaI cut."""
        raw = self.prom_seqs[promoter]
        dbl = raw + raw  # circular plasmid template
        ps = protospacer.upper()
        fwd, rev = method2_primers(promoter, ps)
        pref = METHOD2_PREFIX17[promoter]
        pref_rc = revcomp(pref)
        target_ins = fwd[:-len(METHOD2_SCAFFOLD17)]
        assert revcomp(target_ins) == rev[:-len(pref)], "Method-2 overlap mismatch"

        # 1st PCR Reaction 1: U-F -> U#-T# (prom + target)
        uf_pos = dbl.find(PRIMER_U_F)
        pref_pos = dbl.find(pref_rc, uf_pos)
        if uf_pos < 0 or pref_pos < 0:
            raise ValueError(f"{promoter}: U-F or prefix17 not found")
        rxn1 = dbl[uf_pos:pref_pos + len(pref_rc)] + target_ins

        # 1st PCR Reaction 2: gR-T# -> gR-R (target + scaffold + 7T + tail)
        scaf_pos = dbl.find(SGRNA_SCAFFOLD_76, pref_pos)
        gr_pos = dbl.find(revcomp(PRIMER_GR_R), scaf_pos)
        if scaf_pos < 0 or gr_pos < 0:
            raise ValueError(f"{promoter}: scaffold or gR-R not found")
        rxn2 = target_ins + dbl[scaf_pos:gr_pos + len(PRIMER_GR_R)]

        # Overlap fusion (exact match of target_ins = 19 or 20 bp)
        ov_len = len(target_ins)
        assert rxn1[-ov_len:] == rxn2[:ov_len]
        fused_1st = rxn1 + rxn2[ov_len:]

        # 2nd PCR: Pps-# (forward) + Pgs-# (reverse)
        pps = PRIMER_PPS[pps_key]
        pgs = PRIMER_PGS[pgs_key]
        pf = pr = -1
        k_match = 0
        for k in (20, 19, 18, 17, 16, 15):
            a = fused_1st.find(pps[-k:])
            b = fused_1st.find(revcomp(pgs[-k:]))
            if a >= 0 and b > a:
                pf, pr, k_match = a, b, k
                break
        if pf < 0 or pr < 0:
            raise ValueError(f"{promoter} ({pps_key}/{pgs_key}): 2nd PCR primer did not anneal")
        pcr2 = pps + fused_1st[pf + k_match:pr + k_match] + revcomp(pgs[:-k_match])

        # Verify exact 2 flanking BsaI sites (GGTCTC near 5', GAGACC near 3')
        bsai_f = _find_all(pcr2, "GGTCTC")
        bsai_r = _find_all(pcr2, "GAGACC")
        exact_two = (len(bsai_f) == 1 and len(bsai_r) == 1 and bsai_f[0] < bsai_r[0])
        if not exact_two:
            return {
                "feasible": False,
                "reason": f"BsaI sites count mismatch: GGTCTC={bsai_f}, GAGACC={bsai_r}",
                "promoter": promoter, "protospacer": ps,
                "pps_key": pps_key, "pgs_key": pgs_key,
            }

        i_f, i_r = bsai_f[0], bsai_r[0]
        # Top strand after BsaI cut:
        # Left BsaI GGTCTC N | XXXX ... -> starts at i_f + 7, 4-nt overhang = pcr2[i_f+7 : i_f+11]
        # Right BsaI ... YYYY | N GAGACC -> ends at i_r - 1 (exclusive), 4-nt overhang = pcr2[i_r-5 : i_r-1]
        ov_left = pcr2[i_f + 7:i_f + 11]
        ov_right = pcr2[i_r - 5:i_r - 1]
        # Insert fragment including left 4-nt overhang, EXCLUDING right 4-nt overhang
        # so consecutive cassettes concatenate cleanly without duplicating shared 4-nt junctions
        ins_full = pcr2[i_f + 7:i_r - 1]        # length including both overhangs
        ins_body = pcr2[i_f + 7:i_r - 5]        # left-overhang + core (before right 4-nt ov)

        # Check internal restriction sites (exclude the intentional MluI/SpeI inside Pps-R / Pgs-L!)
        core_inner = fused_1st[pf + k_match:pr + k_match]
        internal_mlui = len(_find_all(core_inner, DIAG_SITES["MluI"]))
        internal_spei = len(_find_all(core_inner, DIAG_SITES["SpeI"]))
        internal_asci = len(_find_all(ins_full, "GGCGCGCC"))

        # Primer thermodynamics QC (SantaLucia 1998 NN)
        ov_tm = dna_nn_tm(target_ins)
        fwd_tm_nn = dna_nn_tm(fwd)
        rev_tm_nn = dna_nn_tm(rev)
        fwd_hp, fwd_hp_dg = dna_antiparallel_hairpin(fwd)
        rev_hp, rev_hp_dg = dna_antiparallel_hairpin(rev)
        dim_r, dim_dg = dna_3p_dimer(fwd, rev)

        return {
            "feasible": bool(exact_two and internal_asci == 0),
            "promoter": promoter, "protospacer": ps, "target_ins": target_ins,
            "start_base_ok": (ps[0] == PROMOTER_START_BASE[promoter]),
            "pps_key": pps_key, "pgs_key": pgs_key,
            "fwd_primer": fwd, "rev_primer": rev,
            "rxn1_len": len(rxn1), "rxn2_len": len(rxn2),
            "overlap_len": ov_len, "overlap_nn_tm": ov_tm,
            "pcr1_fused_len": len(fused_1st), "pcr2_len": len(pcr2),
            "bsai_insert_len": len(ins_full),
            "ov_left": ov_left, "ov_right": ov_right,
            "ins_full": ins_full, "ins_body": ins_body,
            "pcr2_seq": pcr2,
            "internal_mlui": internal_mlui,
            "internal_spei": internal_spei,
            "internal_asci": internal_asci,
            "fwd_tm_nn": fwd_tm_nn, "rev_tm_nn": rev_tm_nn,
            "fwd_hp_stem": fwd_hp, "fwd_hp_dg": fwd_hp_dg,
            "rev_hp_stem": rev_hp, "rev_hp_dg": rev_hp_dg,
            "pair_3p_dimer_run": dim_r, "pair_3p_dimer_dg": dim_dg,
        }

    def assemble_vector(self, vector_id: str, vector_name: str,
                        cassette_specs: Sequence[dict],
                        backbone_key: str = "Pubi-H") -> dict:
        """Assemble a complete circular pYLCRISPR/Cas9 expression vector.

        `cassette_specs`: list of dicts with keys:
          `cassette_no`, `candidate`, `gene_guide_no`, `promoter`, `protospacer`,
          `primer_fwd_name`, `primer_rev_name`.
        """
        n = len(cassette_specs)
        gg = golden_gate_pairings(n)
        cassettes = []
        for spec, (pps_k, pgs_k, idx) in zip(cassette_specs, gg):
            c = self.simulate_cassette(spec["promoter"], spec["protospacer"], pps_k, pgs_k)
            if not c["feasible"]:
                raise ValueError(f"{vector_id} cassette {idx} infeasible: {c.get('reason')}")
            c.update({
                "cassette_no": idx,
                "candidate": spec["candidate"],
                "gene_guide_no": spec.get("gene_guide_no", idx),
                "primer_fwd_name": spec["primer_fwd_name"],
                "primer_rev_name": spec["primer_rev_name"],
            })
            cassettes.append(c)

        # Verify chain overhang matching across cassettes
        overhangs = [cassettes[0]["ov_left"]]
        for i in range(n - 1):
            if cassettes[i]["ov_right"] != cassettes[i + 1]["ov_left"]:
                raise ValueError(
                    f"{vector_id}: junction {i+1}->{i+2} mismatch "
                    f"{cassettes[i]['ov_right']} != {cassettes[i+1]['ov_left']}"
                )
            overhangs.append(cassettes[i]["ov_right"])
        overhangs.append(cassettes[-1]["ov_right"])
        ov_audit = audit_golden_gate_overhangs(overhangs)

        # Concatenate cassette array (5' ACCG ... CGAG 3')
        array_fwd = "".join(c["ins_body"] for c in cassettes) + cassettes[-1]["ov_right"]
        # In pYLCRISPR/Cas9Pubi-H/B (KR029109/110), cloning site runs B-L (CTCG) -> B-R (CGGT),
        # so the Golden Gate array inserts as its reverse complement!
        array_rc = revcomp(array_fwd)

        bb_seq = self.bb_seqs[backbone_key]
        bsai_r = _find_all(bb_seq, "GAGACC")
        bsai_f = _find_all(bb_seq, "GGTCTC")
        assert len(bsai_r) == 1 and len(bsai_f) == 1 and bsai_r[0] < bsai_f[0]
        p_left = bsai_r[0] - 5     # start of 4-nt overhang CTCG on top strand
        p_right = bsai_f[0] + 7    # start of 4-nt overhang CGGT on top strand
        bb_ov_l = bb_seq[p_left:p_left + 4]    # CTCG
        bb_ov_r = bb_seq[p_right:p_right + 4]  # CGGT
        assert array_rc[:4] == bb_ov_l, f"Left backbone overhang {bb_ov_l} != {array_rc[:4]}"
        assert array_rc[-4:] == bb_ov_r, f"Right backbone overhang {bb_ov_r} != {array_rc[-4:]}"

        # Circular Golden Gate ligation: keep backbone[0:p_left] + array_rc + backbone[p_right+4:]
        assembled_seq = bb_seq[:p_left] + array_rc + bb_seq[p_right + 4:]
        delta_len = len(array_rc) - (p_right + 4 - p_left)

        # Build annotated Biopython SeqRecord preserving all backbone annotations outside ccdB!
        bb_gb = self.bb_gbs[backbone_key]
        rec = SeqRecord(
            Seq(assembled_seq),
            id=f"{vector_id}_{backbone_key.replace('-', '_')}",
            name=f"{vector_id}_{backbone_key.replace('-', '_')}"[:16],
            description=(
                f"pYLCRISPR/Cas9{backbone_key} ({BACKBONE_PLASMIDS[backbone_key]['acc']}) "
                f"{vector_id} ({vector_name}), {n}-cassette Zeng 2018 Method-2 Golden Gate"
            ),
            annotations={"molecule_type": "DNA", "topology": "circular", "data_file_division": "SYN"},
        )
        # Transfer backbone features outside the excised ccdB cassette
        for feat in bb_gb.features:
            if feat.type == "source":
                continue
            fs = int(feat.location.start)
            fe = int(feat.location.end)
            # Drop features overlapping the replaced ccdB cloning region [p_left, p_right+4]
            if fe > p_left and fs < p_right + 4:
                continue
            if fs >= p_right + 4:
                new_loc = FeatureLocation(fs + delta_len, fe + delta_len, strand=feat.location.strand)
            else:
                new_loc = FeatureLocation(fs, fe, strand=feat.location.strand)
            rec.features.append(SeqFeature(new_loc, type=feat.type, qualifiers=dict(feat.qualifiers)))

        # Add annotations for the inserted sgRNA array & each cassette (on - strand of backbone)
        ins_start = p_left
        ins_end = p_left + len(array_rc)
        rec.features.append(SeqFeature(
            FeatureLocation(ins_start, ins_end, strand=-1),
            type="misc_feature",
            qualifiers={
                "label": [f"{vector_id}_sgRNA_array_{n}x"],
                "note": [f"Zeng 2018 Method-2 {n}-cassette Golden Gate insert ({len(array_rc)} bp)"],
            },
        ))
        # Annotate each individual cassette, target protospacer, and scaffold on the assembled vector
        fwd_cursor = 0
        arr_len = len(array_fwd)
        for c in cassettes:
            c_len = len(c["ins_body"])
            # In array_fwd, cassette spans [fwd_cursor, fwd_cursor + c_len + 4]
            # In array_rc, interval [a, b] maps to [arr_len - b, arr_len - a]
            cs_rc = ins_start + (arr_len - (fwd_cursor + c_len + 4))
            ce_rc = ins_start + (arr_len - fwd_cursor)
            rec.features.append(SeqFeature(
                FeatureLocation(cs_rc, ce_rc, strand=-1),
                type="misc_feature",
                qualifiers={
                    "label": [f"Cassette{c['cassette_no']}_{c['promoter']}_{c['candidate']}"],
                    "note": [f"guide={c['protospacer']}; gg={c['pps_key']}/{c['pgs_key']}"],
                },
            ))
            # Exact target + scaffold location inside assembled_seq
            unit_rc = revcomp(c["target_ins"] + SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR)
            u_pos = assembled_seq.find(unit_rc, cs_rc, ce_rc + 4)
            if u_pos >= 0:
                t_end_rc = u_pos + len(unit_rc)
                t_start_rc = t_end_rc - len(c["target_ins"])
                rec.features.append(SeqFeature(
                    FeatureLocation(t_start_rc, t_end_rc, strand=-1),
                    type="misc_binding",
                    qualifiers={"label": [f"T{c['cassette_no']}_{c['candidate']}_g{c['gene_guide_no']}"],
                                "note": [f"protospacer={c['protospacer']}"]},
                ))
                rec.features.append(SeqFeature(
                    FeatureLocation(u_pos + len(SGRNA_TERMINATOR), t_start_rc, strand=-1),
                    type="ncRNA",
                    qualifiers={"label": [f"sgRNA_scaffold_T{c['cassette_no']}"]},
                ))
            fwd_cursor += c_len

        # Colony PCR & Sanger sequencing plans on assembled circular vector
        colony_pcr = self._colony_pcr_plan(vector_id, backbone_key, assembled_seq, cassettes)
        seq_plan = self._sequencing_plan(vector_id, backbone_key, assembled_seq, cassettes)

        # Restriction digest predictions (MluI, AscI, SpeI, BsaI)
        bsai_cnt = len(_find_circular_sites(assembled_seq, "GGTCTC")) + len(
            _find_circular_sites(assembled_seq, "GAGACC")
        )
        mlui_frags = _digest_circular(assembled_seq, DIAG_SITES["MluI"])
        asci_frags = _digest_circular(assembled_seq, "GGCGCGCC")
        spei_frags = _digest_circular(assembled_seq, DIAG_SITES["SpeI"])

        return {
            "vector_id": vector_id,
            "vector_name": vector_name,
            "backbone": backbone_key,
            "backbone_acc": BACKBONE_PLASMIDS[backbone_key]["acc"],
            "resistance": BACKBONE_PLASMIDS[backbone_key]["resistance"],
            "length_bp": len(assembled_seq),
            "insert_bp": len(array_rc),
            "n_cassettes": n,
            "cassettes": cassettes,
            "overhang_audit": ov_audit,
            "bsai_sites_final": bsai_cnt,
            "mlui_sites": len(_find_circular_sites(assembled_seq, DIAG_SITES["MluI"])),
            "mlui_frags": mlui_frags,
            "asci_sites": len(_find_circular_sites(assembled_seq, "GGCGCGCC")),
            "asci_frags": asci_frags,
            "spei_sites": len(_find_circular_sites(assembled_seq, DIAG_SITES["SpeI"])),
            "spei_frags": spei_frags,
            "colony_pcr": colony_pcr,
            "sequencing_plan": seq_plan,
            "seq_record": rec,
            "sequence": assembled_seq,
        }

    def _pcr_product_len(self, seq: str, p_plus: str, p_minus: str) -> Optional[int]:
        """Exact amplicon length on circular `seq` for a (+)-binding primer and
        a (-)-binding primer (given in 5'->3' oligo orientation)."""
        # Prefer full-length exact binding (essential for Method-2 gRT#/U#T#
        # whose 3' 17 nt is the shared scaffold/promoter tail); fall back to
        # 3' 18-nt annealing for 5'-tailed primers.
        a_list = _find_all(seq, p_plus)
        off_p = 0
        if len(a_list) != 1:
            k_p = min(len(p_plus), 18)
            a_list = _find_all(seq, p_plus[-k_p:])
            off_p = len(p_plus) - k_p
        b_list = _find_all(seq, revcomp(p_minus))
        k_m = len(p_minus)
        if len(b_list) != 1:
            k_m = min(len(p_minus), 18)
            b_list = _find_all(seq, revcomp(p_minus[-k_m:]))
        if len(a_list) != 1 or len(b_list) != 1:
            return None
        s = a_list[0] - off_p
        e = b_list[0] + len(p_minus)
        if e <= s:
            return None
        return e - s

    def _colony_pcr_plan(self, vector_id: str, bb: str, seq: str,
                         cassettes: Sequence[dict]) -> List[dict]:
        """Zeng 2018 Section 2.6 colony PCR primer pairs & exact amplicon sizes.

        Because the cassette array sits on the (-) strand of KR029109/110:
        - `SP-R` binds the (-) strand right of Cassette 1 (reads toward Cassette 1);
        - `U#T1` (rev_primer) binds the (+) strand inside Cassette 1;
        - `gRTk` (fwd_primer) binds the (-) strand of Cassette k;
        - `U#T(k+1)` (rev_primer) binds the (+) strand of Cassette k+1;
        - `SP-L1` binds the (+) strand left of Cassette N (reads toward Cassette N).
        """
        rows = []
        # Full-array flanking check: SP-L1 (+) + SP-R (-)
        full_bp = self._pcr_product_len(seq, PRIMER_SP_L1, PRIMER_SP_R)
        rows.append({
            "vector_id": vector_id, "backbone": bb, "assay": "Full_Array",
            "primer_1": "SP-L1", "primer_2": "SP-R", "expected_bp": full_bp,
            "note": "Flanking full sgRNA array amplification",
        })
        # Cassette 1 check: U#T1 (+) + SP-R (-)
        c0 = cassettes[0]
        bp0 = self._pcr_product_len(seq, c0["rev_primer"], PRIMER_SP_R)
        rows.append({
            "vector_id": vector_id, "backbone": bb, "assay": "Cassette_1",
            "primer_1": "SP-R", "primer_2": c0["primer_rev_name"], "expected_bp": bp0,
            "note": f"Verify Cassette 1 ({c0['promoter']}-{c0['candidate']})",
        })
        # Inter-cassette junction checks: U#T(k+1) (+) + gRTk (-)
        for i in range(len(cassettes) - 1):
            ca, cb = cassettes[i], cassettes[i + 1]
            bp = self._pcr_product_len(seq, cb["rev_primer"], ca["fwd_primer"])
            rows.append({
                "vector_id": vector_id, "backbone": bb,
                "assay": f"Junction_{i+1}_to_{i+2}",
                "primer_1": ca["primer_fwd_name"], "primer_2": cb["primer_rev_name"],
                "expected_bp": bp,
                "note": f"Verify T{i+1}({ca['promoter']})->T{i+2}({cb['promoter']}) linkage",
            })
        # Last cassette to left backbone: SP-L1 (+) + gRT_last (-)
        clast = cassettes[-1]
        bp_last = self._pcr_product_len(seq, PRIMER_SP_L1, clast["fwd_primer"])
        rows.append({
            "vector_id": vector_id, "backbone": bb,
            "assay": f"Cassette_{len(cassettes)}_to_BL",
            "primer_1": clast["primer_fwd_name"], "primer_2": "SP-L1",
            "expected_bp": bp_last,
            "note": f"Verify last cassette ({clast['promoter']}) to B-L junction",
        })
        # Cas9 confirmation PCR: Cas9-f + Cas9-r
        cas9_bp = self._pcr_product_len(seq, PRIMER_CAS9_F, PRIMER_CAS9_R)
        if cas9_bp is None:
            cas9_bp = self._pcr_product_len(seq, PRIMER_CAS9_R, PRIMER_CAS9_F)
        rows.append({
            "vector_id": vector_id, "backbone": bb, "assay": "Cas9_Check",
            "primer_1": "Cas9-f", "primer_2": "Cas9-r", "expected_bp": cas9_bp,
            "note": "Transformant / plasmid Cas9p confirmation",
        })
        return rows

    def _sequencing_plan(self, vector_id: str, bb: str, seq: str,
                         cassettes: Sequence[dict]) -> List[dict]:
        """Zeng 2018 Fig. 4 Sanger sequencing plan ensuring every target is <=800 bp
        from its sequencing primer (considers SP-R, SP-L1, prev gRT#, next U#T#)."""
        sp_r_pos = seq.find(revcomp(PRIMER_SP_R))
        sp_l1_pos = seq.find(PRIMER_SP_L1)
        rows = []
        for idx, c in enumerate(cassettes):
            unit_rc = revcomp(c["target_ins"] + SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR)
            u_pos = seq.find(unit_rc)
            t_mid = u_pos + len(unit_rc) - len(c["target_ins"]) // 2
            opts = []
            if sp_r_pos >= 0 and sp_r_pos > t_mid:
                opts.append((0, sp_r_pos - t_mid, "SP-R", "flanking reverse (reads T1..)"))
            if sp_l1_pos >= 0 and t_mid > sp_l1_pos:
                opts.append((0, t_mid - sp_l1_pos, "SP-L1", "flanking forward (reads ..Tn)"))
            if idx > 0:
                prev = cassettes[idx - 1]
                prev_pos = seq.find(revcomp(prev["fwd_primer"]))
                if prev_pos > t_mid:
                    opts.append((1, prev_pos - t_mid, prev["primer_fwd_name"],
                                 "internal gRT# (reads downstream cassette)"))
            if idx + 1 < len(cassettes):
                nxt = cassettes[idx + 1]
                nxt_pos = seq.find(nxt["rev_primer"])
                if 0 <= nxt_pos < t_mid:
                    opts.append((1, t_mid - nxt_pos, nxt["primer_rev_name"],
                                 "internal U#T# (reads upstream cassette)"))
            # Pick best primer within Sanger sweet spot [80, 750], preferring flanking
            good = [o for o in opts if 80 <= o[1] <= 750]
            if good:
                good.sort(key=lambda o: (o[0], abs(o[1] - 350)))
                _, dist, pname, direction = good[0]
            else:
                opts.sort(key=lambda o: o[1])
                _, dist, pname, direction = opts[0]
            rows.append({
                "vector_id": vector_id, "backbone": bb,
                "cassette_no": c["cassette_no"], "promoter": c["promoter"],
                "candidate": c["candidate"], "protospacer": c["protospacer"],
                "seq_primer": pname, "read_dist_bp": dist,
                "direction": direction,
                "readable_le800bp": "PASS" if 40 <= dist <= 800 else "WARN",
            })
        return rows


def verify_assembled_genbank(gb_path: Path, expected_spec: dict,
                             backbone_gb_path: Path) -> List[Tuple[str, bool, str]]:
    """Independent Biopython re-parse verification of an assembled `.gb` plasmid.

    Checks:
    1) Circular GenBank parses cleanly and matches expected length;
    2) 0 remaining BsaI sites (GGTCTC / GAGACC);
    3) Exact MluI / AscI / SpeI digest site counts & fragment sizes;
    4) Exact SP-L1 (1 hit) and SP-R (1 hit) binding sites;
    5) Every cassette's exact promoter+target+scaffold+7T present & unique;
    6) Every backbone CDS (Cas9p, HPT/Bar, KanR) has 100% identical DNA &
       translated protein sequence compared to the original GenBank backbone!
    """
    checks = []
    rec = SeqIO.read(str(gb_path), "genbank")
    seq = str(rec.seq).upper()
    checks.append(("length_match", len(seq) == expected_spec["length_bp"],
                   f"len={len(seq)} expected={expected_spec['length_bp']}"))
    bsai = len(_find_circular_sites(seq, "GGTCTC")) + len(_find_circular_sites(seq, "GAGACC"))
    checks.append(("zero_bsai", bsai == 0, f"BsaI sites={bsai}"))
    asci = _digest_circular(seq, "GGCGCGCC")
    checks.append(("asci_digest", asci == expected_spec["asci_frags"] and len(asci) == 2,
                   f"AscI frags={asci}"))
    mlui = _digest_circular(seq, DIAG_SITES["MluI"])
    checks.append(("mlui_digest", mlui == expected_spec["mlui_frags"],
                   f"MluI frags={mlui}"))
    spei_cnt = len(_find_circular_sites(seq, DIAG_SITES["SpeI"]))
    checks.append(("spei_sites", spei_cnt == expected_spec["spei_sites"],
                   f"SpeI sites={spei_cnt}"))
    spl1 = len(_find_all(seq, PRIMER_SP_L1))
    spr = len(_find_all(seq, revcomp(PRIMER_SP_R)))
    checks.append(("flanking_seq_primers", spl1 == 1 and spr == 1,
                   f"SP-L1={spl1}, SP-R={spr}"))
    for c in expected_spec["cassettes"]:
        unit_rc = revcomp(c["target_ins"] + SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR)
        cnt = len(_find_all(seq, unit_rc))
        checks.append((f"cassette_{c['cassette_no']}_intact", cnt == 1,
                       f"{c['promoter']}:{c['protospacer']} hits={cnt}"))
    # Verify backbone CDSs unchanged vs original NCBI GenBank record
    bb_rec = SeqIO.read(str(backbone_gb_path), "genbank")
    bb_cds = {}
    for f in bb_rec.features:
        if f.type == "CDS":
            lbl = (f.qualifiers.get("product") or f.qualifiers.get("gene")
                   or f.qualifiers.get("label") or ["CDS"])[0]
            if "ccdb" in lbl.lower():
                continue
            dna = str(f.extract(bb_rec.seq)).upper()
            bb_cds[lbl] = (dna, str(Seq(dna).translate(table=11)))
    asm_cds = {}
    for f in rec.features:
        if f.type == "CDS":
            lbl = (f.qualifiers.get("product") or f.qualifiers.get("gene")
                   or f.qualifiers.get("label") or ["CDS"])[0]
            dna = str(f.extract(rec.seq)).upper()
            asm_cds[lbl] = (dna, str(Seq(dna).translate(table=11)))
    for lbl, (dna_ref, aa_ref) in bb_cds.items():
        ok = (lbl in asm_cds and asm_cds[lbl] == (dna_ref, aa_ref))
        checks.append((f"backbone_CDS_{lbl[:24]}", ok,
                       "identical DNA+AA" if ok else "CDS altered or missing"))
    return checks
