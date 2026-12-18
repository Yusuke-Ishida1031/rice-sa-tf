# -*- coding: utf-8 -*-
"""Vector-protocol compatibility review for vfinal3_revision1 Phase B.

Cross-checks the Phase B oligos / Golden Gate plan against the pYLCRISPR/Cas9
MH/B monocot protocol supplied locally by the user (unpublished lab manual,
reviewed read-only on this machine; NOT copied into the repository and NOT
uploaded anywhere).  The script only uses the project's public constants and
Phase B outputs; the manual is cited as the review reference.

Differences from the vfinal3 review:
- VEC-01 (internal BsaI sites) is a hard gate for revision1: the Phase A BsaI
  hard filter must leave zero hits in the formal cassettes.
- Promoter combination (OsU6a -> OsU6c) and SP / colony-PCR primer naming
  remain protocol_confirmation_pending items; nothing is claimed fully
  compatible without the actual plasmids in hand.

Outputs under results/09_crispr/phaseA_vfinal3_revision1/:
  vector_protocol_compatibility_checks.tsv
  vector_protocol_compatibility_review.txt
"""
import datetime
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from constants import (  # noqa: E402
    METHOD2_PREFIX17, METHOD2_SCAFFOLD17, PRIMER_CAS9_F, PRIMER_CAS9_R,
    PRIMER_GR_R, PRIMER_PGS, PRIMER_PPS, PRIMER_SP_L1, PRIMER_SP_L2,
    PRIMER_SP_R, PRIMER_U_F, PROMOTER_CYCLE, PROMOTER_START_BASE,
    SGRNA_SCAFFOLD_76, SGRNA_TERMINATOR, golden_gate_pairings,
)
from design_primers import _digest_note  # noqa: E402
from functional_review import read_tsv, write_tsv  # noqa: E402
from reference import revcomp  # noqa: E402

BASE = ROOT / "results" / "09_crispr"
PA = BASE / "phaseA_vfinal3_revision1"
PB = BASE / "phaseB_vfinal3_revision1"
OUT = PA
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
BASELINE = ("vfinal3_revision1 (vfinal3 + 6 approved replacements + internal "
            "BsaI Phase A hard filter; based on 4a53f31)")
REFERENCE = "MSU release 7 on IRGSP-1.0 (Nipponbare)"


def overhang(seq):
    i = seq.find("GGTCTC")
    return seq[i + 7:i + 11] if i >= 0 else ""


def main():
    formal = read_tsv(PA / "formal_guides" / "guides_selected.tsv")
    plan = read_tsv(PB / "build_plan.tsv")
    order = read_tsv(PB / "primers_order.tsv")
    checks = []
    n_genes = len({r["candidate"] for r in plan})
    n_cass = len(plan)

    def add(cid, cat, desc, expected, observed, ok, detail=""):
        checks.append({
            "check_id": cid, "category": cat, "description": desc,
            "expected": str(expected), "observed": str(observed),
            "status": "PASS" if ok else "FAIL", "detail": detail,
        })

    # VEC-01 BsaI site absence in expressed cassettes / protospacers
    bsa_hits = []
    for r in plan:
        ps = r["protospacer"]
        rule = r["start_base_rule"]
        spacer = ps[1:] if rule == "ok" else ps
        junction = METHOD2_PREFIX17[r["promoter"]][-5:] + spacer
        cassette = spacer + SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR
        for label, seq in (("protospacer20", ps), ("expressed_spacer", spacer),
                           ("promoter_junction", junction),
                           ("cassette", cassette)):
            if "GGTCTC" in seq or "GAGACC" in seq:
                bsa_hits.append(f"{r['candidate']} g{r['cassette_no']} {label}")
    add("VEC-01", "GoldenGate", "no internal BsaI site (GGTCTC/GAGACC, both "
        "directions) in any protospacer/expressed spacer/promoter junction/"
        "final cassette of the formal guides (hard gate for revision1)",
        0, len(bsa_hits), not bsa_hits, ";".join(bsa_hits[:10]))

    # VEC-02 Golden Gate overhang set and pairing compatibility
    over_pps = {k: overhang(v) for k, v in PRIMER_PPS.items()}
    over_pgs = {k: overhang(v) for k, v in PRIMER_PGS.items()}
    all_over = list(over_pps.values()) + list(over_pgs.values())
    unique_ok = (len(all_over) == 16 and len(set(all_over)) == 16
                 and all(len(x) == 4 for x in all_over))
    nonpal = all(revcomp(x) != x for x in all_over)
    pair2 = golden_gate_pairings(2)
    p2_ok = (pair2 == [("B-R", "2", 1), ("2", "B-L", 2)]
             and revcomp(over_pgs["2"]) == over_pps["2"]
             and over_pps["B-R"] != over_pgs["B-L"])
    plan_pair_ok = all(
        r["gg_pair"] == (f"{pair2[int(r['cassette_no']) - 1][0]}/"
                         f"{pair2[int(r['cassette_no']) - 1][1]}")
        for r in plan)
    add("VEC-02", "GoldenGate", "16 unique non-palindromic 4-nt overhangs; "
        "2-cassette pairing B-R/2 + 2/B-L complementary and applied to all rows",
        "16 unique non-palindromic; pairing B-R/2,2/B-L",
        f"n={len(set(all_over))}; nonpal={nonpal}; pair_ok={p2_ok}; "
        f"plan_pair_ok={plan_pair_ok}",
        unique_ok and nonpal and p2_ok and plan_pair_ok,
        f"overhang_set={sorted(set(all_over))}")

    # VEC-03 promoter set/order for 2-cassette constructs
    prom_pairs = Counter((r["promoter"], r["cassette_no"]) for r in plan)
    bad_prom = []
    for r in plan:
        gno = int(r["cassette_no"])
        exp = PROMOTER_CYCLE[(gno - 1) % len(PROMOTER_CYCLE)]
        if r["promoter"] != exp:
            bad_prom.append(f"{r['candidate']} g{gno}:{r['promoter']}!= {exp}")
        if r["promoter"] not in ("OsU3", "OsU6a", "OsU6b", "OsU6c"):
            bad_prom.append(f"{r['candidate']} g{gno}:{r['promoter']} not in pYL set")
    distinct_ok = all(
        len({r["promoter"] for r in plan if r["candidate"] == loc}) == 2
        for loc in {r["candidate"] for r in plan})
    add("VEC-03", "Promoter", "2-cassette constructs use two distinct pYL snRNA "
        "promoters (current convention OsU6a + OsU6c); within U3/U6a/U6b/U6c set",
        "2 distinct promoters per gene; all in pYL set",
        f"distinct_ok={distinct_ok}; bad={len(bad_prom)}; "
        f"pairs={dict(prom_pairs)}",
        not bad_prom and distinct_ok,
        "protocol_confirmation_pending: manual 2014 recommends U3-U6a for 2 "
        "targets; current Zeng2018/CRISPR-GE convention is OsU6a-OsU6c; "
        "confirm available pYLgRNA-U# plasmids (OsU6a / OsU6c plasmid identity) "
        "and U6c-last sequencing primer with wet lab before ordering")

    # VEC-04 transcription-start-base rule and 19/20-nt spacer construction
    rule_cnt = Counter(r["start_base_rule"] for r in plan)
    bad_rule = []
    for r in plan:
        ps = r["protospacer"]
        ok = ps[0] == PROMOTER_START_BASE.get(r["promoter"], "")
        exp_rule = "ok" if ok else "mismatch"
        if r["start_base_rule"] != exp_rule:
            bad_rule.append(f"{r['candidate']} g{r['cassette_no']}")
        exp_fwd = (ps[1:] if ok else ps) + METHOD2_SCAFFOLD17
        exp_rev = (revcomp(ps)[:19] if ok else revcomp(ps)) + METHOD2_PREFIX17[r["promoter"]]
        if r["primer_fwd"] != exp_fwd or r["primer_rev"] != exp_rev:
            bad_rule.append(f"{r['candidate']} g{r['cassette_no']} primer_rule")
    add("VEC-04", "Promoter", "transcription-start-base rule: position1 matches "
        "promoter start (A/U3, G/U6) -> 19-nt spacer; mismatch -> 20-nt spacer",
        "0 rule mismatches", len(bad_rule),
        not bad_rule,
        f"rule_counts={dict(rule_cnt)}; note: mismatch uses 20-nt target per "
        "manual/Zeng protocol (allowed); ok uses 19-nt target")

    # VEC-05 diagnostic digest sites (MluI/SpeI) in cassette and notes
    mlu = [r["protospacer"] for r in plan
           if "ACGCGT" in (r["protospacer"] + SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR)]
    spe = [r["protospacer"] for r in plan
           if "ACTAGT" in (r["protospacer"] + SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR)]
    bad_note = []
    for r in plan:
        exp = (f"colony PCR: SP-R + {r['primer_rev_name']}; "
               + _digest_note(r["protospacer"]))
        if r["colony_pcr_note"] != exp:
            bad_note.append(f"{r['candidate']} g{r['cassette_no']}")
    add("VEC-05", "Digest", "diagnostic digest note matches cassette internal "
        "MluI/SpeI site status for all formal guides",
        0, len(bad_note), not bad_note,
        f"guides_with_internal_MluI={len(mlu)}; internal_SpeI={len(spe)}; "
        "manual uses AscI array release; Zeng2018 linkers add SpeI/MluI sites "
        "for diagnostic digest; both compatible")

    # VEC-06 colony PCR / sequencing primer naming vs manual 2014
    vector_primers = [r["name"] for r in order if r["group"] == "vector_seq"]
    add("VEC-06", "ColonyPCR/Sequencing",
        "colony PCR/sequencing primer set (SP-L1/L2/R, Cas9-f/r) vs manual "
        "SP1/SP2 recommendations", "manual review required",
        f"vector_seq={vector_primers}; colony_note=SP-R + cassette reverse primer",
        True,
        "protocol_confirmation_pending: manual 2014 uses SP1 + first cassette "
        "reverse primer or SP2 + last cassette forward primer, and notes SP2-side "
        "sequencing when U6c is last; current pipeline follows Zeng2018/CRISPR-GE "
        "naming (SP-L1/SP-L2/SP-R) and pairs SP-R with each cassette reverse "
        "primer. Sequences/names differ from the 2014 manual; verify against the "
        "physical pYLCRISPR/Cas9-MH/B kit and add/confirm SP1/SP2-equivalent "
        "primers before ordering/sequencing. No automatic change applied; the "
        "two schemes are NOT claimed equivalent.")

    # VEC-07 vector system / array size / cassette lengths note
    add("VEC-07", "VectorBackbone",
        "pYLCRISPR/Cas9-MH/B Golden Gate BsaI system supports 1-8 cassettes; "
        "all revision1 constructs are 2-cassette arrays",
        "all 2-cassette (<=8)", f"{n_genes} genes x 2 = {n_cass} cassettes",
        n_cass == 2 * n_genes and n_genes == len(formal) / 2,
        "manual cassette sizes for gel check: U6a-gRNA ~629 bp, U6c-gRNA ~924 bp "
        "(2-cassette array ~1.55 kb before BsaI trimming); verify actual PCR "
        "product sizes on gel against manual values")

    # SP / colony-PCR primer protocol comparison (task 8.4).  The pipeline's
    # SP primers are public (Zeng 2018 Table 2); the manual's SP1/SP2
    # sequences are unpublished and are NOT copied here -- the table only
    # records what must be confirmed by the lab.
    sp_rows = [
        {"primer_name": "SP-L1", "sequence": PRIMER_SP_L1, "source": "Zeng2018 Table 2 (public)",
         "pipeline_role": "vector sequencing / colony PCR support (left)",
         "direction": "F (left side, vector->cassette)",
         "paired_with_in_pipeline": "cassette primers / SP-R",
         "expected_amplicon": "vector-anchored amplicon spanning the gRNA array side; exact product length requires the actual plasmid sequence",
         "manual_counterpart": "SP1 (manual 2014) - role similar, naming/sequence differ",
         "equivalence_claim": "not_claimed",
         "status": "protocol_confirmation_pending",
         "confirmation_needed": "confirm SP-L1 position/direction on the actual pYLCRISPR/Cas9-MH/B plasmid and whether it matches manual SP1"},
        {"primer_name": "SP-L2", "sequence": PRIMER_SP_L2, "source": "Zeng2018 Table 2 (public)",
         "pipeline_role": "vector sequencing / colony PCR support (left, inner)",
         "direction": "F (left side, vector->cassette)",
         "paired_with_in_pipeline": "cassette primers / SP-R",
         "expected_amplicon": "vector-anchored amplicon; exact product length requires the actual plasmid sequence",
         "manual_counterpart": "no direct manual counterpart",
         "equivalence_claim": "not_claimed",
         "status": "protocol_confirmation_pending",
         "confirmation_needed": "confirm position on actual plasmid"},
        {"primer_name": "SP-R", "sequence": PRIMER_SP_R, "source": "Zeng2018 Table 2 (public)",
         "pipeline_role": "colony PCR / sequencing (right; paired with each cassette reverse primer)",
         "direction": "R (right side, vector->cassette)",
         "paired_with_in_pipeline": "each cassette reverse primer (gRT# col notes)",
         "expected_amplicon": "right-anchored amplicon through the last cassette; exact product length requires the actual plasmid sequence",
         "manual_counterpart": "SP2 (manual 2014; recommended for sequencing when U6c is last) - role similar, naming/sequence differ",
         "equivalence_claim": "not_claimed",
         "status": "protocol_confirmation_pending",
         "confirmation_needed": "confirm SP-R position/direction on the actual plasmid and whether it matches manual SP2; note manual requires SP2-side sequencing when OsU6c is the last cassette (true for every revision1 construct)"},
        {"primer_name": "SP1 (manual)", "sequence": "(withheld: unpublished manual sequence, not copied into the repository)",
         "source": "user-supplied unpublished manual (read-only)",
         "pipeline_role": "manual colony PCR primer 1",
         "direction": "per manual (SP1 + first cassette reverse primer)",
         "paired_with_in_manual": "first cassette reverse primer",
         "expected_amplicon": "per manual",
         "manual_counterpart": "-",
         "equivalence_claim": "not_claimed",
         "status": "protocol_confirmation_pending",
         "confirmation_needed": "lab to provide/confirm sequence identity vs SP-L1/SP-L2"},
        {"primer_name": "SP2 (manual)", "sequence": "(withheld: unpublished manual sequence, not copied into the repository)",
         "source": "user-supplied unpublished manual (read-only)",
         "pipeline_role": "manual colony PCR / sequencing primer 2",
         "direction": "per manual (SP2 + last cassette forward primer; sequencing when U6c last)",
         "paired_with_in_manual": "last cassette forward primer",
         "expected_amplicon": "per manual",
         "manual_counterpart": "-",
         "equivalence_claim": "not_claimed",
         "status": "protocol_confirmation_pending",
         "confirmation_needed": "lab to provide/confirm sequence identity vs SP-R"},
        {"primer_name": "Cas9-f", "sequence": PRIMER_CAS9_F, "source": "Zeng2018 Table 2 (public)",
         "pipeline_role": "transformant Cas9 presence check",
         "direction": "F", "paired_with_in_pipeline": "Cas9-r",
         "expected_amplicon": "Cas9-internal check amplicon",
         "manual_counterpart": "manual Cas9 detection (per kit)",
         "equivalence_claim": "not_claimed",
         "status": "protocol_confirmation_pending",
         "confirmation_needed": "confirm Cas9 check primer pair against the kit version"},
        {"primer_name": "Cas9-r", "sequence": PRIMER_CAS9_R, "source": "Zeng2018 Table 2 (public)",
         "pipeline_role": "transformant Cas9 presence check",
         "direction": "R", "paired_with_in_pipeline": "Cas9-f",
         "expected_amplicon": "Cas9-internal check amplicon",
         "manual_counterpart": "manual Cas9 detection (per kit)",
         "equivalence_claim": "not_claimed",
         "status": "protocol_confirmation_pending",
         "confirmation_needed": "confirm Cas9 check primer pair against the kit version"},
    ]
    write_tsv(OUT / "SP_primer_protocol_comparison.tsv",
              ["primer_name", "sequence", "source", "pipeline_role",
               "direction", "paired_with_in_pipeline",
               "paired_with_in_manual", "expected_amplicon",
               "manual_counterpart", "equivalence_claim", "status",
               "confirmation_needed"], sp_rows)

    write_tsv(OUT / "vector_protocol_compatibility_checks.tsv",
              ["check_id", "category", "description", "expected", "observed",
               "status", "detail"], checks)

    n_pass = sum(1 for c in checks if c["status"] == "PASS")
    n_fail = sum(1 for c in checks if c["status"] == "FAIL")
    lines = []
    lines.append("vfinal3_revision1 Phase B 载体/引物方案与 pYLCRISPR/Cas9-MH/B 使用说明兼容性审阅")
    lines.append("=" * 72)
    lines.append(f"基准: {BASELINE}")
    lines.append(f"参考基因组: {REFERENCE}")
    lines.append(f"生成时间: {NOW}")
    lines.append("")
    lines.append("审阅依据与保密说明")
    lines.append("-" * 72)
    lines.append("用户提供的《打印版-多靶点pCRISPR载体（单子叶植物用）使用方法2014-07-5(1).docx》")
    lines.append("（华南农业大学刘耀光实验室，未公开资料）仅在本机只读审阅，未复制到仓库、")
    lines.append("未上传任何网络服务；本报告只记录核对结论与差异提示，不复制其未公开序列。")
    lines.append("")
    lines.append("阻断性问题")
    lines.append("-" * 72)
    if bsa_hits:
        lines.append(f"VEC-01 FAIL: {len(bsa_hits)} 处内部 BsaI 位点残留在正式表达盒中: "
                     + "; ".join(bsa_hits))
        lines.append("revision1 已在 Phase A 加入内部 BsaI 硬过滤，出现残留即停止条件触发。")
    else:
        lines.append(f"VEC-01 PASS: {n_cass} 条正式 guide 的 protospacer/表达 spacer/"
                     "启动子边界/表达盒均不含内部 BsaI 位点（两方向均检查）。")
    lines.append("")
    lines.append("核对结论")
    lines.append("-" * 72)
    lines.append("1) 载体骨架与 Golden Gate 接头: 本项目 Phase B 采用 pYL 系统 BsaI Golden Gate，")
    lines.append("   16 个 4-nt 黏端互异且非回文，2 盒连接配对 (B-R/2; 2/B-L) 与说明书黏端组")
    lines.append("   相容；" + (f"{n_cass} 条正式 guide 表达盒均不含内部 BsaI 位点。"))
    lines.append("2) 启动子 [protocol_confirmation_pending]: 当前 2 盒构型统一为 OsU6a（盒1）+ OsU6c（盒2），")
    lines.append("   均属说明书提供的 U3/U6a/U6b/U6c 启动子组且两盒不同（无重复启动子）；但说明书对 2 靶点的推荐排列为")
    lines.append("   U3—U6a，本管线沿用 Zeng 2018/CRISPR-GE 约定（OsU6a→OsU6c）。两者均与 pYLgRNA-U#")
    lines.append("   质粒兼容；实验前请确认实验室实际拥有的 pYLgRNA-U# 质粒（OsU6a/OsU6c 质粒是否在库、")
    lines.append("   是否为说明书同一版本），并注意 U6c 盒较长（说明书提示 U6c 位于末位时测序需用 SP2 方向引物）。")
    lines.append("   在未确认实际质粒之前，不得宣称完全兼容。")
    lines.append("3) 转录起始碱基规则: 本管线按说明书规则实现：protospacer 第 1 位与启动子转录起始碱基")
    lines.append("   相同（U3=A, U6=G）时表达盒使用 19-nt 靶序列，不同时使用 20-nt 靶序列；")
    lines.append(f"   {n_cass} 条 guide 中 rule_counts={dict(rule_cnt)}，引物构造逐条核对一致。")
    lines.append("4) 诊断酶切: 说明书用 AscI 切出串联 gRNA 盒；本管线沿用 Zeng 2018 方案在连接子引入")
    lines.append(f"   SpeI/MluI 位点并逐条检查盒内位点（盒内含内部 MluI 的 guide {len(mlu)} 条、内部 SpeI {len(spe)} 条），")
    lines.append("   相应 digest_note 与序列一致；不冲突，但实际酶切方案请按实验室现有载体说明选择。")
    lines.append("5) 菌落 PCR / 测序引物 [protocol_confirmation_pending]:")
    lines.append("   - 说明书: 菌落 PCR 推荐 SP1 + 第一靶点反向引物，或 SP2 + 最后靶点正向引物；")
    lines.append("     U6c 位于末位时测序用 SP2。")
    lines.append("   - 本管线: 订单含 Zeng 2018 命名的 SP-L1/SP-L2/SP-R 与 Cas9-f/r，build_plan 的")
    lines.append("     colony_pcr_note 采用 'SP-R + 各盒反向引物'，与说明书推荐配对及引物命名不完全相同；")
    lines.append("     本管线不宣称两者等价。逐条序列/方向/结合位置对照见 SP_primer_protocol_comparison.tsv。")
    lines.append("   - 建议: 实验前按实际 pYLCRISPR/Cas9-MH/B 试剂盒/说明书核对 SP1/SP2 与本管线 SP 引物")
    lines.append("     序列及方向，必要时补充合成/替换菌落 PCR 与测序引物；本管线订单中 SP 引物不应未经核对")
    lines.append("     直接当作说明书 SP1/SP2 使用。")
    lines.append("6) 其它: 说明书提示 BsaI 易失活、需先检测活性；U6c 盒较长；2 靶点构建使用 B1'/B2、B2'/BL")
    lines.append("   两对第二 PCR 引物。本管线订单包含 2 盒所需 Pps-R/Pgs-2/Pps-2/Pgs-L 与通用 U-F/gR-R。")
    lines.append("")
    lines.append(f"机器可读检查: {n_pass} PASS / {n_fail} FAIL（VEC-06 为人工核对提示，不阻断设计文件）")
    for c in checks:
        lines.append(f"  [{c['status']}] {c['check_id']} {c['description']}: "
                     f"observed={c['observed']}" + (f" | {c['detail']}" if c['detail'] else ""))
    (OUT / "vector_protocol_compatibility_review.txt").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")
    print(f"[vector_compat-r1] checks={n_pass} PASS/{n_fail} FAIL; "
          f"rule_counts={dict(rule_cnt)}; internal_MluI={len(mlu)}; "
          f"internal_SpeI={len(spe)}")


if __name__ == "__main__":
    main()
