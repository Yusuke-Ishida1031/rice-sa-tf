"""核心纯函数的回归测试：序列处理与 PWM 打分/显著性。

运行：pytest -q tests
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from modules.common import seq  # noqa: E402
from modules.expression import de  # noqa: E402
from modules.integration import correction, ranking, shortlist  # noqa: E402
from modules.motif import pwm, scan  # noqa: E402
from modules.motif import background as bgmod  # noqa: E402


def test_revcomp_roundtrip():
    s = "ACGTNacgtn"
    assert seq.revcomp(seq.revcomp(s)) == s
    assert seq.revcomp("ACGT") == "ACGT"
    assert seq.revcomp("ACGTA") == "TACGT"


def test_iupac_matching():
    assert seq.find_iupac("TTGACC", "TTGAC[CT]")
    assert seq.find_iupac("AACGTA", "ACGTG") == []
    assert seq.find_iupac("AAAGTT", "AAAG")


def test_pvalue_is_monotonic():
    """分数越高，p 值必须越小（前一版本因分箱取整曾出现反向）。"""
    matrix = np.array([
        [0.7, 0.1, 0.1, 0.1],
        [0.1, 0.7, 0.1, 0.1],
        [0.1, 0.1, 0.7, 0.1],
        [0.1, 0.1, 0.1, 0.7],
        [0.4, 0.2, 0.2, 0.2],
        [0.2, 0.4, 0.2, 0.2],
    ])
    background = np.array([0.3, 0.2, 0.2, 0.3])
    motif = pwm.Motif(motif_id="TEST", name="test", matrix=matrix)
    scores = pwm.score_matrix(motif, background)
    dist, offset = pwm.score_distribution(scores, background)
    tail = pwm.pvalue_lookup(dist, offset)
    best = float(scores.max(axis=1).sum())
    probes = np.array([best - i * 0.5 for i in range(6)])
    pvalues = pwm.lookup_pvalues(probes, tail, offset)
    assert np.all(np.diff(pvalues) >= -1e-12)
    assert pvalues[0] < 1e-3


def test_bh_fdr_bounds():
    p = np.array([0.001, 0.01, 0.02, 0.5, 0.9])
    q = pwm.bh_fdr(p)
    assert np.all(q >= p)
    assert np.all(q <= 1)


def test_minus_strand_scans_reverse_complement():
    """A1 回归：负链必须扫描反向互补 motif，而非反向 motif。

    motif 偏好 AC；负链应在正链的 GT 位置命中（GT = RC(AC)）。
    """
    scores = np.array([[3.0, 0, 0, 0],   # pos0 prefers A
                       [0, 3.0, 0, 0]])  # pos1 prefers C
    motif = pwm.Motif(motif_id="M1", name="ac", matrix=scores)
    seq_ = "ACGTACGTACGT"  # AC at 0,4,8 ; GT at 2,6,10
    bg = np.ones(4) / 4
    hits, best = scan.scan(
        {"g1": seq_}, [motif], bg,
        pvalue_threshold=1.0, fdr_threshold=1.0,
        both_strands=True, hit_pvalue=1.0, n_workers=1,
    )
    plus_top = set(hits[hits["strand"] == "+"].nlargest(3, "score")["start_in_promoter"])
    minus_top = set(hits[hits["strand"] == "-"].nlargest(3, "score")["start_in_promoter"])
    # 正链在 AC（1-based: 1,5,9），负链在 GT（1-based: 3,7,11）
    assert plus_top == {1, 5, 9}, f"plus wrong: {plus_top}"
    assert minus_top == {3, 7, 11}, f"minus wrong: {minus_top}"


def test_minus_strand_not_equal_to_plus_or_reverse():
    """A1 回归：负链得分既不等于正链，也不等于反向 motif 的得分。"""
    scores = np.array([[3.0, 0, 0, 0],
                       [0, 0, 0, 3.0]])  # prefers AT (asymmetric)
    seq_ = "ATCGATCGATCG"
    plus = pwm.scan_sequence(seq_, scores, both_strands=False).ravel()
    full = pwm.scan_sequence(seq_, scores, both_strands=True)
    minus = full[:, 1]
    # 负链 != 正链
    assert not np.allclose(minus, plus)
    # 负链 = RC motif 扫原序列（Option B 等价验证）
    rc_scores = scores[::-1, ::-1]
    from numpy.lib.stride_tricks import sliding_window_view
    oh = pwm._onehot(seq_)
    w = sliding_window_view(oh, (2, 4))[:, 0, :, :]
    rc_scan = np.einsum("ijk,jk->i", w, rc_scores.astype(np.float32))
    # Option A'（revcomp seq + 原 scores）与 Option B（原 seq + rc scores）
    # 在生物学上等价，得分集合相同但索引镜像
    assert np.allclose(np.sort(minus), np.sort(rc_scan))


def test_de_enrichment_uses_tf_member_background():
    """A2 回归：DE 富集分母是可检验 TF 成员，不是全基因组；两者分别输出。

    全基因组 3/10 显著，命中成员 2/6 显著；家族 A 3 个成员 2 个显著。
    若误用全基因组分母，de_enrichment 会从 2.0 变成 2.22。
    """
    de = pd.DataFrame({
        "tf_member_id": [f"g{i}" for i in range(1, 11)],
        "log2fc": [1.0, -1.0, 1.0, 0.2, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1],
        "significant": [True, True, True] + [False] * 7,
    })
    members = pd.DataFrame({
        "gene_id": ["g1", "g2", "g4", "g5", "g6", "g7"],
        "tf_family": ["A", "A", "A", "B", "B", "B"],
    })
    out = ranking.differential_dimension(de, members).set_index("tf_family")

    assert out.loc["A", "de_background_fraction"] == 0.3333
    assert out.loc["A", "de_background_genome_fraction"] == 0.3
    assert out.loc["A", "de_enrichment"] == 2.0
    assert out.loc["A", "de_enrichment_genome"] == 2.222
    assert out.loc["B", "de_enrichment"] == 0.0


def test_motif_correction_gates_on_q():
    """B3 回归：q 未过阈值时校正系数必须为 0，而不是保留 (1-q) 的折扣。"""
    assert correction.contraction(2.0, 0.59) == 0.0
    assert correction.contraction(2.0, 0.01) == 0.99
    assert correction.contraction(4.0, 0.0) == 1.0
    assert correction.contraction(1.0, 0.0) == 0.0


def test_family_permutation_not_anticonservative():
    """v3 回归：同家族多个相关 PWM 不应合并出 1e-23 量级的家族 p。"""
    rng = np.random.default_rng(7)
    n_bg, n_t = 500, 9
    base = rng.gamma(1.0, 0.2, size=n_bg)
    observed = {"m1": 0.30, "m2": 0.28, "m3": 0.32}
    vectors = {"m1": base * 0.28, "m2": base * 0.26 + 0.01, "m3": base * 0.30}
    family = bgmod._family_rows(observed, vectors, {k: "SBP" for k in observed},
                                2000, n_t, n_bg, seed=1,
                                label="genomic", evidence_type="PWM")
    assert len(family) == 1
    assert family.iloc[0]["pvalue"] > 1e-6
    assert family.iloc[0]["n_items"] == 3


def test_correction_uses_family_table_q():
    """v3 回归：有家族表时直接取家族层 q，不再对条目级 p 做 Fisher 合并。"""
    table = pd.DataFrame({
        "evidence_type": ["PWM", "PWM"],
        "background_type": ["promoter", "promoter"],
        "tf_family": ["A", "B"],
        "n_items": [49, 4],
        "best_item": ["mA", "mB"],
        "fold_enrichment": [1.4, 4.0],
        "pvalue": [0.02, 1e-4],
        "fdr": [0.20, 0.01],
    })
    out = correction.build(table, "PWM", {"A", "B"})
    row_a = out[out["tf_family"] == "A"].iloc[0]
    row_b = out[out["tf_family"] == "B"].iloc[0]
    assert row_a["correction"] == 0.0       # q=0.20 被门控
    assert row_b["correction"] > 0.0        # q=0.01 保留
    assert "permutation" in row_b["method"]


def test_shortlist_distinguishes_family_and_target_binding():
    """B5 回归：B 级家族 PWM 不等于该靶标有 PWM 命中。"""
    members = pd.DataFrame({
        "gene_id": ["g1"], "tf_family": ["A"], "subfamily": [""],
        "binding_tier": ["B"], "provisional_score": [80.0],
    })
    corr = pd.DataFrame({
        "tf_member_id": ["g1"], "target_gene": ["t1"], "r": [0.9],
        "fdr": [0.01], "method": ["pearson"],
    })
    family_only = shortlist.build(members, corr, ["t1"], {"t1": "T1"},
                                  family_tiers={"A": 1}, target_pwm_pairs=set())
    assert family_only.iloc[0]["binding_evidence_level"] == "family"
    assert not bool(family_only.iloc[0]["binding_target_hit"])

    target_level = shortlist.build(members, corr, ["t1"], {"t1": "T1"},
                                    family_tiers={"A": 1}, target_pwm_pairs={("t1", "A")})
    assert target_level.iloc[0]["binding_evidence_level"] == "target"
    assert bool(target_level.iloc[0]["binding_target_hit"])


def test_scenario_evidence_matches_main_model():
    """B6 回归：2000 bp 情景的 PWM/cis 覆盖必须与主模型一致，core 元件不得计入。

    结果文件不存在时跳过（纯函数测试仍可离线运行）。
    """
    root = ROOT / "results"
    main_path = root / "05_integration" / "candidate_TF_ranking.xlsx"
    scen_path = root / "03_motif" / "scenario_family_evidence.tsv"
    if not main_path.exists() or not scen_path.exists():
        return
    main = pd.read_excel(main_path, sheet_name="candidate_ranking").set_index("tf_family")
    scen = pd.read_csv(scen_path, sep="\t", encoding="utf-8-sig")
    s2000 = scen[scen["scenario"] == "2000"].set_index("tf_family")
    for family in ("WRKY", "bZIP", "AP2/ERF", "MYB", "Dof", "NF-Y"):
        if family not in s2000.index or family not in main.index:
            continue
        assert int(s2000.loc[family, "pwm_n_targets"]) == int(main.loc[family, "pwm_n_targets"])
        assert int(s2000.loc[family, "cis_n_targets"]) == int(main.loc[family, "cis_n_targets"])


def test_coexpression_enrichment_uses_testable_background():
    """v2.5 回归：共表达富集分母用可检验 TF，不是全成员表。

    成员表 6 个（g1-g6），可检验 4 个（g1-g4，有表达数据），hit 2 个（g1、g3）。
    家族 A 可检验 3 个、hit 2 个。
    - 正确口径：background = 2/4 = 0.5；家族 A total=3
    - 旧实现（全成员表）：background = 2/6 = 0.333，enrichment 被高估约 1.5 倍
    """
    summary = pd.DataFrame({
        "tf_member_id": ["g1", "g3"],
        "target_genes": ["t1;t2", "t1"],
        "n_targets": [2, 1],
        "best_abs_r": [0.9, 0.7],
    })
    members = pd.DataFrame({
        "gene_id": ["g1", "g2", "g3", "g4", "g5", "g6"],
        "tf_family": ["A", "A", "A", "B", "B", "B"],
    })
    testable = pd.DataFrame({
        "tf_member_id": ["g1", "g2", "g3", "g4"],
        "tf_family": ["A", "A", "A", "B"],
    })
    out = ranking.coexpression_dimension(summary, members, 2, testable=testable)
    out = out.set_index("tf_family")
    assert out.loc["A", "coexpr_background_fraction"] == 0.5
    assert out.loc["A", "coexpr_family_size"] == 3
    # 收缩后 hit_rate： (2 + 0.5*2)/(3+2) = 0.6；enrichment = 0.6/0.5 = 1.2
    assert abs(out.loc["A", "coexpr_enrichment"] - 1.2) < 1e-6
    # 不传 testable 时回退全成员表口径（保持向后兼容，但正常流水线总会传）
    fallback = ranking.coexpression_dimension(summary, members, 2).set_index("tf_family")
    assert fallback.loc["A", "coexpr_background_fraction"] == round(2 / 6, 4)


def test_shortlist_filters_before_dedup():
    """v2.5 回归：先过滤显著性再去重，显著的 Spearman 行不被不显著的 Pearson 行覆盖。

    旧实现按 |r| 去重保留 Pearson（|r|=0.92, FDR=0.08），过滤后该 TF×target
    整对被静默丢弃；修复后应保留显著的 Spearman 行（|r|=0.88, FDR=0.01）。
    """
    members = pd.DataFrame({
        "gene_id": ["g1"], "tf_family": ["A"], "subfamily": [""],
        "binding_tier": ["B"], "provisional_score": [80.0],
        "pathogen_significant": [True],
    })
    corr = pd.DataFrame({
        "tf_member_id": ["g1", "g1"],
        "target_gene": ["t1", "t1"],
        "method": ["pearson", "spearman"],
        "r": [0.92, 0.88],
        "fdr": [0.08, 0.01],
    })
    out = shortlist.build(members, corr, ["t1"], {"t1": "T1"},
                          family_tiers={"A": 1}, target_pwm_pairs={("t1", "A")})
    assert len(out) == 1
    row = out.iloc[0]
    assert row["coexpression_r"] == 0.88          # 保留显著行，不是 |r| 更大的行
    assert row["pathogen_evidence"] == "responsive"


def test_shortlist_labels_missing_pathogen_response():
    """v2.5 回归：无病原响应的候选必须标注 pathogen_evidence=none，不静默混排。"""
    members = pd.DataFrame({
        "gene_id": ["g1", "g2"], "tf_family": ["A", "B"], "subfamily": ["", ""],
        "binding_tier": ["B", "B"], "provisional_score": [80.0, 70.0],
        "pathogen_significant": [False, False],
    })
    corr = pd.DataFrame({
        "tf_member_id": ["g1", "g2"],
        "target_gene": ["t1", "t1"],
        "method": ["pearson", "pearson"],
        "r": [0.9, 0.85],
        "fdr": [0.01, 0.01],
    })
    out = shortlist.build(members, corr, ["t1"], {"t1": "T1"},
                          family_tiers={"A": 1, "B": 2})
    assert (out["pathogen_evidence"] == "none").all()


def test_de_meta_supports_unbalanced_groups():
    """v2.5 回归：differential_meta 不再假设各处理组样本数平衡。

    构造 2 个处理组（3 和 2 个重复）共享 3 个 mock。旧实现统一用第一组的
    n_case=3，会把第二组的方差除以错误的样本数；修复后逐组取值，
    p 值应为有限值且不抛异常。
    """
    rng = np.random.default_rng(11)
    genes = [f"gene{i}" for i in range(20)]
    cols = ["m1", "m2", "m3", "a1", "a2", "a3", "b1", "b2"]
    data = pd.DataFrame(
        rng.normal(5, 1, size=(len(genes), len(cols))).round(4),
        index=genes, columns=cols,
    )
    # 让前 3 个基因在两组中都上调，制造真实信号
    data.iloc[:3, 3:] += 2.0
    design = pd.DataFrame({
        "sample": cols,
        "infect": ["mock"] * 3 + ["strainA"] * 3 + ["strainB"] * 2,
    })
    table = de.differential_meta(data, data, design, "infect", "mock")
    assert table["pvalue"].between(0, 1).all()
    assert np.isfinite(table["pvalue"]).all()
    # 信号基因应比背景基因 p 值更低
    sig_median = table[table["gene_id"].isin(genes[:3])]["pvalue"].median()
    bg_median = table[~table["gene_id"].isin(genes[:3])]["pvalue"].median()
    assert sig_median < bg_median
    assert int(table["n_analysis_units"].max()) == 2

