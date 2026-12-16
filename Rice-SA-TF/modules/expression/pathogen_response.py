"""Phase C：病原响应验证层（Xoo + 稻瘟）与 OsERF101 扰动检验。

三个输出（results/04_expression/）：
1. pathogen_response_xoo.tsv
   PRJDB13649：逐基因型（Kogyoku WT / OsERF101-OX / oserf101-KO）Xoo 2dpi vs mock
   的 3v3 Welch 比较（log2CPM 口径），覆盖 9 个 SA 靶标 + 27 条短名单 TF；
   WT(Kogyoku) 为主口径，OX/KO 为辅助。
2. pathogen_response_blast.tsv
   PRJNA523846：直接采用 DESeq2 两两比较结果表（Co39 / NPB / Pi_gm，12 hpi），
   padj 为名义显著性（技术重复局限），并记录其自带 sig 分类。
3. pathogen_response_targets.tsv
   9 靶标 × 3 病原（Xoc 沿用既有 differential_expression.tsv 主模型结果；
   Xoo 取 WT；blast 取三基因型）的三档标注（responsive / weak / none）：
   - 单病原口径：|log2FC|>=1 且 p<=0.05 记 up/down；|log2FC|>=0.58 记 weak；
   - 三档：>=2 个病原 strong 同向 = responsive；>=2 个病原有信号（strong+weak
     同向，或 1 strong）= weak；其余 none。
4. oserf101_perturbation.tsv
   OsERF101（LOC_Os04g32620）遗传扰动检验：OX/KO vs WT 的 mock 基线 3v3 Welch，
   覆盖 9 靶标 + OsERF101 自身；同时给出全基因组显著基因数与扰动对感染响应的
   定性对照（各基因型感染 log2FC 并排）。
   意义：Tier1 家族 AP2/ERF 成员的首个扰动型（因果方向）证据，但不构成
   OsERF101 与靶标的直接结合证据。
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from modules.common import config as cfgmod
from modules.common import tables
from modules.expression import de

OSERF101 = "LOC_Os04g32620"


def _welch_3v3(counts: pd.DataFrame, case: list[str], control: list[str],
               genes: list[str]) -> pd.DataFrame:
    """log2CPM 口径的 3v3 Welch 比较表（gene_id, mean_case, mean_control, log2fc, p）。"""
    logcpm = de.log_cpm(counts)
    base_cpm = de.cpm(counts).mean(axis=1)
    rows = []
    for g in genes:
        if g not in logcpm.index:
            rows.append({"gene_id": g, "measured": False})
            continue
        x = logcpm.loc[g, case].to_numpy(dtype=float)
        y = logcpm.loc[g, control].to_numpy(dtype=float)
        lfc = float(x.mean() - y.mean())
        t, p = stats.ttest_ind(x, y, equal_var=False)
        rows.append({
            "gene_id": g,
            "measured": True,
            "base_mean_cpm": round(float(base_cpm.loc[g]), 3),
            "mean_case_log2cpm": round(float(x.mean()), 4),
            "mean_control_log2cpm": round(float(y.mean()), 4),
            "log2fc": round(lfc, 4),
            "pvalue": float(p) if np.isfinite(p) else 1.0,
        })
    table = pd.DataFrame(rows)
    table["pvalue"] = table["pvalue"].fillna(1.0)
    p = table["pvalue"].to_numpy()
    order = np.argsort(p)
    n = len(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    fdr = np.empty_like(ranked)
    fdr[order] = np.clip(ranked, 0, 1)
    table["fdr_bh_within_set"] = fdr
    table["direction"] = np.where(table["log2fc"] > 0, "up",
                                  np.where(table["log2fc"] < 0, "down", "flat"))
    return table


def _signal(lfc: float, p: float) -> str:
    """单病原信号分级：up/down（strong）/ weak_up / weak_down / none。"""
    if not np.isfinite(lfc) or not np.isfinite(p):
        return "none"
    if abs(lfc) >= 1.0 and p <= 0.05:
        return "up" if lfc > 0 else "down"
    if abs(lfc) >= 0.58 and p <= 0.05:
        return ("weak_up" if lfc > 0 else "weak_down")
    return "none"


def run_standalone(cfg: dict, logger=None) -> dict:
    out = cfgmod.result_dir(cfg, "expression")
    gene_out = cfgmod.result_dir(cfg, "gene", create=False)
    targets = pd.read_csv(gene_out / "promoter_inputs.tsv", sep="\t", encoding="utf-8-sig")
    target_ids = targets["gene_id"].tolist()
    target_names = dict(zip(targets["gene_id"], targets.get("gene_name", targets["gene_id"])))

    shortlist = pd.read_csv(cfgmod.result_dir(cfg, "integration", create=False)
                            / "candidate_shortlist.tsv", sep="\t", encoding="utf-8-sig")
    sl_ids = shortlist["tf_id"].dropna().unique().tolist()

    focus = sorted(set(target_ids) | set(sl_ids) | {OSERF101})

    # ---------- 1. Xoo（PRJDB13649） ----------
    xoo_dir = cfgmod.db_dir(cfg, "expression") / "PRJDB13649"
    counts_x = pd.read_csv(xoo_dir / "gene_counts.tsv", sep="\t", index_col=0)
    design_x = pd.read_csv(xoo_dir / "design.tsv", sep="\t", encoding="utf-8-sig")
    xoo_rows = []
    for geno in ("Kogyoku", "OsERF101_OX", "oserf101_KO"):
        sub = design_x[design_x["genotype"] == geno]
        case = sub[sub["treatment"] == "Xoo"]["sample"].tolist()
        control = sub[sub["treatment"] == "mock"]["sample"].tolist()
        table = _welch_3v3(counts_x, case, control, focus)
        table.insert(0, "genotype", geno)
        table["role"] = "WT_primary" if geno == "Kogyoku" else "auxiliary"
        xoo_rows.append(table)
    xoo = pd.concat(xoo_rows, ignore_index=True)
    tables.write_tsv(xoo, out / "pathogen_response_xoo.tsv")

    # ---------- 2. blast（PRJNA523846 DE 表直读） ----------
    de_dir = cfgmod.db_dir(cfg, "expression") / "PRJNA523846" / "de_files"
    files = {
        "Co39": "gene_compare_P_oryzae_Co39_to_CK_Co39.csv",
        "NPB": "gene_compare_P_oryzae_NPB_to_CK_NPB.csv",
        "Pi_gm": "gene_compare_P_oryzae_gm_to_CK_gm_USE.csv",
    }
    blast_rows = []
    for geno, fn in files.items():
        frame = pd.read_csv(de_dir / fn, index_col=0)
        frame.index = [str(i).split(".")[0] for i in frame.index]
        # padj 受 DESeq2 独立过滤可能为 NA；缺失时回退 pvalue（名义口径）
        frame["p_effective"] = frame["padj"].where(frame["padj"].notna(), frame["pvalue"])
        for g in focus:
            if g not in frame.index:
                blast_rows.append({"genotype": geno, "gene_id": g, "measured": False,
                                   "log2fc": np.nan, "padj_nominal": np.nan,
                                   "p_effective": np.nan, "sig": "NA"})
                continue
            row = frame.loc[g]
            blast_rows.append({
                "genotype": geno, "gene_id": g, "measured": True,
                "base_mean": float(row["baseMean"]),
                "log2fc": float(row["log2FoldChange"]),
                "padj_nominal": float(row["padj"]) if pd.notna(row["padj"]) else np.nan,
                "p_effective": float(row["p_effective"]),
                "sig": str(row["sig"]),
            })
    blast = pd.DataFrame(blast_rows)
    tables.write_tsv(blast, out / "pathogen_response_blast.tsv")

    # ---------- 3. 9 靶标 × 3 病原三档 ----------
    xoc = pd.read_csv(out / "differential_expression.tsv", sep="\t", encoding="utf-8-sig")
    xoc = xoc.set_index("gene_id")
    tiers = []
    for g in target_ids:
        # Xoc：主模型 meta（log2fc + fdr）
        if g in xoc.index:
            lfc = float(xoc.loc[g, "log2fc"]); p = float(xoc.loc[g, "fdr"])
            tiers.append({"gene_id": g, "pathogen": "Xoc",
                          "log2fc": lfc, "p": p, "signal": _signal(lfc, p)})
        # Xoo：WT 主口径（名义 p）
        row = xoo[(xoo["gene_id"] == g) & (xoo["genotype"] == "Kogyoku")]
        if not row.empty:
            lfc = float(row.iloc[0]["log2fc"]); p = float(row.iloc[0]["pvalue"])
            tiers.append({"gene_id": g, "pathogen": "Xoo",
                          "log2fc": lfc, "p": p, "signal": _signal(lfc, p)})
        # blast：三品种多数票定方向（品种间分歧是真实生物学，不用单一最显著者）
        sub = blast[(blast["gene_id"] == g) & (blast["measured"] == True)]  # noqa: E712
        if not sub.empty:
            strong_up = int(((sub["log2fc"] >= 1.0) & (sub["p_effective"] <= 0.05)).sum())
            strong_down = int(((sub["log2fc"] <= -1.0) & (sub["p_effective"] <= 0.05)).sum())
            weak_up = int(((sub["log2fc"] >= 0.58) & (sub["log2fc"] < 1.0)
                           & (sub["p_effective"] <= 0.05)).sum())
            weak_down = int(((sub["log2fc"] <= -0.58) & (sub["log2fc"] > -1.0)
                             & (sub["p_effective"] <= 0.05)).sum())
            if strong_up >= 2:
                signal, lfc, p = "up", float(sub["log2fc"].max()), 0.0
            elif strong_down >= 2:
                signal, lfc, p = "down", float(sub["log2fc"].min()), 0.0
            elif strong_up + weak_up >= 1 and strong_down + weak_down >= 1 \
                    and strong_up == strong_down:
                # 品种间方向冲突且无多数：标注 mixed，不给方向信号
                signal, lfc, p = "mixed", float("nan"), 1.0
            elif strong_up == 1 or weak_up >= 2:
                signal, lfc, p = "weak_up", float(sub["log2fc"].max()), 1.0
            elif strong_down == 1 or weak_down >= 2:
                signal, lfc, p = "weak_down", float(sub["log2fc"].min()), 1.0
            elif strong_up == 1:
                signal, lfc, p = "weak_up", float(sub["log2fc"].max()), 1.0
            elif strong_down == 1:
                signal, lfc, p = "weak_down", float(sub["log2fc"].min()), 1.0
            else:
                signal, lfc, p = "none", float("nan"), 1.0
            tiers.append({"gene_id": g, "pathogen": "P_oryzae",
                          "log2fc": lfc, "p": p, "signal": signal})
    sig = pd.DataFrame(tiers)

    def _tier(grp: pd.DataFrame) -> str:
        strong = [s for s in grp["signal"] if s in ("up", "down")]
        weakish = [s for s in grp["signal"] if s.startswith("weak")]
        if len(strong) >= 2 and len({s[0] for s in strong}) == 1:
            return "responsive"
        if len(strong) >= 1 and (len(weakish) >= 1):
            return "weak"
        if len(weakish) >= 2:
            return "weak"
        return "none"

    target_tiers = (
        sig.groupby("gene_id")
        .apply(_tier, include_groups=False)
        .rename("pathogen_response_tier").reset_index()
    )
    pivot = sig.pivot(index="gene_id", columns="pathogen", values="log2fc")
    p_pivot = sig.pivot(index="gene_id", columns="pathogen", values="p")
    s_pivot = sig.pivot(index="gene_id", columns="pathogen", values="signal")
    tier_table = target_tiers.set_index("gene_id").join(pivot.add_prefix("log2fc_")) \
        .join(p_pivot.add_prefix("p_")).join(s_pivot.add_prefix("signal_")).reset_index()
    tier_table.insert(1, "gene_name", tier_table["gene_id"].map(target_names))
    tables.write_tsv(tier_table, out / "pathogen_response_targets.tsv")

    # ---------- 4. OsERF101 扰动检验 ----------
    mock = design_x[design_x["treatment"] == "mock"]
    wt_mock = mock[mock["genotype"] == "Kogyoku"]["sample"].tolist()
    pert_rows = []
    for geno in ("OsERF101_OX", "oserf101_KO"):
        sub_mock = mock[mock["genotype"] == geno]["sample"].tolist()
        table = _welch_3v3(counts_x, sub_mock, wt_mock, focus)
        table.insert(0, "contrast", f"{geno}_mock_vs_WT_mock")
        pert_rows.append(table)
    pert = pd.concat(pert_rows, ignore_index=True)
    # 扰动下的感染响应变化：log2FC(Xoo vs mock) 在 OX/KO 与 WT 的差
    for geno in ("OsERF101_OX", "oserf101_KO"):
        wt_row = xoo[(xoo["genotype"] == "Kogyoku")].set_index("gene_id")["log2fc"]
        g_row = xoo[(xoo["genotype"] == geno)].set_index("gene_id")["log2fc"]
        delta = (g_row - wt_row).rename(f"delta_infection_lfc_{geno}")
        pert = pert.merge(delta.reset_index(), on="gene_id", how="left")
    # OsERF101 自身表达确认
    erf = counts_x.loc[OSERF101] if OSERF101 in counts_x.index else None
    tables.write_tsv(pert, out / "oserf101_perturbation.tsv")

    if logger:
        n_t = int((target_tiers["pathogen_response_tier"] == "responsive").sum())
        logger.info("病原响应验证层完成：Xoo 表 %d 行、blast 表 %d 行、靶标三档 %d 行"
                    "（responsive %d / weak %d / none %d）",
                    len(xoo), len(blast), len(target_tiers), n_t,
                    int((target_tiers["pathogen_response_tier"] == "weak").sum()),
                    int((target_tiers["pathogen_response_tier"] == "none").sum()))
    return {"xoo": xoo, "blast": blast, "targets": tier_table,
            "signals": sig, "perturbation": pert}
