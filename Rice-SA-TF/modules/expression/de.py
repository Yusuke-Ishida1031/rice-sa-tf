"""差异表达计算：原始计数 → CPM → 对数化 → Welch 检验 → BH FDR。

说明
- 使用原始 counts 自行计算，避免依赖 Atlas 内部对比编号，所有中间量可追溯；
- 归一化采用 CPM（测序深度），组间比较在 log2(CPM+0.5) 上进行；
- 显著性用 Welch t 检验（不假设方差齐性），再做 Benjamini-Hochberg 校正；
- 额外统计“有多少个菌株/处理组与该基因同向变化”，作为稳健性指标。
"""
from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from modules.expression.coexpression import _bh


def os_to_loc(rap_msu_path: str | Path) -> dict[str, str]:
    """RAP Os 位点 → MSU LOC_Os 位点（复用 Module 1 的映射表）。"""
    from modules.gene_annotation import rapdb

    mapping = rapdb.load_rap_msu(rap_msu_path)
    return {os_id: loc for loc, os_id in mapping.items()}


def to_locus_matrix(counts: pd.DataFrame, os2loc: dict[str, str],
                    logger=None) -> tuple[pd.DataFrame, int]:
    """把 RAP Os 基因级计数映射到 LOC_Os 并合并同源多行。"""
    ids = counts.index.to_series().astype(str).str.split(".").str[0]
    mapped = ids.map(os2loc)
    keep = mapped.notna()
    dropped = int((~keep).sum())
    frame = counts.loc[keep.to_numpy()].copy()
    frame.index = mapped[keep].to_numpy()
    frame = frame.groupby(level=0).sum()
    if logger:
        logger.info("  计数表映射到 LOC_Os：保留 %d 行，未映射 %d 行（tRNA/转座子等）",
                    frame.shape[0], dropped)
    return frame, dropped


def cpm(counts: pd.DataFrame) -> pd.DataFrame:
    library = counts.sum(axis=0).replace(0, np.nan)
    return counts.divide(library, axis=1) * 1e6


def log_cpm(counts: pd.DataFrame, prior: float = 0.5) -> pd.DataFrame:
    return np.log2(cpm(counts) + prior)


def split_groups(design: pd.DataFrame, factor: str,
                 control_value: str = "mock") -> tuple[list[str], list[str], dict[str, list[str]]]:
    """按因子取值分组；control_value 为子串匹配（不区分大小写）。"""
    if factor not in design.columns:
        raise KeyError(f"样本设计表中缺少因子 {factor}，可用列：{list(design.columns)}")
    values = design[factor].astype(str)
    is_control = values.str.lower().str.contains(str(control_value).lower(), regex=False)
    control = design.loc[is_control, "sample"].tolist()
    case = design.loc[~is_control, "sample"].tolist()
    groups = {
        value: frame["sample"].tolist()
        for value, frame in design.groupby(values, sort=True)
    }
    return case, control, groups


def strain_consistency(logcpm: pd.DataFrame, groups: dict[str, list[str]],
                       control: list[str], threshold: float = 0.5) -> pd.DataFrame:
    """统计每个基因在各处理组（相对对照）同向变化的组数。"""
    baseline = logcpm[control].mean(axis=1)
    ups, downs = [], []
    treated = []
    for value, samples in groups.items():
        if set(samples).issubset(set(control)) or not samples:
            continue
        treated.append(value)
        delta = logcpm[samples].mean(axis=1) - baseline
        ups.append((delta >= threshold).astype(int).rename(value))
        downs.append((delta <= -threshold).astype(int).rename(value))
    if not treated:
        empty = pd.DataFrame(index=logcpm.index)
        empty["n_strains_up"] = 0
        empty["n_strains_down"] = 0
        empty["n_strains_total"] = 0
        return empty
    up = pd.concat(ups, axis=1).sum(axis=1)
    down = pd.concat(downs, axis=1).sum(axis=1)
    return pd.DataFrame({
        "n_strains_up": up.astype(int),
        "n_strains_down": down.astype(int),
        "n_strains_total": len(treated),
    })


def differential(counts: pd.DataFrame, logcpm: pd.DataFrame, design: pd.DataFrame,
                 factor: str, control_value: str = "mock",
                 min_cpm: float = 1.0, min_fc: float = 1.0,
                 fdr_threshold: float = 0.05, consistency_fc: float = 0.5) -> pd.DataFrame:
    """返回基因级差异表达表（LOC_Os 为行）。"""
    case, control, groups = split_groups(design, factor, control_value)
    if not case or not control:
        raise ValueError(f"分组失败：case={len(case)}，control={len(control)}")

    base_cpm = cpm(counts).mean(axis=1)
    tested = base_cpm[base_cpm >= min_cpm].index
    sub = logcpm.loc[tested]

    case_mean = sub[case].mean(axis=1)
    control_mean = sub[control].mean(axis=1)
    log2fc = case_mean - control_mean

    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        # 近乎恒定的基因会触发精度警告，其 p 值本就接近 1，不影响筛选
        warnings.filterwarnings("ignore", message=".*Precision loss.*")
        t_stat, pvalue = stats.ttest_ind(sub[case].to_numpy(), sub[control].to_numpy(),
                                         axis=1, equal_var=False, nan_policy="omit")
    pvalue = np.nan_to_num(np.asarray(pvalue, dtype=float), nan=1.0)

    table = pd.DataFrame({
        "gene_id": tested,
        "base_mean_cpm": base_cpm.loc[tested].round(3).to_numpy(),
        "mean_case_log2cpm": case_mean.round(4).to_numpy(),
        "mean_control_log2cpm": control_mean.round(4).to_numpy(),
        "log2fc": log2fc.round(4).to_numpy(),
        "t_statistic": np.round(np.asarray(t_stat, dtype=float), 4),
        "pvalue": pvalue,
    })
    table["fdr"] = _bh(table["pvalue"].to_numpy())
    table["significant"] = (table["fdr"] <= fdr_threshold) & (table["log2fc"].abs() >= min_fc)

    consistency = strain_consistency(logcpm.loc[tested], groups, control, consistency_fc)
    table = table.merge(consistency, left_on="gene_id", right_index=True, how="left")
    table[["n_strains_up", "n_strains_down", "n_strains_total"]] = \
        table[["n_strains_up", "n_strains_down", "n_strains_total"]].fillna(0).astype(int)
    table["n_case_samples"] = len(case)
    table["n_control_samples"] = len(control)
    return table.sort_values(["fdr", "log2fc"], ascending=[True, False]).reset_index(drop=True)


def per_strain_effects(logcpm: pd.DataFrame, design: pd.DataFrame, factor: str,
                       control_value: str = "mock") -> pd.DataFrame:
    """逐处理组 vs 对照的效应量与 95% 置信区间（Welch 标准误，t 分布）。

    保留每个菌株的独立估计，避免把所有处理合并后掩盖实验结构。
    """
    _, control, groups = split_groups(design, factor, control_value)
    baseline = logcpm[control].mean(axis=1)
    ctrl_var = logcpm[control].var(axis=1, ddof=1)
    n_ctrl = len(control)
    rows = []
    for value, samples in groups.items():
        if set(samples).issubset(set(control)) or not samples:
            continue
        case_mean = logcpm[samples].mean(axis=1)
        case_var = logcpm[samples].var(axis=1, ddof=1)
        n_case = len(samples)
        delta = case_mean - baseline
        se = np.sqrt(case_var / max(n_case, 1) + ctrl_var / max(n_ctrl, 1))
        with np.errstate(divide="ignore", invalid="ignore"):
            df = se ** 4 / (
                (case_var / max(n_case, 1)) ** 2 / max(n_case - 1, 1)
                + (ctrl_var / max(n_ctrl, 1)) ** 2 / max(n_ctrl - 1, 1)
            )
        tcrit = stats.t.ppf(0.975, df.fillna(1.0).clip(lower=1.0))
        half = (tcrit * se).replace([np.inf, -np.inf], np.nan)
        frame = pd.DataFrame({
            "gene_id": delta.index,
            "group": value,
            "log2fc": delta.round(4).to_numpy(),
            "ci_low": (delta - half).round(4).to_numpy(),
            "ci_high": (delta + half).round(4).to_numpy(),
            "se": se.round(4).to_numpy(),
            "n_case": n_case,
            "n_control": n_ctrl,
        })
        rows.append(frame)
    if not rows:
        return pd.DataFrame(columns=["gene_id", "group", "log2fc", "ci_low", "ci_high",
                                     "se", "n_case", "n_control"])
    out = pd.concat(rows, ignore_index=True)
    out["ci_low"] = out["ci_low"].fillna(out["log2fc"])
    out["ci_high"] = out["ci_high"].fillna(out["log2fc"])
    out["direction"] = np.where(out["log2fc"] > 0, "up", np.where(out["log2fc"] < 0, "down", "flat"))
    out["ci_excludes_zero"] = (out["ci_low"] > 0) | (out["ci_high"] < 0)
    return out


def differential_meta(counts: pd.DataFrame, logcpm: pd.DataFrame, design: pd.DataFrame,
                      factor: str, control_value: str = "mock",
                      min_cpm: float = 1.0, min_fc: float = 1.0,
                      fdr_threshold: float = 0.05) -> pd.DataFrame:
    """逐处理组（菌株）比较 + 共享对照随机效应 meta 合并，作为 DE 主模型。

    为什么不用 30 vs 3 的合并 Welch：
    - 30 个处理样本来自 10 个菌株 × 3 重复，共享 3 个 mock，不是 30 个独立重复；
    - 直接合并会把处理样本数当成独立样本数，p 值被严重高估。

    实现（对应输出列 model = per_strain_random_effects_meta）：
    1. 每个菌株单独与 mock 做 3 vs 3 的 Welch t 检验，得到各菌株的 log2FC 与 p 值；
    2. 合并效应量取各菌株 log2FC 的未加权均值，方差为
       (Σ(var_i + τ²) + k(k-1)·Cov)/k²；其中 var_i = Var(case_i)/n_case + Var(mock)/n_ctrl，
       Cov = Var(mock)/n_ctrl，用于修正多个菌株共用同一组 mock 带来的协方差；
    3. τ² 用 DerSimonian–Laird 法估计（Q 统计量基于未加权总均值），加回方差以吸收菌株间异质性；
    4. z = 合并效应/√var_mean；p 由 **t 分布** 得到，自由度用 Satterthwaite 合成：
       var_mean 是若干样本方差的线性组合，每个 case_var_i 与 ctrl_var 只有 n-1=2 的自由度，
       用正态参考会严重高估显著性（旧实现 p 可低至 1e-104）。df 由
       df = 2·var_mean² / Var(var_mean) 计算，k=1 时自然退化为 Welch 自由度；
    5. 同时保留同向菌株数（n_strains_up/down）、菌株间 log2FC 标准差与 I²，
       使“菌株间是否一致”可被直接检查。

    注意：这不是 Stouffer z 值合并，合并的是效应量（log2FC）；
    t_statistic 列实际存放的是上述 z 值。
    """
    case, control, groups = split_groups(design, factor, control_value)
    if not case or not control:
        raise ValueError(f"分组失败：case={len(case)}，control={len(control)}")

    base_cpm = cpm(counts).mean(axis=1)
    tested = base_cpm[base_cpm >= min_cpm].index
    sub = logcpm.loc[tested]

    effect_frames = []
    for value, samples in groups.items():
        if set(samples).issubset(set(control)) or not samples:
            continue
        effect_frames.append(pd.DataFrame({
            "gene_id": tested,
            "group": value,
            "log2fc": sub[samples].mean(axis=1).to_numpy() - sub[control].mean(axis=1).to_numpy(),
        }))
    if not effect_frames:
        raise ValueError("没有可用的处理组")

    effects = pd.concat(effect_frames, ignore_index=True)
    fc = effects.pivot(index="gene_id", columns="group", values="log2fc").reindex(tested)
    k = fc.notna().sum(axis=1).clip(lower=1)

    # 共同对照下的效应量方差结构：
    # 每个菌株的 log2FC_i 方差 = Var(case_i)/n_case_i + Var(mock)/n_ctrl；
    # 10 个菌株共用同一组 mock，因此彼此存在协方差 Cov = Var(mock)/n_ctrl。
    # 合并均值方差必须加上 k(k-1)·Cov，否则会把共享对照当成独立重复。
    # v2.5 修复：n_case_i 逐组取值，不再假设各处理组样本数平衡
    #（当前数据 10 菌株×3 重复平衡，结果与旧实现一致；不平衡设计下旧实现会算错）。
    n_case_map = {value: len(groups[value]) for value in groups}
    n_ctrl = len(control)
    case_var = pd.DataFrame(index=fc.index)
    for value in fc.columns:
        case_var[value] = sub[groups[value]].var(axis=1, ddof=1).to_numpy()
    ctrl_var = sub[control].var(axis=1, ddof=1)
    ctrl_term = ctrl_var.div(n_ctrl)
    # 必须按行对齐 Series，否则 pandas 会把 mock 方差对齐到菌株列，产生 NaN
    var_i = pd.DataFrame(index=fc.index)
    for value in fc.columns:
        var_i[value] = case_var[value] / n_case_map[value] + ctrl_term
    cov = ctrl_term
    mean_fc = fc.mean(axis=1)

    # DerSimonian-Laird 随机效应：菌株间异质性大时，把 τ² 加回方差，
    # 避免固定效应把“10 个菌株方向一致但幅度差异大”误判为极显著。
    w = 1.0 / var_i.clip(lower=1e-12)
    q_stat = (w * (fc.sub(mean_fc, axis=0) ** 2)).sum(axis=1, skipna=True)
    df_q = (k - 1).clip(lower=1)
    c_term = w.sum(axis=1) - (w ** 2).sum(axis=1) / w.sum(axis=1).clip(lower=1e-12)
    tau2 = ((q_stat - df_q) / c_term.clip(lower=1e-12)).clip(lower=0).fillna(0.0)
    var_total = var_i.add(tau2, axis=0)
    var_mean = (var_total.sum(axis=1) + k * (k - 1) * cov) / (k ** 2)
    # var_mean 的零方差保护：完全恒定的基因给 p=1，而不是 inf/NaN
    var_mean = var_mean.where(var_mean > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        z_combined = mean_fc / np.sqrt(var_mean)

    # --- Satterthwaite 自由度 ---
    # var_mean = Σ_i case_var_i/(n_case_i·k²) + ctrl_var/n_ctrl + Στ²/k²
    # τ² 按已知量处理（不消耗自由度）；case_var_i 与 ctrl_var 各只有 n-1 个自由度。
    # df = 2·S² / Var(S)，Var(s²)=2σ⁴/df。n_case_i 逐组取值（v2.5，同上）。
    a_ctrl = 1.0 / n_ctrl
    var_s = a_ctrl ** 2 * 2.0 * (ctrl_var ** 2) / max(n_ctrl - 1, 1)
    for value in fc.columns:
        n_i = n_case_map[value]
        a_case_i = 1.0 / (n_i * (k ** 2))
        var_s = var_s + a_case_i ** 2 * 2.0 * (case_var[value] ** 2) / max(n_i - 1, 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        df_satt = 2.0 * (var_mean ** 2) / var_s.replace(0, np.nan)
    df_satt = df_satt.fillna(1.0).clip(lower=1.0)

    p_combined = 2.0 * stats.t.sf(np.abs(z_combined), df_satt)
    p_combined = np.nan_to_num(np.asarray(p_combined, dtype=float), nan=1.0)

    strain_sd = fc.std(axis=1, ddof=1)
    n_up = (fc > 0).sum(axis=1).astype(int)
    n_down = (fc < 0).sum(axis=1).astype(int)
    i2 = np.where(q_stat > 0, ((q_stat - (k - 1)).clip(lower=0) / q_stat) * 100, 0.0)

    table = pd.DataFrame({
        "gene_id": tested,
        "base_mean_cpm": base_cpm.loc[tested].round(3).to_numpy(),
        "mean_case_log2cpm": sub[case].mean(axis=1).round(4).to_numpy(),
        "mean_control_log2cpm": sub[control].mean(axis=1).round(4).to_numpy(),
        "log2fc": mean_fc.round(4).to_numpy(),
        "t_statistic": np.round(np.asarray(z_combined, dtype=float), 4),
        "df_satterthwaite": np.round(np.asarray(df_satt, dtype=float), 3),
        "pvalue": np.asarray(p_combined, dtype=float),
        "n_strains_up": n_up.to_numpy(),
        "n_strains_down": n_down.to_numpy(),
        "n_strains_total": k.to_numpy(),
        "strain_log2fc_sd": np.round(strain_sd.to_numpy(), 4),
        "tau2": np.round(tau2.to_numpy(), 6),
        "i2_percent": np.round(i2, 2),
        "n_case_samples": len(case),
        "n_control_samples": len(control),
        "n_analysis_units": int(k.max()),
        "model": "per_strain_random_effects_meta",
    })
    table["fdr"] = _bh(table["pvalue"].to_numpy())
    table["significant"] = (table["fdr"] <= fdr_threshold) & (table["log2fc"].abs() >= min_fc)
    return table.sort_values(["fdr", "log2fc"], ascending=[True, False]).reset_index(drop=True)


def summarise(table: pd.DataFrame, target_ids: list[str], top_n: int = 20) -> pd.DataFrame:
    """目标基因 DE 摘录 + 全基因组显著基因数概览。"""
    rows = []
    total = len(table)
    n_sig = int(table["significant"].sum())
    rows.append({"item": "tested_genes", "value": total, "note": f"CPM 过滤后参与检验的基因数"})
    rows.append({"item": "significant_genes", "value": n_sig,
                 "note": f"FDR<=阈值且 |log2FC|>=阈值；占 {n_sig / max(total, 1):.1%}"})
    rows.append({"item": "up_regulated", "value": int(((table["significant"]) & (table["log2fc"] > 0)).sum())})
    rows.append({"item": "down_regulated", "value": int(((table["significant"]) & (table["log2fc"] < 0)).sum())})
    return pd.DataFrame(rows)
