"""病原转录组数据接入：PRJDB13649（Xoo）与 PRJNA523846（稻瘟菌）落库。

两个数据集均由外部提供（老师转发），接入流程：
- PRJDB13649：DDBJ/NCBI 公开数据的转录本级 count 矩阵（Kogyoku WT / OsERF101-OX /
  oserf101-KO × Xoo T7174 2dpi / mock × 3 重复，18 样本）。RAP 转录本 ID
  （Os01t0100100-01）先折叠为 RAP 基因位点（Os01g0100100），再经 RAP-MSU 映射
  合并到 LOC_Os 基因级。
- PRJNA523846：GSE126961 的 DESeq2 两两比较结果表（Co39 / NPB / Pi_gm ×
  P. oryzae 12hpi / mock × 3 重复，18 样本）。三个 within-genotype 比较表各含
  感染组与 mock 组的原始 counts 列，据此重建完整 18 样本 counts 矩阵；
  gene_id 后缀 ".MSUv7.0" 去除后与 LOC_Os 口径一致。

输出（database/expression/<dataset>/）：
- gene_counts.tsv：基因级 counts 矩阵
- design.tsv：样本设计表（sample / genotype / treatment / group / replicate）
- counts_summary.tsv：每样本 assigned_reads 与 genes_detected
"""
from __future__ import annotations

import csv
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd

from modules.expression.de import os_to_loc


def _tx_to_rap_gene(tx_id: str) -> str:
    """RAP 转录本 ID（Os01t0100100-01）→ RAP 基因位点（Os01g0100100）。"""
    gene = tx_id.split("-")[0]
    if len(gene) > 4 and gene[4] == "t":
        gene = gene[:4] + "g" + gene[5:]
    return gene


def _short_sample(raw: str) -> str:
    """'RNAseq_of_Kogyoku_2_d_after_Xoo_T7174_1' → 'Kogyoku_Xoo_1' 等。"""
    s = re.sub(r"^RNAseq_of_", "", raw)
    s = re.sub(r"_?2_d_after_?", "_", s)
    s = s.replace("Xoo_T7174", "Xoo").replace("ck", "mock")
    return s


def ingest_prjdb13649(matrix_csv: str | Path, rap_msu_path: str | Path,
                      out_dir: str | Path) -> dict:
    """PRJDB13649 转录本矩阵 → LOC 基因级 counts 落库。"""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    os2loc = os_to_loc(rap_msu_path)

    raw = pd.read_csv(matrix_csv, index_col=0)
    raw.index = [_tx_to_rap_gene(str(i).split(":")[-1]) for i in raw.index]

    samples = {s: _short_sample(s) for s in raw.columns}
    raw.columns = [samples[c] for c in raw.columns]

    # 转录本 → RAP 基因求和，再映射 LOC 合并（与 de.to_locus_matrix 同口径）
    rap = raw.groupby(level=0).sum()
    keep = pd.Series(rap.index.map(os2loc), index=rap.index)
    counts = rap.loc[keep.notna().to_numpy()].copy()
    counts.index = keep.dropna().to_numpy()
    counts = counts.groupby(level=0).sum().astype(int)
    counts = counts[sorted(counts.columns)]

    counts.to_csv(out_dir / "gene_counts.tsv", sep="\t")

    design_rows = []
    for col in counts.columns:
        genotype, treatment, rep = col.rsplit("_", 2)
        design_rows.append({
            "sample": col,
            "genotype": genotype,
            "treatment": "Xoo" if treatment.lower() == "xoo" else "mock",
            "group": f"{genotype}_{treatment}",
            "replicate": int(rep),
        })
    design = pd.DataFrame(design_rows)
    design.to_csv(out_dir / "design.tsv", sep="\t", index=False)

    summary = pd.DataFrame({
        "sample": counts.columns,
        "assigned_reads": counts.sum(axis=0).to_numpy(dtype=int),
        "genes_detected": (counts > 0).sum(axis=0).to_numpy(dtype=int),
    })
    summary.to_csv(out_dir / "counts_summary.tsv", sep="\t", index=False)

    return {
        "dataset": "PRJDB13649",
        "n_samples": counts.shape[1],
        "n_genes": counts.shape[0],
        "n_transcripts_raw": int(raw.shape[0]),
        "n_rap_genes_raw": int(rap.shape[0]),
        "n_unmapped_rap_genes": int((~keep.notna()).sum()),
        "replicate_correlation_min": _min_replicate_r(counts, design),
    }


def ingest_prjna523846(de_dir: str | Path, out_dir: str | Path) -> dict:
    """PRJNA523846 三个 within-genotype DE 表 → 重建 18 样本 counts 矩阵落库。"""
    de_dir = Path(de_dir)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    files = {
        "Co39": "gene_compare_P_oryzae_Co39_to_CK_Co39.csv",
        "NPB": "gene_compare_P_oryzae_NPB_to_CK_NPB.csv",
        "Pi_gm": "gene_compare_P_oryzae_gm_to_CK_gm_USE.csv",
    }
    pieces: dict[str, pd.Series] = {}
    gene_sets: dict[str, set] = {}
    for geno, fn in files.items():
        frame = pd.read_csv(de_dir / fn, index_col=0)
        frame.index = [str(i).split(".")[0] for i in frame.index]
        gene_sets[geno] = set(frame.index)
        # 只取样本 counts 列（CK_xxx_N / P_oryzae_xxx_N），排除 DE 统计列
        count_cols = [c for c in frame.columns
                      if re.match(r"^(CK|P_oryzae)_", str(c)) and re.search(r"_\d+$", str(c))]
        for col in count_cols:
            m = re.match(r"^(CK|P_oryzae)_(.+?)_(\d+)$", str(col))
            if not m:
                raise ValueError(f"无法解析样本列名：{col}")
            cond, geno_raw, rep = m.groups()
            geno_label = "Pi_gm" if geno_raw == "gm" else geno_raw
            treatment = "mock" if cond == "CK" else "P_oryzae"
            col_new = f"{geno_label}_{treatment}_{rep}"
            vals = frame[col]
            if col_new in pieces:
                raise ValueError(f"样本列重复：{col_new}")
            pieces[col_new] = vals.fillna(0).astype("int64")

    counts = pd.DataFrame(pieces)
    # 三个文件应覆盖同一批基因；不一致处（理论上不应出现）以 0 填充并计数
    n_fillna = int(counts.isna().sum().sum())
    counts = counts.fillna(0).astype("int64")
    counts = counts[sorted(counts.columns)]
    counts.to_csv(out_dir / "gene_counts.tsv", sep="\t")

    design_rows = []
    for col in counts.columns:
        m = re.match(r"^(.+?)_(mock|P_oryzae)_(\d+)$", col)
        if not m:
            raise ValueError(f"无法解析样本名：{col}")
        geno, treatment, rep = m.groups()
        design_rows.append({
            "sample": col,
            "genotype": geno,
            "treatment": treatment,
            "group": f"{geno}_{treatment}",
            "replicate": int(rep),
        })
    design = pd.DataFrame(design_rows)
    design.to_csv(out_dir / "design.tsv", sep="\t", index=False)

    summary = pd.DataFrame({
        "sample": counts.columns,
        "assigned_reads": counts.sum(axis=0).to_numpy(dtype=int),
        "genes_detected": (counts > 0).sum(axis=0).to_numpy(dtype=int),
    })
    summary.to_csv(out_dir / "counts_summary.tsv", sep="\t", index=False)

    return {
        "dataset": "PRJNA523846",
        "n_samples": counts.shape[1],
        "n_genes": counts.shape[0],
        "gene_sets_equal": len(gene_sets["Co39"]) == len(gene_sets["NPB"]) == len(gene_sets["Pi_gm"]),
        "n_fillna_cells": n_fillna,
        "replicate_correlation_min": _min_replicate_r(counts, design),
    }


def _min_replicate_r(counts: pd.DataFrame, design: pd.DataFrame) -> float:
    """组内重复间 log2(CPM+0.5) 的最小 Pearson r（QC 指标）。"""
    from modules.expression.de import log_cpm

    logcpm = log_cpm(counts)
    worst = 1.0
    for _, frame in design.groupby("group"):
        cols = frame["sample"].tolist()
        if len(cols) < 2:
            continue
        corr = logcpm[cols].corr(method="pearson").to_numpy()
        off = corr[np.triu_indices(len(cols), 1)]
        worst = min(worst, float(off.min()))
    return worst


def main() -> None:
    import hashlib
    import datetime as _dt

    project = Path(__file__).resolve().parents[2]
    rap_msu = project / "database/annotation/rapdb/RAP-MSU_2026-02-05.txt.gz"
    xoo_env = os.environ.get("RICE_SA_PRJDB13649_COUNTS", "")
    blast_env = os.environ.get("RICE_SA_PRJNA523846_DE_DIR", "")
    if not xoo_env or not blast_env:
        raise SystemExit(
            "Set RICE_SA_PRJDB13649_COUNTS (count matrix CSV) and "
            "RICE_SA_PRJNA523846_DE_DIR (DESeq2 comparison directory) first."
        )
    xoo_source = Path(xoo_env)
    blast_de = Path(blast_env)

    info1 = ingest_prjdb13649(xoo_source, rap_msu, project / "database/expression/PRJDB13649")
    info2 = ingest_prjna523846(blast_de, project / "database/expression/PRJNA523846")
    for info in (info1, info2):
        print(info)

    # 源数据与 DE 表归档进 database，保证自包含
    archive = project / "database/expression/PRJDB13649/source"
    archive.mkdir(exist_ok=True)
    target = archive / xoo_source.name
    if not target.exists():
        target.write_bytes(xoo_source.read_bytes())

    # manifest 登记（相对路径 + MD5）
    manifest_path = project / "results/04_expression/dataset_manifest.tsv"
    manifest = pd.read_csv(manifest_path, sep="\t", encoding="utf-8-sig")
    existing = set(manifest["path"])
    now = _dt.datetime.now().isoformat(timespec="seconds")

    def _md5(path: Path) -> str:
        h = hashlib.md5()
        h.update(path.read_bytes())
        return h.hexdigest()

    new_rows = []
    for ds, out in (("PRJDB13649", project / "database/expression/PRJDB13649"),
                    ("PRJNA523846", project / "database/expression/PRJNA523846")):
        for fn in sorted(out.glob("*.tsv")):
            rel = str(fn.relative_to(project)).replace("\\", "/")
            if rel in existing:
                continue
            new_rows.append({
                "dataset": ds,
                "role": fn.stem,
                "file": fn.name,
                "path": str(fn.relative_to(project)).replace("\\", "/"),
                "size_mb": round(fn.stat().st_size / 1e6, 2),
                "md5": _md5(fn),
                "downloaded_this_run": "N",
                "source": ("老师转发/DDBJ BioProject PRJDB13649（OsERF101×Xoo T7174）"
                           if ds == "PRJDB13649"
                           else "老师转发/GSE126961（PRJNA523846，P. oryzae 12hpi）"),
                "retrieved_at": now,
            })
    manifest = pd.concat([manifest, pd.DataFrame(new_rows)], ignore_index=True)
    manifest.to_csv(manifest_path, sep="\t", index=False, encoding="utf-8-sig")
    print(f"manifest updated: +{len(new_rows)} rows -> {manifest_path}")


if __name__ == "__main__":
    main()
