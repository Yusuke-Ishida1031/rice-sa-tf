"""汇总报告：PDF（matplotlib 排版）与 Excel 交付。"""
from __future__ import annotations

import re
import unicodedata
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages

from modules.common import tables

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DengXian", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

PAGE = (8.27, 11.69)
NAVY = "#1f3b57"
GREY = "#5c6672"

TIER_LABELS = {"Tier1": "Tier1", "Tier2": "Tier2", "Tier3": "Tier3",
               "Tier3-low_coverage": "Tier3-低覆盖"}
TSS_LABELS = {"identical": "一致", "small_shift": "小幅偏移",
              "moderate_shift": "中等偏移", "discordant": "不一致"}
BG_LABELS = {"genomic": "基因组随机窗口", "promoter": "非目标基因启动子"}
EVIDENCE_LABELS = {"PWM": "PWM", "cis_element": "策展元件"}
BINDING_LABELS = {"available": "可用",
                  "family_motif_zeroed_by_background": "家族 motif 被背景校正为 0",
                  "no_motif_evidence": "无 motif 证据"}
DIM_LABELS = {"motif": "Motif", "coexpression": "共表达",
              "differential_expression": "差异表达", "functional_annotation": "功能先验"}


def _kv(table) -> dict:
    """把 item/value 两列表转成字典，供报告文本引用。"""
    if table is None or len(table) == 0 or "item" not in table.columns:
        return {}
    return {str(k): v for k, v in zip(table["item"], table["value"])}


def _format_de(table: pd.DataFrame) -> pd.DataFrame:
    """报告用 DE 表的显示格式：合并小数位、FDR 科学计数、显著标记中文化。"""
    out = table.copy()
    for column, digits in (("base_mean_cpm", 1), ("log2fc", 2), ("df_satterthwaite", 1)):
        if column in out.columns:
            out[column] = pd.to_numeric(out[column], errors="coerce").round(digits)
    if "fdr" in out.columns:
        out["fdr"] = pd.to_numeric(out["fdr"], errors="coerce").apply(
            lambda v: f"{v:.2e}" if pd.notna(v) else ""
        )
    if "significant" in out.columns:
        out["significant"] = out["significant"].astype(bool).map({True: "是", False: "否"})
    return out


def _delta_text(pwm: int, cis: int) -> str:
    """掩蔽前后差异的显示格式：只列出发生变化的层。"""
    parts = []
    if pwm:
        parts.append(f"PWM {pwm:+d}")
    if cis:
        parts.append(f"元件 {cis:+d}")
    return "，".join(parts) if parts else "无变化"


def _overlap_notes(overlap: pd.DataFrame | None, masked: pd.DataFrame | None,
                   primary: int) -> list[str]:
    """启动子与邻近基因重叠的说明，以及掩蔽后的证据变化。"""
    notes = []
    if overlap is not None and not overlap.empty and "upstream_bp" in overlap.columns:
        main = overlap[(overlap["upstream_bp"] == primary) & (overlap["overlap_bp"] > 0)]
        for _, row in main.iterrows():
            relation = "同链串联" if row.get("same_strand") == "Y" else "反向/发散"
            notes.append(
                f"{row['gene_name']}（{row['gene_id']}）的启动子有 {int(row['overlap_bp'])} bp"
                f"（{row['overlap_pct']}%）落在 {row['other_gene_id']} 的基因体内（{relation}）。"
            )
    if masked is not None and not masked.empty and "changed" in masked.columns:
        changed = masked[masked["changed"].astype(str).str.lower().isin(["true", "1"])]
        if changed.empty:
            notes.append("掩蔽上述区域后，所有家族的 PWM 与元件覆盖均未变化，说明结论不依赖重叠区。")
        else:
            detail = "；".join(
                f"{r['tf_family']}（{_delta_text(int(r['pwm_delta']), int(r['cis_delta']))}）"
                for _, r in changed.iterrows()
            )
            notes.append(f"掩蔽上述区域后，证据发生变化的家族：{detail}。")
    return notes


_TOKEN = re.compile(r"[A-Za-z0-9_./%+\-–—:;=><|×≥≤~]+|\s+|.", re.S)


def _units(text: str) -> int:
    """显示宽度：全角字符 2 单位，半角 1 单位。"""
    return sum(2 if unicodedata.east_asian_width(c) in ("W", "F") else 1 for c in str(text))


def _wrap(block: str, max_units: int = 92) -> list[str]:
    """按全角/半角宽度折行；西文单词不被拆开，超长单词才硬切。"""
    lines = []
    for raw in block.split("\n"):
        line, width = "", 0
        for token in _TOKEN.findall(raw):
            w = _units(token)
            if width + w > max_units and line.strip():
                lines.append(line.rstrip())
                line, width = "", 0
                if token.isspace():
                    continue
            if w > max_units and not token.isspace():
                for ch in token:
                    cw = _units(ch)
                    if width + cw > max_units and line:
                        lines.append(line)
                        line, width = "", 0
                    line += ch
                    width += cw
                continue
            line += token
            width += w
        lines.append(line.rstrip())
    return lines


def _allocate(desired: list[float], token: list[float], available: float) -> list[float]:
    """列宽分配：先保证每列容纳最长单词，剩余空间按需分给长文本列。"""
    floors = [min(d, max(0.45, t + 0.05)) for d, t in zip(desired, token)]
    total_floor = sum(floors)
    if total_floor > available:
        scale = available / total_floor
        return [value * scale for value in floors]
    free = available - total_floor
    extra = [max(0.0, d - f) for d, f in zip(desired, floors)]
    if sum(extra) <= 0:
        return [f + free / len(floors) for f in floors]
    return [f + free * e / sum(extra) for f, e in zip(floors, extra)]


class _Pdf:
    def __init__(self, path: Path, record: list[dict] | None = None):
        self.pdf = PdfPages(path)
        self.page_no = 0
        self.record = record

    def page(self, title: str, subtitle: str = ""):
        fig = plt.figure(figsize=PAGE)
        fig.patch.set_facecolor("white")
        fig.text(0.07, 0.945, title, fontsize=16, color=NAVY, weight="bold")
        if subtitle:
            fig.text(0.07, 0.920, subtitle, fontsize=9, color=GREY)
        fig.add_artist(plt.Line2D([0.07, 0.93], [0.912, 0.912], color="#d5dae0", lw=1))
        self.page_no += 1
        fig.text(0.93, 0.035, f"{self.page_no}", fontsize=8, color=GREY, ha="right")
        return fig

    def text_page(self, title: str, paragraphs: list[str], subtitle: str = "",
                  font_size: float = 10.0) -> None:
        if self.record is not None:
            self.record.append({"type": "text", "title": title, "subtitle": subtitle,
                                "paragraphs": list(paragraphs)})
        line_h = font_size * 1.55 / 72 / PAGE[1]
        gap = 0.55 * line_h
        fig = self.page(title, subtitle)
        y = 0.875
        for block in paragraphs:
            lines = _wrap(block, max(20, int(92 * 10 / font_size)))
            if y - len(lines) * line_h < 0.07:
                self.pdf.savefig(fig)
                plt.close(fig)
                fig = self.page(f"{title}（续）", subtitle)
                y = 0.875
            fig.text(0.075, y, "\n".join(lines), fontsize=font_size, color="#222222",
                     va="top", linespacing=1.55)
            y -= len(lines) * line_h + gap
        self.pdf.savefig(fig)
        plt.close(fig)

    def table_page(self, title: str, df: pd.DataFrame, columns: list[str] | None = None,
                   subtitle: str = "", font_size: float = 7.5, max_rows: int | None = 30,
                   display_names: dict[str, str] | None = None) -> None:
        data = df.copy()
        if columns:
            keep = [c for c in columns if c in data.columns]
            data = data[keep]
        if display_names:
            data = data.rename(columns=display_names)
        # 记录完整表（Word 版一次写出全表）；PDF 按页拆分
        if self.record is not None:
            self.record.append({"type": "table", "title": title, "subtitle": subtitle,
                                "data": data.copy()})
        if max_rows is not None and max_rows > 0:
            data = data.head(max_rows)
        if data.empty:
            return
        n_cols = len(data.columns)
        per_page = 34 if n_cols >= 9 else (44 if n_cols >= 6 else 54)
        chunks = [data.iloc[i:i + per_page] for i in range(0, len(data), per_page)]
        for index, chunk in enumerate(chunks):
            page_title = title if index == 0 else f"{title}（续 {index + 1}/{len(chunks)}）"
            self._draw_table(page_title, chunk, subtitle, font_size)

    def _draw_table(self, title: str, data: pd.DataFrame, subtitle: str,
                    font_size: float) -> None:
        fig = self.page(title, subtitle)
        lengths, tokens = [], []
        for column in data.columns:
            body = data[column].astype(str)
            typical = int(body.map(_units).quantile(0.9)) if len(body) else 0
            longest = max((_units(t) for s in body for t in _TOKEN.findall(s) if not t.isspace()),
                          default=0)
            longest = max(longest, _units(column))
            lengths.append(max(_units(column), typical, min(longest, 16), 5))
            tokens.append(longest)

        # 单元格按列宽折行；行高按实际行数设置，避免多行文字互相重叠
        ax_w_in = 0.92 * PAGE[0]
        ax_h_in = 0.81 * PAGE[1]
        line_factor = 1.35
        pad_in = 0.035

        width_in = _allocate([min(v, 60) * font_size / 72 for v in lengths],
                             [min(v, 16) * font_size / 72 for v in tokens],
                             ax_w_in)
        fracs = [value / ax_w_in for value in width_in]

        def layout(size: float):
            units = [max(3, int(frac * ax_w_in * 72 / size)) for frac in fracs]
            body = [["\n".join(_wrap(str(v), u)) for v, u in zip(row, units)]
                    for row in data.to_numpy()]
            headers = ["\n".join(_wrap(str(c), u)) for c, u in zip(data.columns, units)]
            rows = [max(cell.count("\n") + 1 for cell in row) for row in body] or [1]
            head = max(h.count("\n") + 1 for h in headers)
            total = (sum(rows) + head) * size * line_factor / 72 + (len(body) + 1) * pad_in
            return body, headers, rows, head, total

        size = font_size
        body, headers, rows, head, total = layout(size)
        while size > 4.5 and total > ax_h_in * 0.98:
            size -= 0.3
            body, headers, rows, head, total = layout(size)

        ax = fig.add_axes([0.04, 0.07, 0.92, 0.81])
        ax.axis("off")
        table = ax.table(cellText=body, colLabels=headers,
                         loc="upper center", cellLoc="left")
        table.auto_set_font_size(False)
        table.set_fontsize(size)

        line_h = size * line_factor / 72 / ax_h_in
        pad = pad_in / ax_h_in
        for (row, col), cell in table.get_celld().items():
            cell.set_width(fracs[col])
            n_lines = head if row == 0 else rows[row - 1]
            cell.set_height(n_lines * line_h + pad)
            cell.set_edgecolor("#dfe3e8")
            if row == 0:
                cell.set_facecolor("#e8eef4")
                cell.set_text_props(weight="bold", color=NAVY)
        self.pdf.savefig(fig)
        plt.close(fig)

    def image_page(self, title: str, image: Path, subtitle: str = "") -> None:
        if self.record is not None:
            self.record.append({"type": "image", "title": title, "subtitle": subtitle,
                                "image": image})
        fig = self.page(title, subtitle)
        if image.exists():
            img = plt.imread(image)
            ax = fig.add_axes([0.06, 0.10, 0.88, 0.76])
            ax.imshow(img)
            ax.axis("off")
        else:
            fig.text(0.5, 0.5, "图像缺失", ha="center", color=GREY)
        self.pdf.savefig(fig)
        plt.close(fig)

    def close(self) -> None:
        self.pdf.close()


def build_pdf(path: Path, ctx: dict, record: list[dict] | None = None) -> Path:
    cfg = ctx["cfg"]
    ranking = ctx["ranking"]
    report = ctx["report"]
    genes = ctx["genes"]
    promoter_qc = ctx["promoter_qc"]
    cis_summary = ctx["cis_summary"]
    family_stats = ctx["family_stats"]
    qc_table = ctx["qc_table"]
    versions = ctx["versions"]
    figures = ctx["figures"]

    # --- 封面 ---
    doc = _Pdf(path, record)
    cover = doc.page("Rice-SA-TF 分析报告")
    cover.text(0.07, 0.86, "基于启动子 motif 反向筛选水稻 SA 合成通路调控转录因子",
               fontsize=12, color="#333333")
    cover.text(0.07, 0.82, f"项目：{cfg['project']['name']}", fontsize=10, color=GREY)
    cover.text(0.07, 0.79, f"注释版本：{cfg['project']['genome_version']}", fontsize=10, color=GREY)
    cover.text(0.07, 0.76, f"生成时间：{datetime.now().isoformat(timespec='seconds')}", fontsize=10, color=GREY)
    summary_lines = [
        f"目标基因：{len(genes)} 个",
        f"启动子窗口：{', '.join(str(x) for x in cfg['promoter']['upstream_lengths'])} bp",
        f"候选 TF 家族：{len(ranking)} 个（Tier1 {int((ranking['tier'] == 'Tier1').sum())} 个）",
        "排名前五：" + "、".join(ranking.head(5)["tf_family"].tolist()),
        f"证据覆盖度：{ranking.iloc[0]['evidence_coverage']:.2f}（满分 1.00）",
    ]
    for i, line in enumerate(summary_lines):
        cover.text(0.07, 0.68 - i * 0.035, "· " + line, fontsize=10, color="#222222")
    cover.text(0.07, 0.42,
               "本报告所有候选均为家族级预测证据；评分综合 motif、共表达、差异表达与功能先验，\n"
               "连线仅为 motif / 顺式元件证据，不代表已验证的体内结合、激活或抑制关系。"
               "实验验证前请勿将候选当作结论。",
               fontsize=9, color="#8a4b2a")
    doc.pdf.savefig(cover)
    plt.close(cover)
    if record is not None:
        record.append({
            "type": "cover",
            "title": "Rice-SA-TF 分析报告",
            "lines": ["基于启动子 motif 反向筛选水稻 SA 合成通路调控转录因子",
                      f"项目：{cfg['project']['name']}",
                      f"注释版本：{cfg['project']['genome_version']}",
                      f"生成时间：{datetime.now().isoformat(timespec='seconds')}"],
            "bullets": summary_lines,
            "note": "本报告所有候选均为家族级预测证据；评分综合 motif、共表达、差异表达与功能先验，"
                    "连线仅为 motif / 顺式元件证据，不代表已验证的体内结合、激活或抑制关系。"
                    "实验验证前请勿将候选当作结论。",
        })

    # --- 执行摘要 ---
    stability = ctx.get("family_stability")
    shortlist = ctx.get("shortlist")
    direct_records = ctx.get("direct_records")
    sa_table = ctx.get("sa_response")
    if sa_table is not None and not sa_table.empty and "source" in sa_table.columns:
        rna = sa_table[sa_table["source"] == "RNA-seq"]
        if not rna.empty:
            target_ids = set(ctx["target_genes"]["gene_id"]) if ctx.get("target_genes") is not None else set()
            rna_t = rna[rna["gene_id"].isin(target_ids)]
            sa_line = (
                f"SA 数据：已接入 PRJNA882606 根尖 RNA-seq（500 μM SA vs mock，3v3），"
                f"{rna['gene_id'].nunique()} 个基因检验、{int(rna['significant'].sum())} 个显著；"
                f"9 个靶标中 {rna_t['gene_id'].nunique()} 个可测、"
                f"{int(rna_t['significant'].sum())} 个显著；该数据作为独立 SA 响应层，四维排序暂不改动。")
        else:
            sa_line = "SA 数据：RNA-seq 数据不可用，不补 0 分、不参与评分。"
    else:
        sa_line = "SA 数据：未接入，SA 维度标记为不可用；不补 0 分、不参与评分。"
    tier1_names = ranking.loc[ranking["tier"] == "Tier1", "tf_family"].tolist() \
        if ranking is not None and not ranking.empty else []
    tier1_text = " / ".join(tier1_names) if tier1_names else "MYB / WRKY / AP2-ERF"
    n_scen = int(stability["n_scenarios"].max()) if stability is not None and not stability.empty else 0
    lead = stability[stability["top5_frequency"] >= 0.8] \
        if stability is not None and not stability.empty else stability
    lead_text = "、".join(f"{r['tf_family']} {r['top5_frequency']:.1%}"
                          for _, r in lead.iterrows()) \
        if lead is not None and not lead.empty else tier1_text
    lead_names = lead["tf_family"].tolist() if lead is not None and not lead.empty else []
    outside_tier1 = [name for name in lead_names if name not in tier1_names]
    stability_note = (
        f"其中 {'、'.join(outside_tier1)} 的 Top5 频率同样很高，但基准排名在 Tier1 之外，列为 Tier2。"
        if outside_tier1 else ""
    )
    dof_line = "Dof 的降级最能说明背景校正的作用：其原始 motif 分主要来自普遍存在的 AAAG 序列。"
    if ranking is not None and not ranking.empty:
        dof_rows = ranking[ranking["tf_family"].str.lower() == "dof"]
        if not dof_rows.empty:
            d = dof_rows.iloc[0]
            dof_top5 = ""
            if stability is not None and not stability.empty:
                row = stability[stability["tf_family"] == d["tf_family"]]
                if not row.empty:
                    dof_top5 = f"、Top5 频率 {float(row.iloc[0]['top5_frequency']):.1%}"
            dof_bg = ""
            bg_all = ctx.get("background_enrichment")
            if bg_all is not None and not bg_all.empty:
                sel = bg_all[(bg_all["item"] == "DOFCORE") & (bg_all["background_type"] == "genomic")]
                if not sel.empty:
                    dof_bg = (f"；AAAG（DOFCORE）出现在 {float(sel.iloc[0]['background_rate']):.0%} 的"
                              "随机水稻启动子中（FE=1.00）")
            dof_line = (f"Dof 由原始 motif {float(d['motif_score_raw']):.0f} 分校准为 "
                        f"{float(d['motif_score']):.2f} 分，家族排名第 {int(d['rank'])}{dof_top5}"
                        f"{dof_bg}，原始高分主要来自普遍序列而非特异性。")
    summary = [
        f"目标：从 {len(ranking) if ranking is not None else 0} 个候选家族中，为 {len(genes)} 个 SA 相关基因"
        f"筛选可验证的上游 TF。本轮输出的是“候选优先级”，不是已验证的调控关系。",
        f"家族层面：{tier1_text} 构成 Tier1 优先梯队，划分依据是证据覆盖度与基准综合得分；"
        f"在 {n_scen:,} 个参数情景下，Top5 频率最高的 {len(lead) if lead is not None else 0} 个家族"
        f"（{lead_text}）均达 80% 以上，说明该梯队不是单一参数造成的。{stability_note}",
        dof_line,
        f"成员层面：三维暂定评分（共表达/病原/注释）覆盖 "
        f"{len(ctx.get('member_ranking')) if ctx.get('member_ranking') is not None else 0:,} 个成员；"
        f"尚无直接结合证据（已策展记录 {len(direct_records) if direct_records is not None else 0} 条），"
        "因此成员榜保持 Provisional，不升级为实验结论。",
        f"实验候选：按“共表达 |r|≥0.6 + B/C 级结合 + 跨家族”规则生成"
        f"{len(shortlist) if shortlist is not None and not shortlist.empty else 0} 个 TF×target 组合，"
        "每个目标最多 3 个候选，作为 12 月 CRISPR/验证决策的输入。",
        sa_line,
        "结论边界：稳定性只说明在预定义情景空间内排名稳定，不等于证明生物学上游关系；"
        "最终判断需 Y1H → EMSA → Dual-LUC → 遗传学验证。",
    ]
    doc.text_page("执行摘要", summary, subtitle="给决策者的一页版结论")

    # --- 1 背景与目标 ---
    doc.text_page(
        "1. 项目背景与目标",
        [
            "水稻水杨酸（SA）合成通路的关键基因已完成功能鉴定，但其上游转录调控因子尚不清楚。\n"
            f"本项目从 {len(genes)} 个 SA 相关基因的启动子序列出发，反向筛选可能调控它们的转录因子。",
            "分析策略：\n"
            "① 多库交叉验证基因结构与 TSS；② 提取 TSS 上游启动子序列并做质量检查；\n"
            "③ 顺式元件注释 + PWM（JASPAR 2024 plants）扫描；④ 将 motif 映射到 TF 家族与水稻成员；\n"
            "⑤ 公共转录组的差异表达与共表达；⑥ 多维证据整合与候选排序；⑦ 质控与可复现性记录。",
            "评分原则：缺失证据不补 0 分。综合得分只在可用维度内归一化，并单独报告 evidence_coverage，\n"
            "避免“没有公开数据”被误判为“没有证据”；本轮四个维度均已接入数据"
            "（个别家族缺少 motif 证据，按缺失处理）。",
        ],
        subtitle="分析范围、策略与判定原则",
    )

    # --- 2 基因信息 ---
    gene_cols = ["gene_id", "gene_name", "chrom", "start", "end", "strand", "gene_length_bp",
                 "transcript_count", "tss", "representative_transcript", "coordinate_consistent"]
    doc.table_page("2. 目标基因基本信息", genes, gene_cols,
                   subtitle=f"来源：MSU/RGAP release 7（{cfg['project']['genome_version']}）；"
                            "TSS 取代表转录本 5' 端；名称取项目输入表，RAP-DB 的 CGSNL 符号见 2.2", font_size=6.8,
                   display_names={"gene_id": "基因ID", "gene_name": "名称", "chrom": "染色体",
                                  "start": "起点", "end": "终点", "strand": "链",
                                  "gene_length_bp": "长度(bp)", "transcript_count": "转录本数",
                                  "tss": "TSS", "representative_transcript": "代表转录本",
                                  "coordinate_consistent": "坐标一致性"})

    rapdb = ctx.get("rapdb")
    if rapdb is not None and not rapdb.empty:
        rap_cols = ["gene_id", "rapdb_locus_id", "cgnl_symbol", "cgnl_name",
                    "rapdb_tss", "tss_delta_bp", "tss_consistent"]
        rapdb_show = rapdb.copy()
        rapdb_show["tss_consistent"] = rapdb_show["tss_consistent"].map(TSS_LABELS) \
            .fillna(rapdb_show["tss_consistent"])
        doc.table_page("2.2 RAP-DB 独立交叉验证", rapdb_show, rap_cols,
                       subtitle=f"RAP-DB {cfg['databases'].get('rapdb', {}).get('release', '')} 代表注释；"
                                "仅用于复核，主 TSS 仍取 MSU7 代表转录本",
                       font_size=7,
                       display_names={"gene_id": "基因ID", "rapdb_locus_id": "RAP位点",
                                      "cgnl_symbol": "CGSNL符号", "cgnl_name": "规范基因名",
                                      "rapdb_tss": "RAP TSS", "tss_delta_bp": "差值(bp)",
                                      "tss_consistent": "一致性"})
        flags = rapdb[rapdb["tss_consistent"].isin(["discordant", "moderate_shift", "missing"])]
        if not flags.empty:
            doc.text_page("2.3 TSS 差异的核实结论", [
                "2.2 中 2 个基因的 TSS 与 RAP-DB 不一致，已逐条核对转录本结构、cDNA 证据与"
                "motif 影响。结论：两处都不改写主窗口，也不改变家族级候选。",
                "BEBT（RAP-DB CGSNL 符号 OSD2；LOC_Os10g35950 / Os10g0503300，差值 1,337 bp）\n"
                "RAP 代表转录本仅 277 bp、单外显子，5' 端为 GGA 而非 ATG，只覆盖 MSU CDS 的 "
                "141 bp 与内含子 136 bp；其转录证据只有 EST CT835775，ORF 证据为同源玉米蛋白 "
                "NP_001152518.1。说明该模型是部分 cDNA，不是可变起始。MSU 模型 2 外显子、"
                "554 aa、起始密码子完整，保留 MSU TSS。",
                "BSH（RAP-DB CGSNL 符号 OSD4；LOC_Os05g33940 / Os05g0410200，差值 221 bp）\n"
                "RAP 模型有 2 条全长 cDNA（AK058526、AK072435）支持，CDS 与 MSU 完全一致"
                "（363 aa），差异只在 UTR：MSU 5'UTR 292 bp、RAP 71 bp；两个 5'UTR 均不含 ATG，"
                "无上游 ORF，序列特征也无法裁决。按 RAP TSS 重建 2,000 bp 启动子，用同一背景与"
                "阈值重扫：两个版本的达阈值 motif 完全相同，家族级证据无一项改变"
                "（BSH 仍只有 Dof 达阈值）；顺式元件计数 W-box 10→9、Dof 18→15、TGA 1→0、"
                "CGTCA 1→0、CAAT 4→2、GATA 6→1，但无家族因此失去 BSH 证据（bZIP 仍有 ABRE）。"
                "保留 MSU TSS。",
                "处理规则：主窗口不改写；BSH 的 221 bp 作为 UTR 注释不确定性记录在案，"
                "500 bp 窗口情景受影响最大（与 MSU 窗口重叠 279 bp），但只涉及 1 个基因，"
                "且 3,000 bp 情景已覆盖该区域，家族排序不受影响。",
            ], subtitle="原“需人工确认”的两处差异已核实：一处为部分 cDNA，一处为 UTR 长度差异")

    # --- 3 启动子与 QC ---
    if promoter_qc is not None and not promoter_qc.empty:
        main = promoter_qc[promoter_qc["upstream_bp"] == int(cfg["promoter"]["primary_length"])]
        n_warn = int((main["status"] == "WARN").sum())
        n_fail = int((main["status"] == "FAIL").sum())
        doc.text_page(
            "3. 启动子提取与质量控制",
            [
                f"主窗口 {cfg['promoter']['primary_length']} bp：共 {len(main)} 条序列，"
                f"PASS {int((main['status'] == 'PASS').sum())} 条，WARN {n_warn} 条，FAIL {n_fail} 条。",
                "质量检查项：长度是否达标、是否在 contig 边界被截断、N 碱基比例、GC 含量、\n"
                "是否与邻近基因模型重叠、是否存在多转录本导致的不同 TSS。",
                "与邻近基因重叠会引入不属于该基因的调控元件，相关基因的解释需更保守。",
            ] + _overlap_notes(ctx.get("overlap_regions"), ctx.get("masked_comparison"),
                               int(cfg["promoter"]["primary_length"])),
            subtitle="提取规则：正链取 TSS-upstream 至 TSS-1；负链取 TSS+1 至 TSS+upstream 并反向互补",
        )
        doc.image_page("3.1 启动子序列长度概览", figures["promoter"], subtitle="提取长度越接近设定窗口说明越完整")

    # --- 4 顺式元件与 PWM ---
    if cis_summary is not None and not cis_summary.empty:
        top_cis = cis_summary.head(12)[["element_name", "tf_family", "total_hits",
                                        "genes_with_element", "shared_by_all_genes"]]
        doc.table_page("4. 顺式作用元件分布", top_cis,
                       subtitle="基于策展的 IUPAC 元件表，共 21 条（含 TATA-box / CAAT-box 两条核心元件，"
                                "核心元件不计入 TF 证据）；按命中总数排序，表中展示前 12 条；双向扫描",
                       font_size=7.5,
                       display_names={"element_name": "元件", "tf_family": "相关家族",
                                      "total_hits": "命中总数", "genes_with_element": "覆盖基因数",
                                      "shared_by_all_genes": "全基因共享"})
    doc.image_page("4.1 顺式元件与 PWM motif 分布", figures["motif"],
                   subtitle="左：策展元件计数；右：达到阈值（p≤1e-4 且 FDR≤0.05）的 motif 数")

    if family_stats is not None and not family_stats.empty:
        fam_cols = ["tf_family", "n_target_genes", "n_motifs", "best_pvalue", "best_qvalue",
                    "rice_member_count", "shared_regulator"]
        family_show = family_stats.copy()
        for column in ("best_pvalue", "best_qvalue"):
            if column in family_show.columns:
                family_show[column] = pd.to_numeric(family_show[column], errors="coerce").map(
                    lambda v: f"{v:.2e}" if pd.notna(v) else "")
        if "shared_regulator" in family_show.columns:
            family_show["shared_regulator"] = family_show["shared_regulator"].map(
                {True: "是", False: "否", "True": "是", "False": "否"}
            ).fillna(family_show["shared_regulator"])
        doc.table_page("4.2 PWM 扫描的家族级汇总", family_show, fam_cols,
                       subtitle="PWM：JASPAR 2024 CORE plants，805 个非冗余矩阵；背景模型为 9 条启动子碱基频率",
                       font_size=7.5,
                       display_names={"tf_family": "TF家族", "n_target_genes": "覆盖基因数",
                                      "n_motifs": "命中motif数", "best_pvalue": "最佳p值",
                                      "best_qvalue": "最佳q值", "rice_member_count": "水稻家族成员数",
                                      "shared_regulator": "多基因共享"})

    # --- 4.3 表达证据 ---
    target_de = ctx.get("target_de")
    if target_de is not None and not target_de.empty:
        info = _kv(ctx.get("expr_qc"))
        summary = _kv(ctx.get("de_summary"))
        significant = target_de[target_de["significant"].astype(bool)].sort_values("log2fc", ascending=False)
        sig_text = "、".join(
            f"{r['gene_name']}（{r['log2fc']:+.2f}）" for _, r in significant.iterrows()
        ) or "无"
        doc.text_page("4.3 表达证据：病原侵染转录组", [
            f"数据集：EBI Expression Atlas {info.get('dataset', 'NA')}；水稻叶片，"
            f"Xanthomonas oryzae pv. oryzicola 多菌株侵染。",
            f"设计：{info.get('n_case_samples', '?')} 个处理样本 vs "
            f"{info.get('n_control_samples', '?')} 个对照（mock）样本；"
            "10 个菌株共享同一组 mock，分析单位为菌株而不是样本。",
            "统计：CPM 归一化后在 log2(CPM+0.5) 上逐菌株 3v3 比较，"
            "用共同对照随机效应 meta 合并（DerSimonian-Laird τ²，方差含共享 mock 协方差）；"
            "合并 p 值用 t 分布（Satterthwaite 自由度，由各方差分量的 n−1 自由度合成），"
            "不再用正态近似；Benjamini-Hochberg 校正；显著标准 FDR≤0.05 且 |log2FC|≥1。"
            "合并 30 vs 3 的 Welch 仅作敏感性对照。",
            f"全基因组：{summary.get('tested_genes', '?')} 个表达基因参与检验，"
            f"{summary.get('significant_genes', '?')} 个显著"
            f"（上调 {summary.get('up_regulated', '?')}，下调 {summary.get('down_regulated', '?')}）。",
            f"目标基因：9 个中 {len(significant)} 个显著响应，{sig_text}。",
            f"共表达（旧口径对照）：33 个样本中 {info.get('correlated_tfs', '?')} 个 TF 与至少 1 个目标基因"
            f"达到 |r|≥{cfg['expression'].get('correlation_threshold')} 且 FDR≤"
            f"{cfg['expression'].get('fdr_threshold')}；去 11 个处理组均值后有效自由度约 22。"
            f"FDR 的 BH 分母为 {int(info.get('correlation_tests', 0)):,} 次检验"
            f"（{info.get('testable_tfs', '?')} 个有表达证据的 TF × 9 个靶标"
            " × Pearson/Spearman 两法合并），"
            "因此单个 p 值不能直接与该 FDR 互换推算。"
            "（2026-11-16 起共表达主口径升级为三病原 meta，见 4.3b；本节结果仅作稳定性对照。）",
            "同向性：同向上调/同向下调表示 10 个菌株中与该基因变化方向一致的菌株数，"
            "用于判断响应是否稳健而非单一菌株特异。",
        ], subtitle="外部数据独立验证：目标基因是否真的响应 SA 相关生物胁迫")
        doc.table_page("4.3.1 目标基因的差异表达", _format_de(target_de),
                       ["gene_id", "gene_name", "base_mean_cpm", "log2fc", "df_satterthwaite",
                        "fdr", "significant", "n_strains_up", "n_strains_down"],
                       subtitle="主模型：逐菌株 3v3 + 共同对照随机效应 meta（t 参考 / Satterthwaite df）；"
                                "同向上/下调为 10 个菌株中的一致数",
                       font_size=7.5,
                       display_names={"gene_id": "基因ID", "gene_name": "名称",
                                      "base_mean_cpm": "平均CPM", "log2fc": "log2FC",
                                      "df_satterthwaite": "自由度", "fdr": "FDR",
                                      "significant": "显著",
                                      "n_strains_up": "同向上调", "n_strains_down": "同向下调"})
        if "expression" in figures:
            doc.image_page("4.3.2 目标基因转录响应", figures["expression"],
                           subtitle="log2 fold change（处理 vs mock）")

    # --- 4.3b 三病原 meta-共表达与病原响应验证（Xoo + 稻瘟，2026-11-16） ---
    meta_tbl = ctx.get("meta_tbl")
    pathogen_targets = ctx.get("pathogen_targets")
    if meta_tbl is not None and not meta_tbl.empty:
        meta_summary_tbl = ctx.get("meta_summary_tbl")
        vs_xoc = ctx.get("meta_vs_xoc")
        n_meta_tests = len(meta_tbl)
        n_meta_tfs = meta_tbl["tf_member_id"].nunique()
        n_pass_tfs = len(meta_summary_tbl) if meta_summary_tbl is not None else 0
        vs_counts = vs_xoc["meta_status"].value_counts().to_dict() \
            if vs_xoc is not None and not vs_xoc.empty else {}
        doc.text_page("4.3b 三病原 meta-共表达与病原响应验证（Xoo + 稻瘟）", [
            "数据集：在 Xoc（E-GEOD-67588，10 菌株，33 样本）之外，新增 "
            "Xoo 白叶枯（PRJDB13649：Kogyoku WT / OsERF101-OX / oserf101-KO × "
            "Xoo T7174 2dpi / mock × 3，18 样本）与稻瘟（PRJNA523846 / GSE126961："
            "Co39、NPB、Pi_gm × P. oryzae 12 hpi / mock × 3，18 样本）。",
            "方法：各数据集独立完成 CPM 归一化、组内去均值后计算 TF×靶标 "
            "Pearson/Spearman 相关；Fisher z 逆方差加权合并，权重 w=q×(n_eff−3)，"
            "其中稻瘟数据集因仅 1 次生物学实验（3 次技术重复）质量因子 q=0.5；"
            "合并 p 值用正态近似（z_comb/√(1/Σw)），BH 校正分母为 meta 全部 "
            f"{n_meta_tests:,} 次检验；仅三数据集方向一致的配对进入达标集合。",
            f"结果：三个数据集表达覆盖交集后可检验 TF {n_meta_tfs} 个；"
            f"达阈值（|r_meta|≥0.6 且 FDR≤0.05 且方向一致）的 TF {n_pass_tfs} 个。"
            "仅约两成旧口径（仅 Xoc）达标配对在新口径下保留，"
            "提示跨病原可复现的共表达调控远少于单一数据集估计，"
            "新口径下的短名单证据更严格。",
            f"旧口径对照：{sum(vs_counts.values())} 个旧达标配对中，"
            f"保留 {vs_counts.get('retained', 0)} 个、"
            f"强度不足 {vs_counts.get('weakened', 0)} 个、"
            f"方向不一致 {vs_counts.get('sign_inconsistent', 0)} 个、"
            f"meta 不可检验 {vs_counts.get('not_testable_meta', 0)} 个。",
            "病原响应三档（9 靶标，Xoc/Xoo/稻瘟独立判定后合并）："
            "responsive=≥2 病原强响应同向；weak=有信号但不足两项强响应；"
            "none=其余。稻瘟三品种方向分歧按多数票判定，冲突记 mixed。",
        ], subtitle="升级：共表达证据从单一 Xoc 数据集扩展为三病原交叉验证")
        if pathogen_targets is not None and not pathogen_targets.empty:
            doc.table_page("4.3b.1 目标基因跨病原响应三档", pathogen_targets,
                           ["gene_name", "gene_id", "pathogen_response_tier",
                            "signal_Xoc", "signal_Xoo", "signal_P_oryzae",
                            "log2fc_Xoc", "log2fc_Xoo", "log2fc_P_oryzae"],
                           subtitle="responsive / weak / none；log2FC：Xoc=10 菌株 meta，"
                                    "Xoo=Kogyoku WT 3v3，稻瘟=三品种多数票代表值",
                           font_size=7.5,
                           display_names={"gene_name": "基因", "gene_id": "基因ID",
                                          "pathogen_response_tier": "三档",
                                          "signal_Xoc": "Xoc信号", "signal_Xoo": "Xoo信号",
                                          "signal_P_oryzae": "稻瘟信号",
                                          "log2fc_Xoc": "Xoc log2FC", "log2fc_Xoo": "Xoo log2FC",
                                          "log2fc_P_oryzae": "稻瘟 log2FC"})
        if meta_summary_tbl is not None and not meta_summary_tbl.empty:
            top_meta = meta_summary_tbl.head(20).copy()
            for col in ("p_meta", "fdr_meta"):
                if col in top_meta.columns:
                    top_meta[col] = pd.to_numeric(top_meta[col], errors="coerce") \
                        .map(lambda v: f"{v:.2e}" if pd.notna(v) else "")
            doc.table_page("4.3b.2 meta-共表达达标 TF（前 20）", top_meta,
                           ["tf_member_id", "target_genes", "method", "r_meta",
                            "p_meta", "fdr_meta", "pathogen_specificity"],
                           subtitle="完整表见 TF_target_correlation_meta_summary.tsv；"
                                    "pathogen_specificity=达 |r|≥0.6 且与合并效应同号的数据集数",
                           font_size=7.5,
                           display_names={"tf_member_id": "TF成员", "target_genes": "靶标",
                                          "method": "方法", "r_meta": "合并r",
                                          "p_meta": "p", "fdr_meta": "FDR",
                                          "pathogen_specificity": "病原覆盖"})
        pert = ctx.get("oserf101_pert")
        if pert is not None and not pert.empty:
            names_map = dict(zip(ctx["genes"]["gene_id"], ctx["genes"].get("gene_name", []))) \
                if "gene_name" in ctx["genes"].columns else {}
            pert_show = pert.copy()
            pivot = pert_show.pivot_table(index="gene_id", columns="contrast",
                                          values="log2fc", aggfunc="first").reset_index()
            pivot["gene_name"] = pivot["gene_id"].map(names_map)
            doc.table_page("4.3b.3 OsERF101 扰动下靶标基线变化（mock）",
                           pivot,
                           ["gene_name", "gene_id",
                            "OsERF101_OX_mock_vs_WT_mock", "oserf101_KO_mock_vs_WT_mock"],
                           subtitle="Tier1 家族 AP2/ERF 成员 OsERF101（LOC_Os04g32620）的"
                                    "遗传扰动证据：OX 过表达约 10 倍；log2FC 相对 WT mock。"
                                    "扰动证据提示因果方向，但不构成直接结合证据",
                           font_size=7.5,
                           display_names={"gene_name": "基因", "gene_id": "基因ID",
                                          "OsERF101_OX_mock_vs_WT_mock": "OX vs WT log2FC",
                                          "oserf101_KO_mock_vs_WT_mock": "KO vs WT log2FC"})

    # --- 4.4 背景富集检验 ---
    background = ctx.get("background_enrichment")
    if background is not None and not background.empty:
        n_test = len(background)
        n_sig = int((pd.to_numeric(background["fdr"], errors="coerce") <= 0.05).sum())
        dof = background[background["item"].astype(str).str.upper() == "DOFCORE"]
        dof_text = ""
        if not dof.empty:
            row = dof.iloc[0]
            # cis_element 行有 target_promoters_with_hit / background_rate；
            # PWM 行（v2 密度置换检验）有 target_mean_density
            if "target_promoters_with_hit" in row.index and pd.notna(row.get("target_promoters_with_hit")):
                dof_text = (f"DOFCORE（AAAG）在 {int(row['target_promoters_with_hit'])}/"
                            f"{int(row['target_promoters_total'])} 个目标启动子中出现，"
                            f"但在 {row['background_rate']:.0%} 的随机背景启动子中也出现"
                            f"（富集倍数 {row['fold_enrichment']:.2f}，p={row['pvalue']:.2f}）。")
            else:
                dof_text = (f"DOFCORE（AAAG）目标平均密度 {row.get('target_mean_density', 0):.2f} hits/kb，"
                            f"背景平均密度 {row.get('background_mean_density', 0):.2f} hits/kb"
                            f"（富集倍数 {row['fold_enrichment']:.2f}，p={row['pvalue']:.2f}）。")
        doc.text_page("4.4 随机背景富集检验", [
            f"方法：两层背景——(1) 从同一批染色体随机抽取 {int(ctx.get('background_n', 10000))} 条"
            f"等长（2 kb）、GC 匹配的基因组窗口；(2) 从非目标基因随机抽取等长、GC 匹配的"
            f"启动子窗口。对 {n_test // max(len(background['background_type'].unique()), 1)} 个"
            "motif/元件做条目级富集检验：PWM 采用每 kb 命中密度的置换检验（不再用 min-p 判有无命中），"
            "策展元件采用出现/未出现的 Fisher 精确检验；每层分别做 BH 校正。",
            dof_text or "未找到 DOFCORE 记录。",
            f"条目级结果：经 Benjamini-Hochberg 校正后，{n_sig}/{n_test} 个条目达到 FDR≤0.05，"
            "即单个 motif 层面没有一项显著高于背景。",
            "家族级检验：同家族 PWM 扫描的是同一批目标启动子，条目之间高度相关，"
            "因此不使用条目级 p 值的 Fisher 合并（该做法假定检验独立，会给出严重反保守的 q）。"
            "家族级 p 改为在同一组共享抽样索引下对家族内密度取平均后做置换检验，"
            "零模型自动保留条目间的相关结构；家族间再做 BH 校正。",
            "解读：motif 维度只能作为候选假设的来源，不能作为结合特异性的证明；"
            "排序中的收缩采用启动子背景层，q≤0.05 才保留（否则系数记 0），"
            "再按 C = max(0, min(1, log2(FE))) × (1 − q) 收缩；原始分保留在 motif_score_raw。",
        ], subtitle="检验短元件的普遍性：目标启动子是否真的比随机序列更富集")

        bg_family = ctx.get("background_family")
        if bg_family is not None and not bg_family.empty:
            fam_bg = bg_family.copy()
            for column in ("fold_enrichment",):
                if column in fam_bg.columns:
                    fam_bg[column] = pd.to_numeric(fam_bg[column], errors="coerce").map(
                        lambda v: f"{v:.2f}" if pd.notna(v) else "")
            for column in ("pvalue", "fdr"):
                if column in fam_bg.columns:
                    fam_bg[column] = pd.to_numeric(fam_bg[column], errors="coerce").map(
                        lambda v: f"{v:.2e}" if pd.notna(v) else "")
            if "enriched" in fam_bg.columns:
                fam_bg["enriched"] = fam_bg["enriched"].map(
                    {True: "是", False: "否", "True": "是", "False": "否"}).fillna("否")
            doc.table_page(
                "4.5 家族层置换检验", fam_bg,
                ["evidence_type", "background_type", "tf_family", "n_items",
                 "fold_enrichment", "pvalue", "fdr", "enriched"],
                subtitle=("家族级 p 由家族层置换得到；n_items 为该家族参与检验的条目数。"
                          "enriched 只按 FDR≤0.05 判定，名义显著另见 background_enrichment.tsv 的 nominal_enriched 列"),
                font_size=7.5,
                display_names={"evidence_type": "证据类型", "background_type": "背景层",
                               "tf_family": "TF家族", "n_items": "条目数",
                               "fold_enrichment": "富集倍数", "pvalue": "置换p值",
                               "fdr": "FDR", "enriched": "富集(依FDR)"})

        show = background.sort_values(["background_type", "pvalue"]).groupby(
            "background_type", as_index=False).head(6).copy()
        # PWM 行用每 kb 密度，cis_element 行用出现率，避免混列后出现 nan
        def _hit_cell(row) -> str:
            if row["evidence_type"] == "PWM":
                value = pd.to_numeric(row.get("target_mean_density"), errors="coerce")
                return f"{value:.2f} hits/kb" if pd.notna(value) else ""
            hits = pd.to_numeric(row.get("target_promoters_with_hit"), errors="coerce")
            total = pd.to_numeric(row.get("target_promoters_total"), errors="coerce")
            return f"{int(hits)}/{int(total)}" if pd.notna(hits) and pd.notna(total) else ""

        def _bg_cell(row) -> str:
            if row["evidence_type"] == "PWM":
                value = pd.to_numeric(row.get("background_mean_density"), errors="coerce")
                return f"{value:.2f} hits/kb" if pd.notna(value) else ""
            value = pd.to_numeric(row.get("background_rate"), errors="coerce")
            return f"{value:.0%}" if pd.notna(value) else ""

        show["target_hit"] = show.apply(_hit_cell, axis=1)
        show["bg_rate"] = show.apply(_bg_cell, axis=1)
        show["fold_enrichment"] = pd.to_numeric(show["fold_enrichment"], errors="coerce").map(
            lambda v: f"{v:.2f}" if pd.notna(v) else "")
        for column in ("pvalue", "fdr"):
            if column in show.columns:
                show[column] = pd.to_numeric(show[column], errors="coerce").map(
                    lambda v: f"{v:.2e}" if pd.notna(v) else "")
        show = show[["background_type", "evidence_type", "item", "tf_family",
                     "target_hit", "bg_rate", "fold_enrichment", "pvalue", "fdr"]]
        show["tf_family"] = show["tf_family"].fillna("未标注")
        show["background_type"] = show["background_type"].map(BG_LABELS) \
            .fillna(show["background_type"])
        show["evidence_type"] = show["evidence_type"].map(EVIDENCE_LABELS) \
            .fillna(show["evidence_type"])
        doc.table_page("4.4.1 两层背景中 p 值最小的条目", show,
                       subtitle="各背景层分别列出 p 值最小的前 6 条；FDR 在层内校正",
                       font_size=7,
                       display_names={"background_type": "背景层", "evidence_type": "类型",
                                      "item": "motif/元件", "tf_family": "TF家族",
                                      "target_hit": "目标命中/密度", "bg_rate": "背景出现率/密度",
                                      "fold_enrichment": "富集倍数",
                                      "pvalue": "p值", "fdr": "FDR"})

    # --- 4.5 SA 直接处理数据 ---
    sa_table = ctx.get("sa_response")
    if sa_table is not None and not sa_table.empty:
        group_cols = ["dataset", "source"] if "source" in sa_table.columns else ["dataset"]
        summary = (sa_table.groupby(group_cols)
                   .agg(genes=("gene_id", "nunique"),
                        significant=("significant", "sum"),
                        n_case=("n_case", "max"),
                        n_control=("n_control", "max"),
                        min_p=("pvalue", "min"))
                   .reset_index())
        summary["min_p"] = pd.to_numeric(summary["min_p"], errors="coerce").apply(
            lambda v: f"{v:.1e}" if pd.notna(v) else "")
        targets_df = ctx.get("target_genes")
        rna = sa_table[sa_table["source"] == "RNA-seq"] \
            if "source" in sa_table.columns else pd.DataFrame()
        if not rna.empty:
            rna_genes = int(rna["gene_id"].nunique())
            rna_sig = int(rna["significant"].sum())
            rna_targets = rna[rna["gene_id"].isin(targets_df["gene_id"])] \
                if targets_df is not None else pd.DataFrame()
            n_target_sig = int(rna_targets["significant"].sum())
            n_target_measured = int(rna_targets["gene_id"].nunique())
            names = dict(zip(targets_df["gene_id"], targets_df["gene_name"])) \
                if targets_df is not None else {}
            sig_text = "、".join(
                f"{names.get(r['gene_id'], r['gene_id'])}（{r['log2fc']:+.2f}）"
                for _, r in rna_targets[rna_targets["significant"]].iterrows()) or "无"
            low_note = ""
            if targets_df is not None:
                missing_targets = sorted(set(targets_df["gene_id"]) - set(rna_targets["gene_id"]))
                if missing_targets:
                    missing_names = "、".join(names.get(g, g) for g in missing_targets)
                    low_note = f"；{missing_names} 表达过低未纳入"
            doc.text_page("4.5 SA 直接处理数据（RNA-seq）", [
                "检索结果：SA 直接处理 RNA-seq 为 PRJNA882606（水稻根尖，"
                "500 μM SA vs mock，WT 3 重复）。",
                "设计：4 日龄幼苗根尖，6 个样本（3 SA vs 3 mock）；"
                "CPM 归一化后 Welch t 检验，BH 校正，FDR≤0.05 且 |log2FC|≥1。",
                f"全基因组：{rna_genes} 个基因参与检验，{rna_sig} 个显著。",
                f"目标基因：9 个中 {n_target_measured} 个可测，{n_target_sig} 个显著响应，"
                f"{sig_text}{low_note}。",
                "组织限制：根尖组织、单一 SA 浓度，不能直接外推到叶片免疫；"
                "因此该数据作为独立的 SA 响应层，不改变四维家族排序。",
                "处理决定：SA 证据状态记为 AVAILABLE（RNA-seq），成员可在 sa_rnaseq.tsv 中"
                "按基因 ID 查询 SA 响应；家族四维排序与成员三维评分保持不变，"
                "避免在未验证前改动排序。",
            ], subtitle=f"直接 SA 处理数据已接入：根尖 RNA-seq 3v3，覆盖 {n_target_measured}/9 个靶标")
        else:
            doc.text_page("4.5 SA 直接处理数据（不可用）", [
                "检索结果：本次运行未获得可用的 SA 直接处理 RNA-seq 数据。",
                "处理决定：SA 维度标记为不可用，不补 0 分、不参与综合评分。",
            ], subtitle="SA 维度不可用：无可用 RNA-seq 数据")
        doc.table_page("4.5.1 SA 数据集概况", summary,
                       subtitle="SA 数据集的全基因组覆盖与响应",
                       font_size=7.5,
                       display_names={"dataset": "数据集", "source": "类型",
                                      "genes": "可测基因数", "significant": "显著基因数",
                                      "n_case": "处理样本", "n_control": "对照样本",
                                      "min_p": "最小 p 值"})
        if not rna.empty:
            sa_status = pd.DataFrame([
                {"level": "SA family-level", "status": "AVAILABLE",
                 "reason": f"PRJNA882606 根尖 500 μM SA 3v3；{rna_genes} 个基因检验，"
                           f"{rna_sig} 个显著"},
                {"level": "SA target-gene", "status": "AVAILABLE",
                 "reason": f"{n_target_measured}/9 个靶标可测；{n_target_sig} 个达到显著阈值"},
                {"level": "SA member-level", "status": "AVAILABLE",
                 "reason": "成员可在 sa_rnaseq.tsv 中按基因 ID 查询 SA 响应；尚未并入成员主分"},
            ])
        else:
            sa_status = pd.DataFrame([
                {"level": level, "status": "UNAVAILABLE", "reason": "无可用 SA RNA-seq 数据"}
                for level in ("SA family-level", "SA target-gene", "SA member-level")
            ])
        doc.table_page("4.5.2 SA 证据状态（三级）", sa_status,
                       subtitle=f"RNA-seq 覆盖 {n_target_measured}/9 个靶标；四维排序暂不改动"
                       if not rna.empty else "SA 维度不可用",
                       font_size=7.5,
                       display_names={"level": "证据层级", "status": "状态", "reason": "原因"})

    # --- 5 候选排序 ---
    rank_cols = ["rank", "tier", "tf_family", "weighted_score", "evidence_coverage",
                 "motif_score", "motif_score_raw", "pwm_qvalue", "coexpression_score", "de_score",
                 "annotation_score", "target_coverage_pct"]
    ranking_show = ranking.copy()
    if "tier" in ranking_show.columns:
        ranking_show["tier"] = ranking_show["tier"].map(TIER_LABELS) \
            .fillna(ranking_show["tier"])
    for column in ("weighted_score", "evidence_coverage", "motif_score", "motif_score_raw",
                   "coexpression_score", "de_score", "annotation_score", "target_coverage_pct"):
        if column in ranking_show.columns:
            ranking_show[column] = pd.to_numeric(ranking_show[column], errors="coerce").round(2)
    if "pwm_qvalue" in ranking_show.columns:
        ranking_show["pwm_qvalue"] = pd.to_numeric(ranking_show["pwm_qvalue"], errors="coerce").apply(
            lambda v: f"{v:.2e}" if pd.notna(v) else "NA")
    doc.table_page("5. 候选 TF 家族综合排序", ranking_show, rank_cols,
                   subtitle="Motif 得分已按背景富集校正；motif_score_raw 为未校正值；"
                            "pwm_qvalue 为家族层置换检验的 FDR（不是条目级最佳 p 值，两者分属不同零假设），"
                            "q>0.05 时校正系数直接记 0；"
                            f"全部 {len(ranking)} 个家族按名次降序",
                   font_size=7,
                   display_names={"rank": "排名", "tier": "梯队", "tf_family": "TF家族",
                                  "weighted_score": "综合得分", "evidence_coverage": "证据覆盖度",
                                  "motif_score": "Motif(校正)", "motif_score_raw": "Motif(原始)",
                                  "pwm_qvalue": "Motif q值",
                                  "coexpression_score": "共表达",
                                  "de_score": "差异表达", "annotation_score": "功能先验",
                                  "target_coverage_pct": "目标覆盖(%)"})
    agnostic = ranking.sort_values("motif_agnostic_rank")
    agnostic_cols = ["motif_agnostic_rank", "tf_family", "motif_agnostic_score",
                     "coexpression_score", "de_score", "annotation_score", "evidence_coverage"]
    doc.table_page("5.0 不计 motif 的家族排序（第二视图）", agnostic, agnostic_cols,
                   subtitle="完全不计 motif 维度，用于判断无 motif 证据家族（NAC/GRAS/NF-Y/Homeobox）的位置",
                   font_size=7,
                   display_names={"motif_agnostic_rank": "名次", "tf_family": "TF家族",
                                  "motif_agnostic_score": "综合得分", "coexpression_score": "共表达",
                                  "de_score": "差异表达", "annotation_score": "功能先验",
                                  "evidence_coverage": "证据覆盖度"})
    doc.image_page("5.1 证据维度得分", figures["evidence"],
                   subtitle="NA 表示该维度本轮无数据，不参与打分（不记为 0 分）")

    # --- 5.2 成员级暂定候选 ---
    member_ranking = ctx.get("member_ranking")
    if member_ranking is not None and not member_ranking.empty:
        tier1 = member_ranking[member_ranking["provisional_tier"] == "Tier1-provisional"]
        n_specific = int((member_ranking["binding_tier"] == "A").sum())
        n_binding_zero = int((pd.to_numeric(member_ranking.get("binding_score"),
                                            errors="coerce") <= 0).sum()) \
            if "binding_score" in member_ranking.columns else 0
        doc.text_page("5.2 成员级暂定候选（Provisional）", [
            "性质：这是暂定排名，用于决定下一阶段的验证顺序，不是最终实验候选。",
            "家族级 motif 证据不能复制给全部成员。结合证据分四级："
            "A 成员特异性 PWM（当前不可得）、B 家族 PWM、C 仅通用元件、D 无。"
            "结合等级只作为门控与注释，不进入成员主分。",
            "成员主分＝共表达 0.20 + 病原响应 0.15 + 功能先验 0.15（0.50 归一化）。"
            "不把家族级 binding 计入，是因为它在同一家族内对所有成员相同、"
            f"且对 {n_binding_zero}/{len(member_ranking)} 个成员为 0，"
            "会把分数整体稀释并制造“四维”假象。",
            f"结果：{len(member_ranking)} 个成员参与排序，Tier1-provisional {len(tier1)} 个；"
            f"三维齐全（共表达+病原+注释）{int((member_ranking['n_dimensions_used'] >= 3).sum())} 个；"
            f"成员特异性结合（A 级）{n_specific} 个。",
            "名次口径：筛选名次（主排序）先按“是否有 motif 支持 → 维度数 → 暂定总分”分层；"
            "分数名次（诊断）只按暂定总分。两者不等价——暂定总分最高"
            f"（{pd.to_numeric(member_ranking['provisional_score'], errors='coerce').max():.1f}）的成员"
            "只有 2 个维度，分数名次为 1，但按证据完整性排在筛选名次 359；"
            "因此主排序仍用筛选名次，分数名次单列供核对。",
            "因此本表只能回答“在候选家族中，哪些成员同时具备表达与共表达支持”，"
            "不能回答“哪个成员直接结合该启动子”。",
        ], subtitle="从家族排名走向具体 LOC_Os，但尚未达到可直接设计实验的程度")
        show = member_ranking[
            ["provisional_rank", "score_rank", "gene_id", "tf_family", "subfamily", "binding_tier",
             "binding_status", "coexpression_score", "pathogen_log2fc", "pathogen_fdr",
             "n_dimensions_used", "provisional_score"]].copy()
        show["subfamily"] = show["subfamily"].fillna("")
        show["binding_status"] = show["binding_status"].map(BINDING_LABELS) \
            .fillna(show["binding_status"])
        if "pathogen_log2fc" in show.columns:
            show["pathogen_log2fc"] = pd.to_numeric(show["pathogen_log2fc"],
                                                    errors="coerce").round(2)
        if "pathogen_fdr" in show.columns:
            show["pathogen_fdr"] = pd.to_numeric(show["pathogen_fdr"], errors="coerce").map(
                lambda v: f"{v:.1e}" if pd.notna(v) else "")
        show = show.sort_values("provisional_rank")
        doc.table_page(f"5.2.1 成员级暂定排名（全部 {len(show):,} 个成员，按筛选名次）", show,
                       subtitle="筛选名次（主排序）＝先按是否有 motif 支持、再按维度数与暂定总分分层；"
                                "分数名次（诊断）＝仅按暂定总分；结合状态标注结合分为 0 的原因；"
                                "完整成员表见 member_level_candidates.xlsx",
                       font_size=6.4, max_rows=None,
                       display_names={"provisional_rank": "筛选名次", "score_rank": "分数名次",
                                      "gene_id": "TF ID",
                                      "tf_family": "一级家族", "subfamily": "亚家族",
                                      "binding_tier": "结合等级", "binding_status": "结合状态",
                                      "coexpression_score": "共表达", "pathogen_log2fc": "log2FC",
                                      "pathogen_fdr": "FDR", "n_dimensions_used": "维度数",
                                      "provisional_score": "暂定总分"})

    # --- 5.3 排名稳定性 ---
    family_stability = ctx.get("family_stability")
    if family_stability is not None and not family_stability.empty:
        n_scen = int(family_stability["n_scenarios"].max())
        top = family_stability.head(6)
        top_text = "；".join(
            f"{r['tf_family']}（Top5 {r['top5_frequency']:.0%}，均名 {r['mean_rank']:.1f}，"
            f"最差 {int(r['worst_rank'])}）"
            for _, r in top.iterrows()
        )
        tier_text = "；".join(
            f"{ {'Tier1': 'Tier 1', 'Tier2': 'Tier 2', 'Tier3': 'Tier 3', 'Tier3-low_coverage': 'Tier 3（低覆盖）'}.get(str(tier), str(tier)) } = "
            + " / ".join(grp["tf_family"].tolist())
            for tier, grp in ranking.groupby("tier", sort=False)) \
            if ranking is not None and not ranking.empty and "tier" in ranking.columns else ""
        dof_rows = ranking[ranking["tf_family"].str.lower() == "dof"] \
            if ranking is not None and not ranking.empty else ranking
        dof_note = ""
        if dof_rows is not None and not dof_rows.empty:
            d = dof_rows.iloc[0]
            freq = family_stability.loc[family_stability["tf_family"] == d["tf_family"], "top5_frequency"]
            dof_note = (f"Dof 原始 motif {float(d['motif_score_raw']):.0f} → 校正 "
                        f"{float(d['motif_score']):.2f}、Top5 仅 {float(freq.max()):.1%}，"
                        f"综合排名第 {int(d['rank'])}（{d['tier']}）。")
        doc.text_page("5.3 排名稳定性与候选优先级", [
            f"情景矩阵：4 个启动子版本（2000 / 500 / 3000 / 2000 掩蔽）× 3 种 motif 处理"
            f"（原始 / 基因组背景校正 / 启动子背景校正）× 203 套权重（基准 + 平衡 + 表达偏重 + "
            f"200 组 Dirichlet 扰动），共 {n_scen} 个情景。",
            "这是参数敏感性分析，不是统计重复：不同窗口来自同一批基因组区域，两层背景也不独立。",
            f"家族层面：{top_text}。",
            f"梯队结论：{tier_text}。其中 Tier1 视为同一优先梯队，不再声称某一家族第一；{dof_note}",
            "表述限定：稳定性只说明“在预定义的启动子窗口、motif 背景模型与权重扰动情景下排名稳定”，"
            "不等于证明它们是生物学上的上游调控家族。",
            "解读原则：Top5 频率高且平均排名靠前 = 结论由数据支持；"
            "只有某套权重下靠前、或最差排名明显落后 = 结论由参数塑造。",
            "证据结构：证据维度数与集中度用于区分“多维度支持”与“单维度驱动”。"
            "集中度接近 1 表示总分几乎全部来自一个维度。",
            "成员级：由于成员暂定权重固定，权重扰动不改变成员排名，"
            "成员稳定性只随“窗口/背景校正”变化；A 级成员特异性结合证据仍为 0，"
            "因此成员榜只能称 Provisional candidates。",
        ], subtitle="回答：当前优先级是数据支持的，还是评分参数塑造的？")
        show = family_stability[["tf_family", "top5_frequency", "top10_frequency",
                                 "mean_rank", "rank_sd", "worst_rank", "baseline_rank"]].copy()
        show["top5_frequency"] = (show["top5_frequency"] * 100).round(0).astype(int)
        show["top10_frequency"] = (show["top10_frequency"] * 100).round(0).astype(int)
        doc.table_page("5.3.1 家族排名稳定性指标", show,
                       subtitle="Top5/Top10 频率为进入前五/前十的情景比例（%）",
                       font_size=7,
                       display_names={"tf_family": "TF家族", "top5_frequency": "Top5频率(%)",
                                      "top10_frequency": "Top10频率(%)", "mean_rank": "平均排名",
                                      "rank_sd": "排名SD", "worst_rank": "最差排名",
                                      "baseline_rank": "基准排名"})
        if "stability_bars" in figures:
            doc.image_page("5.3.2 Top5 出现频率", figures["stability_bars"],
                           subtitle="频率越高说明该家族在不同参数下越稳定地排在前列")
        if "stability_box" in figures:
            doc.image_page("5.3.3 家族排名分布", figures["stability_box"],
                           subtitle="箱体越窄、中位数越靠上，说明排名越稳定")
        robustness = ctx.get("robustness")
        if robustness is not None and not robustness.empty:
            rb = robustness[["tf_family", "evidence_dimensions", "concentration",
                             "dominant_dimension", "dimension_scores"]].copy()
            rb["dominant_dimension"] = rb["dominant_dimension"].map(DIM_LABELS) \
                .fillna(rb["dominant_dimension"])
            rb["dimension_scores"] = rb["dimension_scores"].astype(str) \
                .replace(DIM_LABELS, regex=True)
            doc.table_page("5.3.4 证据结构稳健性", rb,
                           subtitle="集中度为最大维度贡献占比；接近 1 表示单维度驱动",
                           font_size=6.5,
                           display_names={"tf_family": "TF家族", "evidence_dimensions": "证据维度数",
                                          "concentration": "集中度", "dominant_dimension": "主导维度",
                                          "dimension_scores": "各维度得分"})
        member_stability = ctx.get("member_stability")
        if member_stability is not None and not member_stability.empty:
            ms = member_stability[["gene_id", "tf_family", "binding_tier",
                                   "top5_frequency", "top10_frequency",
                                   "mean_rank", "rank_sd", "worst_rank"]].copy()
            ms["top5_frequency"] = (ms["top5_frequency"] * 100).round(0).astype(int)
            ms["top10_frequency"] = (ms["top10_frequency"] * 100).round(0).astype(int)
            doc.table_page("5.3.5 成员级排名稳定性（全部）", ms,
                           subtitle="按 Top5 频率降序；成员排名只随窗口/背景校正变化；A 级结合证据仍为 0",
                           font_size=6.4, max_rows=None,
                           display_names={"gene_id": "TF ID", "tf_family": "家族",
                                          "binding_tier": "结合等级", "top5_frequency": "Top5(%)",
                                          "top10_frequency": "Top10(%)", "mean_rank": "平均排名",
                                          "rank_sd": "排名SD", "worst_rank": "最差排名"})
        if "member_heat" in figures:
            doc.image_page("5.3.6 成员排名稳定性热图", figures["member_heat"],
                           subtitle="每列一个 motif 情景；色阶越浅表示排名越靠前")

    # --- 5.4 TF × target 直接证据层 ---
    direct_records = ctx.get("direct_records")
    if direct_records is not None:
        n_records = len(direct_records)
        direct_target = ctx.get("direct_target")
        n_pairs = int(direct_target["n_tfs_supported"].sum()) if direct_target is not None \
            and not direct_target.empty else 0
        doc.text_page("5.4 TF × target 直接证据层", [
            "目的：把家族级结论落到“哪个成员、对哪个目标基因、有哪些独立证据”。",
            "证据分级：5 = ChIP-seq / DAP-seq / CUT&RUN / CUT&Tag；4 = ChIP / Y1H 文库；"
            "3 = EMSA / Y1H / SELEX；2 = 文献间接调控；1 = 计算预测（不计入直接证据）。",
            f"当前状态：已策展 {n_records} 条记录，覆盖 {n_pairs} 个 TF×target 组合。",
            "结论：成员级的瓶颈不是评分算法，而是缺少直接结合数据；"
            "在录入至少一条 3 级以上证据之前，成员榜保持 Provisional，不升级为实验候选。",
            "录入方式：database/regulation/direct_evidence.tsv，字段为 "
            "tf_id、target_gene、evidence_type、source、pmid、assay_detail。",
        ], subtitle="从“家族排名”走向“成员 × 靶基因”的可审计证据矩阵")
        if direct_target is not None and not direct_target.empty:
            doc.table_page("5.4.1 各目标基因的直接证据覆盖", direct_target,
                           subtitle="n_tfs_supported 为已有 3 级以上直接证据的 TF 数",
                           font_size=7.5,
                           display_names={"target_gene": "目标基因",
                                          "n_tfs_supported": "有直接证据的 TF 数",
                                          "evidence_types": "证据类型",
                                          "max_confidence": "最高证据等级"})

    # --- 5.5 实验候选短名单 ---
    shortlist = ctx.get("shortlist")
    if shortlist is not None and not shortlist.empty:
        n_target_level = int(shortlist.get("binding_target_hit", pd.Series(dtype=bool)).astype(bool).sum())
        pathogen_counts = (
            shortlist["pathogen_evidence"].value_counts()
            if "pathogen_evidence" in shortlist.columns else pd.Series(dtype="int64")
        )
        n_responsive = int(pathogen_counts.get("responsive", 0))
        n_weak = int(pathogen_counts.get("weak", 0))
        n_none = int(pathogen_counts.get("none", 0))
        doc.text_page("5.5 实验候选短名单（每个目标最多 3 个）", [
            "筛选规则：成员来自当前综合排名 Tier1/Tier2 家族（不再硬编码家族名单）；"
            "共表达 |r|≥0.6 且 FDR≤0.05；结合证据为 B 级（家族 PWM）或 C 级（通用元件）；"
            "每个目标最多 3 个、同一家族最多 1 个（即强制跨家族）。",
            "目标内排序键（三级，逐级比较）：① 靶标级 PWM 命中优先（该靶标启动子确有"
            "该家族 PWM 命中，结合证据最直接）→ ② 正相关（激活方向）优先 → ③ 综合分。"
            "因此靶标级命中的负相关候选会先于仅家族级命中的正相关候选入选；"
            "负相关候选保留并标注方向，不静默混排。",
            f"结果：{len(shortlist)} 个 TF×target 组合，覆盖 {shortlist['target_gene'].nunique()} 个目标基因；"
            f"其中正相关 {int((shortlist['coexpression_direction'] == 'positive').sum())} 个、"
            f"负相关 {int((shortlist['coexpression_direction'] == 'negative').sum())} 个。",
            f"结合证据层级：target 级（该靶标启动子确有该家族 PWM 命中）{n_target_level} 个；"
            f"family 级（仅家族有 PWM，该靶标未命中）{len(shortlist) - n_target_level} 个。"
            "family 级只能作为验证顺序依据，不能写成“结合证据”。",
            f"病原响应三档：responsive（FDR≤0.05 且 |log2FC|≥1）{n_responsive} 个、"
            f"weak（FDR 达标但效应量不足）{n_weak} 个、"
            f"none（无统计学响应证据）{n_none} 个；none 档候选在实验排序时建议降权。",
            "用途：作为 12 月 CRISPR 载体与 Y1H/EMSA 验证的输入清单，而不是结论。",
            "注意：同一 TF 可能同时调控多个目标基因，这既是优势（一因多效）也是风险"
            "（表型可能冗余或致死），需在实验设计中区分。",
            "负相关组合代表可能的抑制方向，不能按“激活 SA 合成”解释；表中已单独标注。",
        ], subtitle="把成员榜压缩成可执行的验证清单")
        show = shortlist[["shortlist_rank", "target_gene", "target_name", "tf_id", "tf_family",
                          "subfamily", "binding_tier", "binding_evidence_level",
                          "coexpression_r", "coexpression_direction", "coexpression_fdr",
                          "pathogen_evidence", "provisional_score"]].copy() if \
            "pathogen_evidence" in shortlist.columns else \
            shortlist[["shortlist_rank", "target_gene", "target_name", "tf_id", "tf_family",
                       "subfamily", "binding_tier", "binding_evidence_level",
                       "coexpression_r", "coexpression_direction", "coexpression_fdr",
                       "provisional_score"]].copy()
        show["subfamily"] = show["subfamily"].fillna("").replace("", "-")
        show["coexpression_direction"] = show["coexpression_direction"].map(
            {"positive": "正相关", "negative": "负相关"}).fillna(show["coexpression_direction"])
        show["coexpression_r"] = pd.to_numeric(show["coexpression_r"], errors="coerce").round(3)
        show["coexpression_fdr"] = pd.to_numeric(show["coexpression_fdr"], errors="coerce").apply(
            lambda v: f"{v:.1e}" if pd.notna(v) else ""
        )
        show["provisional_score"] = pd.to_numeric(show["provisional_score"], errors="coerce").round(1)
        doc.table_page("5.5.1 候选短名单", show,
                       subtitle="结合等级 B=家族 PWM，C=通用元件；绑定层级 target=该靶标有 PWM 命中，"
                                "family=仅家族级 PWM；共表达 r 取 Pearson/Spearman 中 |r| 最大者"
                                "（已按处理组去均值，p 值按 n_eff）；"
                                "同靶标内按 provisional_score 降序编号，序号不代表跨靶标的优先级；"
                                "病原响应三档定义见本节说明（responsive/weak/none），"
                                "none 档实验排序建议降权",
                       font_size=6.3, max_rows=None,
                       display_names={"shortlist_rank": "序号", "target_gene": "目标基因",
                                      "target_name": "名称", "tf_id": "候选 TF", "tf_family": "家族",
                                      "subfamily": "亚家族", "binding_tier": "结合等级",
                                      "binding_evidence_level": "证据层级",
                                      "coexpression_r": "共表达 r",
                                      "coexpression_direction": "方向",
                                      "coexpression_fdr": "FDR",
                                      "pathogen_evidence": "病原响应",
                                      "provisional_score": "暂定分"})

    # --- 6 全部候选证据链 ---
    chain_rows = report
    chain_blocks = []
    for _, row in chain_rows.iterrows():
        chain_blocks.append(
            f"{int(row['rank'])}. {row['tf_family']}（{row['tier']}，得分 {float(row['weighted_score']):.1f}）\n"
            f"{row['evidence_chain']}"
        )
    doc.text_page("6. 全部候选的证据链", chain_blocks,
                  subtitle="每个候选可反向追溯到 motif、元件、目标基因与功能先验来源",
                  font_size=8.0)

    # --- 7 网络 ---
    doc.image_page("7. 候选 TF – 目标基因调控网络", figures["network"],
                   subtitle="连线为预测的 motif / 顺式元件证据，不代表已验证结合")

    # --- 8 敏感性 ---
    doc.image_page("8. 权重敏感性分析", figures["sensitivity"],
                   subtitle="改变权重后 Top 候选是否稳定；Spearman ρ 接近 1 表示排序稳健")

    # --- 9 QC ---
    doc.table_page("9. 模块级质量控制", qc_table,
                   subtitle="任一模块 FAIL 表示其结果不可用于最终结论", font_size=6.9,
                   max_rows=None,
                   display_names={"module": "模块", "check": "检查项", "expected": "期望",
                                  "actual": "实际", "status": "状态", "note": "说明"})

    # --- 10 限制与建议 ---
    def _de_enrichment(family: str) -> float | None:
        """从综合排序表取某家族的差异表达富集倍数（相对 TF 成员背景）。"""
        if ranking is None or ranking.empty or "de_enrichment" not in ranking.columns:
            return None
        rows = ranking[ranking["tf_family"].astype(str).str.casefold() == family.casefold()]
        if rows.empty:
            return None
        value = pd.to_numeric(rows.iloc[0]["de_enrichment"], errors="coerce")
        return float(value) if pd.notna(value) else None

    def _fmt_fold(value: float | None) -> str:
        return f"{value:.2f}" if value is not None else "NA"

    dof_de = _de_enrichment("Dof")
    wrky_de = _de_enrichment("WRKY")
    ap2_de = _de_enrichment("AP2/ERF")
    de_top_family, de_top_value = "", None
    if ranking is not None and not ranking.empty and "de_enrichment" in ranking.columns:
        ranked_de = ranking.assign(
            _de=pd.to_numeric(ranking["de_enrichment"], errors="coerce")
        ).dropna(subset=["_de"])
        if not ranked_de.empty:
            top_row = ranked_de.sort_values("_de", ascending=False).iloc[0]
            de_top_family, de_top_value = str(top_row["tf_family"]), float(top_row["_de"])

    bg_all = ctx.get("background_enrichment")
    bg_family = ctx.get("background_family")
    family_note = ""
    if bg_family is not None and not bg_family.empty:
        n_fam_sig = int((pd.to_numeric(bg_family["fdr"], errors="coerce") <= 0.05).sum())
        family_note = (
            f"家族层置换检验共 {len(bg_family)} 个家族×背景层组合，"
            f"其中 {n_fam_sig} 个通过 FDR≤0.05。"
        )
    if bg_all is not None and not bg_all.empty:
        n_layers = max(int(bg_all["background_type"].nunique()), 1)
        n_items = len(bg_all) // n_layers
        n_bg_sig = int((pd.to_numeric(bg_all["fdr"], errors="coerce") <= 0.05).sum())
        bg_conclusion = (
            f"{n_items:,} 个 motif/元件在两个背景层共 {len(bg_all):,} 次检验中，"
            + ("经 FDR 校正后均无一显著高于背景。" if n_bg_sig == 0
               else f"经 FDR 校正后仅 {n_bg_sig} 次达到 FDR≤0.05，不足以支撑家族特异性。")
            + family_note
        )
    else:
        bg_conclusion = "本轮未生成背景富集结果。"

    if de_top_family == "AP2/ERF" and ap2_de is not None:
        de_note = (f"AP2/ERF 的差异表达富集在家族中最高（{ap2_de:.2f} 倍），"
                   "但 motif 证据弱，属于表达驱动型候选。")
    else:
        de_note = (f"AP2/ERF 的差异表达富集为 {_fmt_fold(ap2_de)} 倍；"
                   f"本轮富集最高的是 {de_top_family or 'NA'}（{_fmt_fold(de_top_value)} 倍）。")

    doc.text_page(
        "10. 数据质量限制与后续建议",
        [
            "限制一：病原诱导与共表达证据现已扩展为三病原（Xoc E-GEOD-67588 多菌株、"
            "Xoo PRJDB13649、稻瘟 PRJNA523846），但仍全部来自公共数据："
            "稻瘟数据集为 1 次生物学实验 × 3 技术重复（meta 权重已降为 0.5，"
            "padj 仅作名义参考）；Xoo 数据集为 2dpi 单一时间点。"
            "三病原方向一致的 TF–靶标配对仅数百个，跨病原可复现性是真实约束；"
            "SA 直接处理层为根尖 RNA-seq（PRJNA882606），组织与浓度均与叶片免疫语境不同。"
            "相关不等于因果，meta 共表达亦不例外。",
            "限制二：PWM 矩阵主要来自拟南芥等模式植物（JASPAR plants），与水稻 W-box 等元件的\n"
            "序列偏好存在物种差异，可能低估 WRKY 等家族。为此在 motif 维度中并入策展顺式元件层，\n"
            "并对“仅元件支持”的家族做折减。",
            "限制三：家族级候选不等于具体成员。一个 motif 可被同家族多个成员识别，\n"
            "member 级候选需要更大队列的共表达与实验收缩才能确认。",
            "限制四：随机背景检验（随机基因组窗口 + 非目标基因启动子两层）显示，"
            f"{bg_conclusion}\n"
            "AAAG（DOFCORE）在全部目标与随机启动子中均存在，W-box 也在多数水稻启动子中出现，"
            "不具备家族区分力；motif 分已按背景富集做收缩，但该系数是探索性规则，不是结合概率。",
            "本轮的具体提示：Dof 的 motif 得分来自普遍存在的 AAAG，其差异表达富集为 "
            f"{_fmt_fold(dof_de)} 倍（TF 成员背景为 1.00），建议保留为候选但不作为第一优先；"
            "WRKY 的 W-box 同样不富集，但其差异表达富集为 "
            f"{_fmt_fold(wrky_de)} 倍、功能先验最高，且成员与目标基因共表达良好，综合证据强于 Dof；"
            f"{de_note}",
            "建议一：补充叶片 SA 处理（不做侵染）的 RNA-seq 或 qRT-PCR 时间序列，"
            "与当前病原诱导结果对照；现有 PRJNA882606 为根尖，不能替代叶片免疫语境。",
            "建议二：对 Tier1/Tier2 家族，用酵母单杂交（Y1H）或 EMSA 验证启动子结合，\n"
            "再用 qRT-PCR 验证 SA 处理下的表达响应。",
            "建议三：KAT1 等启动子存在与邻近基因重叠的情况，设计验证引物时需避开重叠区间。",
        ],
        subtitle="结论的边界条件与实验落地建议",
    )

    # --- 11 参数与版本 ---
    contrast_cfg = cfg["expression"].get("contrast", {}) or {}
    weights_cfg = cfg["integration"].get("weights", {}) or {}
    weights_text = "、".join(f"{key} {float(value):.2f}" for key, value in weights_cfg.items())
    layers_cfg = cfg["integration"].get("motif_layers", {}) or {}
    cis_weight = float(layers_cfg.get("cis_element_weight", 0.25))
    layers_text = (f"PWM {1 - cis_weight:.2f} + 策展元件 {cis_weight:.2f}；"
                   f"仅元件支持折减系数 {float(layers_cfg.get('cis_only_factor', 0.6)):.2f}")
    params = [
        f"基因组与注释：{cfg['project']['genome_version']}（MSU/RGAP release 7，主注释）",
        f"RAP-DB 交叉验证：release {cfg['databases'].get('rapdb', {}).get('release', 'NA')}"
        "（位点映射 / CGSNL 基因名 / 代表转录本 TSS）",
        f"启动子窗口：{cfg['promoter']['upstream_lengths']} bp，主窗口 {cfg['promoter']['primary_length']} bp",
        f"motif 后端：{cfg['motif']['backend']}；p 值阈值 {cfg['motif']['pvalue_threshold']}；"
        f"FDR {cfg['motif']['fdr_threshold']}",
        f"表达数据：{cfg['expression'].get('dataset', 'NA')}（EBI Expression Atlas）；"
        f"对比 {contrast_cfg.get('factor', 'NA')} vs {contrast_cfg.get('control', 'NA')}；"
        f"相关阈值 |r|≥{cfg['expression'].get('correlation_threshold')}",
        f"背景模型：{cfg['motif']['background']}；假阳性计数 {cfg['motif'].get('pseudocount')}",
        f"整合权重：{weights_text}",
        f"motif 内部分层：{layers_text}",
        "motif 背景校正：家族层置换 q≤0.05 才保留（否则校正系数记 0），"
        "再按 C = min(1, log2 FE) × (1−q) 收缩",
        "共表达维度：0.5×成员命中率富集（相对可检验 TF 成员，含弱收缩）+ "
        "0.3×top-3 |r| 均值 + 0.2×靶标覆盖率；不再直接用 max|r| 与靶标并集",
        "差异表达：逐菌株 3v3 + 共同对照随机效应 meta，t 参考 / Satterthwaite 自由度",
        f"排序策略：{cfg['integration']['strategy']}",
        "软件版本：" + "；".join(f"{k} {v}" for k, v in versions.items() if k != "platform"),
        f"运行平台：{versions.get('platform', '')}",
    ]
    doc.text_page("11. 参数、数据库与软件版本", params + [
        "全部中间结果、原始证据表与运行日志随项目目录交付，可逐条回溯到 motif 命中、\n"
        "元件计数与数据库文件校验值。",
    ], subtitle="可复现性记录")

    # --- 12 交付说明与后续计划 ---
    doc.text_page("12. 交付说明与后续计划", [
        f"本轮交付（{datetime.now().strftime('%Y-%m-%d')}）包含：\n"
        "① 可一键复现的分析 pipeline（6 个分析模块 + 初始化检查）；② 家族级候选排序与稳定性分析；\n"
        f"③ {len(member_ranking) if member_ranking is not None else 0:,} 个成员的暂定排序；"
        f"④ {len(shortlist) if shortlist is not None else 0} 个 TF×target 实验候选；"
        "⑤ PDF 报告与 Excel 数据附件。",
        "不在本轮交付范围内：\n"
        "① 直接结合证据（ChIP/DAP/Y1H/EMSA）——框架已建，待策展；\n"
        "② 叶片 SA 处理数据——现有 PRJNA882606 为根尖；③ 体内功能验证。",
        "下一步（按优先级）：\n"
        "P1 直接证据策展：为 Tier1 家族成员检索水稻 ChIP-seq / DAP-seq / Y1H / EMSA 与文献，"
        "录入 database/regulation/direct_evidence.tsv（3 级以上才计入）。\n"
        "P2 实验验证：对 5.5 节短名单执行 Y1H → EMSA → Dual-LUC；每个目标保留 2–3 个 TF。\n"
        "P3 SA 数据：PRJNA882606 根尖 RNA-seq 已接入并给出 8/9 个靶标的 SA 响应"
        "（CNL1 在根尖表达过低）；若需要叶片免疫语境，可补自测叶片 SA 处理 RNA-seq，"
        "再评估是否将 SA 响应并入评分。",
        "交付物清单：\n"
        "results/06_report/Rice_SA_TF_Final_Report.pdf（本报告）；\n"
        "results/06_report/Rice_SA_TF_Final_Report.docx（可编辑 Word 版）；\n"
        "results/06_report/Rice_SA_TF_Results.xlsx（数据附件）；\n"
        "results/05_integration/candidate_shortlist.xlsx（实验候选）；\n"
        "results/05_integration/family_stability.tsv（稳定性）；\n"
        "results/baseline/（基线快照 manifest；交付时用 snapshot_main --action verify 复核\n"
        "并在 verification_current.tsv 记录逐文件 MD5）。",
        "复现方式：python run_pipeline.py --config config/config.yaml\n"
        "全部外部数据已缓存于 database/ 下，离线可重跑。",
    ], subtitle="本轮范围、未完成事项与下一阶段优先级")

    doc.close()
    return path


def write_docx(records: list[dict], path: Path) -> Path:
    """把 PDF 生成时记录的内容写成可编辑的 Word 版本（结构一致，不做二次排版）。"""
    from docx import Document
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.oxml.ns import qn
    from docx.shared import Inches, Mm, Pt, RGBColor

    doc = Document()
    section = doc.sections[0]
    section.page_width, section.page_height = Mm(210), Mm(297)
    section.left_margin = section.right_margin = Mm(18)
    section.top_margin = section.bottom_margin = Mm(18)

    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(9.5)
    normal.element.rPr.rFonts.set(qn("w:ascii"), "Times New Roman")
    normal.element.rPr.rFonts.set(qn("w:hAnsi"), "Times New Roman")
    normal.element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
    normal.element.rPr.rFonts.set(qn("w:cs"), "Times New Roman")

    for style_name in ("Heading 1", "Heading 2"):
        style = doc.styles[style_name]
        style.font.name = "Times New Roman"
        style.element.get_or_add_rPr().get_or_add_rFonts().set(qn("w:ascii"), "Times New Roman")
        style.element.get_or_add_rPr().get_or_add_rFonts().set(qn("w:hAnsi"), "Times New Roman")
        style.element.get_or_add_rPr().get_or_add_rFonts().set(qn("w:eastAsia"), "宋体")

    # 去掉主题字体属性并显式指定字体，否则未设置的样式会回退到等线/Calibri
    for rfonts in doc.styles.element.iter(qn("w:rFonts")):
        for attr in ("w:asciiTheme", "w:hAnsiTheme", "w:eastAsiaTheme", "w:cstheme"):
            rfonts.attrib.pop(qn(attr), None)
        rfonts.set(qn("w:ascii"), "Times New Roman")
        rfonts.set(qn("w:hAnsi"), "Times New Roman")
        rfonts.set(qn("w:cs"), "Times New Roman")
        rfonts.set(qn("w:eastAsia"), "宋体")

    first = True
    for rec in records:
        kind = rec.get("type")
        if kind == "cover":
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            run = p.add_run(rec["title"])
            run.bold = True
            run.font.size = Pt(26)
            run.font.color.rgb = RGBColor(0x1F, 0x3B, 0x57)
            doc.add_paragraph()
            for line in rec["lines"]:
                p = doc.add_paragraph(line)
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                p.runs[0].font.size = Pt(11)
                p.runs[0].font.color.rgb = RGBColor(0x5C, 0x66, 0x72)
            doc.add_paragraph()
            for item in rec["bullets"]:
                p = doc.add_paragraph("· " + item)
                p.runs[0].font.size = Pt(10.5)
            doc.add_paragraph()
            p = doc.add_paragraph(rec["note"])
            p.runs[0].font.size = Pt(9)
            p.runs[0].font.color.rgb = RGBColor(0x8A, 0x4B, 0x2A)
            doc.add_page_break()
            first = False
            continue

        if not first:
            doc.add_page_break()
        first = False

        heading = doc.add_heading(rec.get("title", ""), level=1)
        for run in heading.runs:
            run.font.name = "Times New Roman"
            run._element.get_or_add_rPr().get_or_add_rFonts().set(qn("w:eastAsia"), "宋体")
            run.font.size = Pt(16)
            run.font.color.rgb = RGBColor(0x1F, 0x3B, 0x57)
        if rec.get("subtitle"):
            p = doc.add_paragraph()
            run = p.add_run(rec["subtitle"])
            run.italic = True
            run.font.size = Pt(9)
            run.font.color.rgb = RGBColor(0x5C, 0x66, 0x72)

        if kind == "text":
            for block in rec["paragraphs"]:
                p = doc.add_paragraph(block)
                p.paragraph_format.space_after = Pt(6)
                p.paragraph_format.line_spacing = 1.3
                for run in p.runs:
                    run.font.size = Pt(9.5)
        elif kind == "table":
            data = rec["data"]
            table = doc.add_table(rows=1, cols=len(data.columns))
            table.style = "Table Grid"
            table.autofit = True
            for index, column in enumerate(data.columns):
                cell = table.rows[0].cells[index]
                cell.text = str(column)
                for paragraph in cell.paragraphs:
                    for run in paragraph.runs:
                        run.bold = True
                        run.font.size = Pt(7)
                        run.font.name = "Times New Roman"
                        run._element.get_or_add_rPr().get_or_add_rFonts().set(qn("w:eastAsia"), "宋体")
            for _, row in data.iterrows():
                cells = table.add_row().cells
                for index, value in enumerate(row.tolist()):
                    cells[index].text = "" if pd.isna(value) else str(value)
                    for paragraph in cells[index].paragraphs:
                        for run in paragraph.runs:
                            run.font.size = Pt(6.8)
        elif kind == "image":
            image = rec.get("image")
            if image is not None and Path(image).exists():
                p = doc.add_paragraph()
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                p.add_run().add_picture(str(image), width=Inches(6.2))

    doc.save(path)
    return path


def build_excel(path: Path, ctx: dict) -> Path:
    sheets = {
        "候选排序": ctx["ranking"],
        "候选排序_不计motif": ctx.get("motif_agnostic", pd.DataFrame()),
        "证据链": ctx["report"],
        "家族统计": ctx["family_stats"] if ctx["family_stats"] is not None else pd.DataFrame(),
        "顺式元件汇总": ctx["cis_summary"] if ctx["cis_summary"] is not None else pd.DataFrame(),
        "质量控制": ctx["qc_table"],
        "权重敏感性": ctx["sensitivity"],
        "基因信息": ctx["genes"],
        "RAP-DB交叉验证": ctx.get("rapdb", pd.DataFrame()),
        "目标基因DE": ctx.get("target_de", pd.DataFrame()),
        "差异表达汇总": ctx.get("de_summary", pd.DataFrame()),
        "共表达汇总": ctx.get("coexpr_summary", pd.DataFrame()),
        "meta共表达汇总": ctx.get("meta_summary_tbl", pd.DataFrame()),
        "meta共表达明细": ctx.get("meta_tbl", pd.DataFrame()),
        "meta与旧口径对照": ctx.get("meta_vs_xoc", pd.DataFrame()),
        "靶标跨病原三档": ctx.get("pathogen_targets", pd.DataFrame()),
        "OsERF101扰动": ctx.get("oserf101_pert", pd.DataFrame()),
        "背景富集检验": ctx.get("background_enrichment", pd.DataFrame()),
        "家族稳定性": ctx.get("family_stability", pd.DataFrame()),
        "成员级排序": ctx.get("member_ranking", pd.DataFrame()),
        "成员稳定性": ctx.get("member_stability", pd.DataFrame()),
        "证据稳健性": ctx.get("robustness", pd.DataFrame()),
        "情景定义": ctx.get("scenario_defs", pd.DataFrame()),
        "SA响应(部分)": ctx.get("sa_response", pd.DataFrame()),
        "直接证据记录": ctx.get("direct_records", pd.DataFrame()),
        "实验候选": ctx.get("shortlist", pd.DataFrame()),
    }
    return tables.write_xlsx(sheets, path, notes={
        "说明": "本表为报告的数据附件；各模块完整原始输出见 results/ 对应目录",
        "生成时间": datetime.now().isoformat(timespec="seconds"),
    })
