"""表格与 FASTA 输出工具。"""
from __future__ import annotations

from pathlib import Path

import pandas as pd


def write_tsv(df: pd.DataFrame, path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, encoding="utf-8-sig")
    return path


def write_xlsx(sheets: dict[str, pd.DataFrame], path: str | Path, notes: dict | None = None) -> Path:
    """多表 Excel；每张表自动列宽，附可选说明页。"""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        for name, df in sheets.items():
            sheet = name[:31]
            df.to_excel(writer, sheet_name=sheet, index=False)
            _autosize(writer.sheets[sheet], df)
        if notes:
            note_df = pd.DataFrame(
                [{"项目": k, "内容": str(v)} for k, v in notes.items()]
            )
            note_df.to_excel(writer, sheet_name="说明", index=False)
            _autosize(writer.sheets["说明"], note_df)
    return path


def _autosize(worksheet, df: pd.DataFrame, max_width: int = 60) -> None:
    from openpyxl.utils import get_column_letter

    for idx, column in enumerate(df.columns, start=1):
        values = [str(column)] + [str(v) for v in df[column].head(200).tolist()]
        width = min(max(len(v) for v in values) + 2, max_width)
        worksheet.column_dimensions[get_column_letter(idx)].width = width


def write_fasta(records: list[tuple[str, str]], path: str | Path, width: int = 70) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for header, seq in records:
            fh.write(f">{header}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")
    return path


def read_fasta(path: str | Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    name = None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                records[name] = []
            elif name is not None:
                records[name].append(line)
    return {k: "".join(v) for k, v in records.items()}
