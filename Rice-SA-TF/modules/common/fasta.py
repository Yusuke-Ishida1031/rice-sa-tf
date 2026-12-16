"""轻量 FASTA 索引读取（避免加载整个基因组到内存）。"""
from __future__ import annotations

from pathlib import Path


class FastaReader:
    """按字节偏移随机读取 FASTA，坐标采用 1-based 闭区间。"""

    def __init__(self, path: str | Path) -> None:
        self.path = Path(path)
        if not self.path.exists():
            raise FileNotFoundError(f"FASTA 不存在: {self.path}")
        self.index: dict[str, dict] = {}
        self._build_index()

    def _build_index(self) -> None:
        name: str | None = None
        seq_start = 0
        line_bases: int | None = None
        line_width = 0
        length = 0

        with open(self.path, "rb") as fh:
            while True:
                line = fh.readline()
                if not line:
                    break
                if line.startswith(b">"):
                    if name is not None:
                        self.index[name] = {
                            "offset": seq_start,
                            "line_bases": line_bases or 0,
                            "line_width": line_width,
                            "length": length,
                        }
                    name = line[1:].decode("utf-8", "replace").split()[0]
                    seq_start = fh.tell()
                    line_bases = None
                    line_width = 0
                    length = 0
                else:
                    stripped = line.rstrip(b"\r\n")
                    if line_bases is None:
                        line_bases = len(stripped)
                        line_width = len(line)
                    length += len(stripped)
            if name is not None:
                self.index[name] = {
                    "offset": seq_start,
                    "line_bases": line_bases or 0,
                    "line_width": line_width,
                    "length": length,
                }

    @property
    def contigs(self) -> list[str]:
        return list(self.index)

    def length(self, chrom: str) -> int:
        return self.index[chrom]["length"]

    def fetch(self, chrom: str, start: int, end: int) -> str:
        """返回 [start, end]（1-based，闭区间）的序列；越界自动截断。"""
        if chrom not in self.index:
            raise KeyError(f"序列名不在 FASTA 索引中: {chrom}")
        meta = self.index[chrom]
        seq_len = meta["length"]
        start = max(1, int(start))
        end = min(int(end), seq_len)
        if end < start:
            return ""

        line_bases = meta["line_bases"]
        line_width = meta["line_width"]
        offset = meta["offset"] + (start - 1) // line_bases * line_width + (start - 1) % line_bases
        n_bases = end - start + 1
        approx_bytes = n_bases + (n_bases // line_bases + 3) * (line_width - line_bases) + 16

        with open(self.path, "rb") as fh:
            fh.seek(offset)
            raw = fh.read(approx_bytes)
        seq = b"".join(raw.split()).decode("utf-8", "replace").upper()
        return seq[:n_bases]
