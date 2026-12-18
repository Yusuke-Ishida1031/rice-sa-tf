# -*- coding: utf-8 -*-
"""Reference data loading for CRISPR target design.

Loads (all from database/, MSU release 7 on IRGSP-1.0):
- the pseudomolecule FASTA (all.chrs.con, Chr1..Chr12);
- transcript structures from all.gff3 (exon / CDS / UTR per isoform);
- Pfam domain hits (all.pfam) mapped to genomic coordinates via CDS chains;
- candidate TFs and their selected isoforms from the Phase-2 outputs
  (results/08_homology/candidate_homology_summary.tsv and
  results/07_phylogeny/{family}/members.tsv).
"""
import csv
import gzip
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GENOME = ROOT / "database" / "genome" / "all.chrs.con"
GFF3 = ROOT / "database" / "annotation" / "all.gff3"
PFAM = ROOT / "database" / "annotation" / "all.pfam"
HOMOLOGY_SUMMARY = ROOT / "results" / "08_homology" / "candidate_homology_summary.tsv"
PHYLO_DIR = ROOT / "results" / "07_phylogeny"
OUT_DIR = ROOT / "results" / "09_crispr"

COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


# ------------------------------------------------------------------ genome
def load_genome(chroms=None):
    """Return {chr_name: sequence-string}. Chr names kept as in the FASTA."""
    wanted = set(chroms) if chroms else None
    out, name, buf = {}, None, []
    with open(GENOME, encoding="ascii") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None and (wanted is None or name in wanted):
                    out[name] = "".join(buf).upper()
                name = line[1:].split()[0]
                buf = []
            elif wanted is None or name in wanted:
                buf.append(line)
    if name is not None and (wanted is None or name in wanted):
        out[name] = "".join(buf).upper()
    return out


# -------------------------------------------------------------------- gff3
class Transcript:
    """One mRNA isoform with exon/CDS/UTR chains (1-based inclusive coords)."""

    __slots__ = ("isoform", "locus", "chrom", "strand", "exons", "cds",
                 "five_utr", "three_utr", "spliced_len")

    def __init__(self, isoform, locus, chrom, strand):
        self.isoform = isoform
        self.locus = locus
        self.chrom = chrom
        self.strand = strand
        self.exons = []
        self.cds = []
        self.five_utr = []
        self.three_utr = []
        self.spliced_len = None

    def finalize(self):
        self.exons.sort(key=lambda e: e[0])
        self.cds.sort(key=lambda e: e[0])
        self.five_utr.sort(key=lambda e: e[0])
        self.three_utr.sort(key=lambda e: e[0])
        self.spliced_len = sum(e[1] - e[0] + 1 for e in self.cds)

    # -- coordinate helpers (all 1-based inclusive) -----------------------
    def cds_chain(self):
        """[(chrom_start, chrom_end, cds_offset_start, cds_offset_end)] ordered
        along the transcript (5'->3' respecting strand)."""
        segs = self.cds if self.strand == "+" else list(reversed(self.cds))
        chain, off = [], 0
        for s, e in segs:
            ln = e - s + 1
            chain.append((s, e, off + 1, off + ln))
            off += ln
        return chain

    def spliced_pos_of_cds_offset(self, off):
        """Map a 1-based CDS offset to (chrom_start, chrom_end).

        Strand-aware: on the plus strand CDS offsets increase with genomic
        coordinate (s + (off-o1)); on the minus strand the transcript 5' end
        is the higher genomic coordinate, so offset 1 sits at e and offsets
        decrease with genomic coordinate (e - (off-o1)).  The previous
        implementation ignored strand and mapped minus-strand CDS offsets to
        the wrong genomic positions (fixed 2026-12-17).
        """
        for s, e, o1, o2 in self.cds_chain():
            if o1 <= off <= o2:
                pos = s + (off - o1) if self.strand == "+" \
                    else e - (off - o1)
                return pos, pos
        raise ValueError(f"CDS offset {off} out of range for {self.isoform}")

    def cds_offset_of_genomic(self, pos):
        """CDS offset (1-based along spliced CDS) of a genomic position,
        or None when the position is outside the CDS."""
        for s, e, o1, o2 in self.cds_chain():
            if s <= pos <= e:
                if self.strand == "+":
                    return o1 + (pos - s)
                return o2 - (pos - s)
        return None

    def exon_index_of_genomic(self, pos):
        """1-based exon rank (5'->3' along the strand) containing pos, else 0."""
        segs = self.exons if self.strand == "+" else list(reversed(self.exons))
        for i, (s, e) in enumerate(segs):
            if s <= pos <= e:
                return i + 1
        return 0

    def contains_all_isoforms(self, pos, isoforms):
        """True when pos falls inside the exon chain of every listed isoform."""
        for t in isoforms:
            if t.exon_index_of_genomic(pos) == 0:
                return False
        return True

    def region_of_genomic(self, pos):
        """five_prime_UTR / CDS / three_prime_UTR / intron / upstream /
        downstream / intergenic relative to this transcript."""
        for s, e in self.five_utr:
            if s <= pos <= e:
                return "five_prime_UTR"
        for s, e in self.cds:
            if s <= pos <= e:
                return "CDS"
        for s, e in self.three_utr:
            if s <= pos <= e:
                return "three_prime_UTR"
        if self.exons:
            if pos < self.exons[0][0] or pos > self.exons[-1][1]:
                if self.strand == "+":
                    return "upstream" if pos < self.exons[0][0] else "downstream"
                return "downstream" if pos < self.exons[-1][0] else "upstream"
            return "intron"
        return "intergenic"


def load_transcripts(gff3_path=GFF3):
    """isoform_id -> Transcript (all isoforms in the GFF3)."""
    tx = {}
    with open(gff3_path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            chrom, _src, kind, start, end, _sc, strand, _ph, attrs = f
            if kind == "mRNA":
                d = dict(kv.split("=", 1) for kv in attrs.split(";") if "=" in kv)
                tid, parent = d["ID"], d.get("Parent", "")
                tx[tid] = Transcript(tid, parent, chrom, strand)
            elif kind in ("exon", "CDS", "five_prime_UTR", "three_prime_UTR"):
                d = dict(kv.split("=", 1) for kv in attrs.split(";") if "=" in kv)
                tid = d.get("Parent")
                t = tx.get(tid)
                if t is None:
                    continue
                seg = (int(start), int(end))
                if kind == "exon":
                    t.exons.append(seg)
                elif kind == "CDS":
                    t.cds.append(seg)
                elif kind == "five_prime_UTR":
                    t.five_utr.append(seg)
                else:
                    t.three_utr.append(seg)
    for t in tx.values():
        t.finalize()
    return tx


def load_locus_transcripts(tx):
    """locus -> [Transcript] sorted by isoform number."""
    by_locus = {}
    for t in tx.values():
        by_locus.setdefault(t.locus, []).append(t)
    for k in by_locus:
        by_locus[k].sort(key=lambda t: t.isoform)
    return by_locus


# -------------------------------------------------------------------- pfam
def load_pfam(pfam_path=PFAM):
    """isoform_id -> [(hmm_acc, prot_start, prot_end)] (1-based protein coords)."""
    out = {}
    with open(pfam_path, encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            # the distributed file repeats its header every ~10k lines
            if row["prot_match_start"] == "prot_match_start":
                continue
            out.setdefault(row["model"], []).append(
                (row["hmm_acc"].split(".")[0],
                 int(row["prot_match_start"]), int(row["prot_match_end"]))
            )
    return out


def domain_genomic_interval(t: Transcript, acc, p_start, p_end):
    """Genomic (start,end) span of a Pfam domain (protein coords) on one
    transcript; works on both strands. Returns (lo, hi) genomic bounds."""
    off1 = (p_start - 1) * 3 + 1
    off2 = p_end * 3
    g1 = t.spliced_pos_of_cds_offset(off1)
    g2 = t.spliced_pos_of_cds_offset(off2)
    return min(g1[0], g2[0]), max(g1[0], g2[0])


def cds_offsets_in_genomic_interval(t: Transcript, start, end):
    """1-based inclusive genomic interval [start, end] -> sorted 1-based CDS
    offsets along the transcript (strand-aware; introns excluded)."""
    out = []
    for s, e, o1, o2 in t.cds_chain():
        ov_s, ov_e = max(s, start), min(e, end)
        if ov_s > ov_e:
            continue
        if t.strand == "+":
            out.extend(range(o1 + (ov_s - s), o1 + (ov_e - s) + 1))
        else:
            out.extend(range(o2 - (ov_e - s), o2 - (ov_s - s) + 1))
    return sorted(set(out))


def cds_offsets_between_cuts(t: Transcript, cut1, cut2):
    """CDS offsets deleted between two blunt cut positions (cut1, cut2]."""
    lo, hi = min(cut1, cut2), max(cut1, cut2)
    return cds_offsets_in_genomic_interval(t, lo + 1, hi)


# ------------------------------------------------------------- candidates
def load_candidates(family_filter=None):
    """[(locus, family, rap_symbol)] from the Phase-2b summary table."""
    out = []
    with open(HOMOLOGY_SUMMARY, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if family_filter and row["family"] not in family_filter:
                continue
            out.append((row["candidate"], row["family"], row.get("rap_symbol", "")))
    return out


def load_phenotype_members():
    """locus -> member row dict from the phylogeny members.tsv files
    (provides isoform_used and Pfam domain coordinates per candidate)."""
    out = {}
    for d in PHYLO_DIR.iterdir():
        mf = d / "members.tsv"
        if not mf.is_file():
            continue
        with open(mf, encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                out[row["tf_id"]] = row
    return out


def load_paralog_map():
    """locus -> [(homolog_locus, class, identity)] from homologs_per_TF.tsv."""
    src = ROOT / "results" / "08_homology" / "homologs_per_TF.tsv"
    out = {}
    with open(src, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            out.setdefault(row["candidate"], []).append(
                (row["homolog_locus"], row["class"], float(row["identity"]))
            )
    return out


def load_brief_annotation():
    """locus -> annotation text (all.locus_brief_info.7.0)."""
    import re
    brief = {}
    with open(ROOT / "database" / "annotation" / "all.locus_brief_info.7.0",
              encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            ann = row.get("annotation", "")
            brief[row["locus"]] = re.sub(r"^(Similar to|Rice genome annotation)", "", ann)[:80]
    return brief
