# -*- coding: utf-8 -*-
"""
Phase 2: Homology scan of the Top3-family candidate TFs (vector-design support).

Purpose
- Before building vectors (CRISPR KO / OE), find homologs of each of the 32
  candidate TFs: close paralogs in rice (redundancy + sgRNA off-target risk),
  near-identical pairs (KO compensation, guide design), tandem duplicates,
  and pairwise similarity within the candidate set itself.

Method
- Candidates: the isoforms selected in modules/phylogeny/build_trees.py
  (best Pfam DNA-binding domain carrier).
- Genome-wide scan: k-mer (k=6) prefilter against all 66,337 proteins in
  database/annotation/all.pep, then exact Smith-Waterman (parasail, BLOSUM62,
  gap 11/1) with traceback for candidate subjects.
- Identity / coverage computed from the alignment traceback.
- RAP-DB gene symbols attached via rapdb/RAP-MSU mapping + representative
  annotation; locus annotations from all.locus_brief_info.7.0.

Outputs (results/08_homology/)
- candidate_pairwise.tsv          all-vs-all within the 32 candidates
- homologs_per_TF.tsv             genome-wide homologs of each candidate
- candidate_homology_summary.tsv  one row per candidate: closest homolog,
                                  #close paralogs, tandem flag, uniqueness flag

Usage: python modules/homology/scan_homologs.py
"""
import csv
import gzip
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import parasail

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "phylogeny"))
import build_trees as bt  # noqa: E402  (reuses loaders/isoform selection)

PEP = ROOT / "database" / "annotation" / "all.pep"
BRIEF = ROOT / "database" / "annotation" / "all.locus_brief_info.7.0"
RAP_MAP = ROOT / "database" / "annotation" / "rapdb" / "RAP-MSU_2026-02-05.txt.gz"
RAP_ANNO = ROOT / "database" / "annotation" / "rapdb" / "IRGSP-1.0_representative_annotation_2026-02-05.tsv.gz"
OUT = ROOT / "results" / "08_homology"

K = 6
SW_OPEN, SW_EXT = 11, 1
TOP_CAND = 200                    # cap per query before SW
MIN_HOMOLOG_ID, MIN_HOMOLOG_COV = 0.25, 0.50
MIN_CLOSE_ID, MIN_CLOSE_COV = 0.40, 0.60
NEAR_ID = 0.90
TANDEM_MAX_GAP = 50000            # bp; <=50kb on the same chromosome = tandem array
LOCUS_RE = re.compile(r"LOC_Os(\d{2})g(\d{5})")
COORDS = {}                        # locus -> (chr, start, stop, ori); loaded in main()


# --------------------------------------------------------------------- input
def load_proteome():
    """isoform_id -> (seq, locus, description from MSU brief)."""
    brief = {}
    with open(BRIEF, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            brief[row["model"]] = (row["locus"], row["annotation"])
    prots = {}
    cur, buf = None, []
    with open(PEP, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if cur:
                    prots[cur[0]] = ("".join(buf), cur[1], cur[2])
                head = line[1:].split()[0]
                locus = LOCUS_RE.match(head)
                d = brief.get(head, (locus.group(0) if locus else head, ""))[1] if locus else ""
                cur = (head, locus.group(0) if locus else head,
                       d or brief.get(head, ("", ""))[1])
                buf = []
            else:
                buf.append(line.strip())
    if cur:
        prots[cur[0]] = ("".join(buf), cur[1], cur[2])
    return prots


def load_rap_symbols():
    """MSU locus -> (rap_symbol, rap_description) via RAP-MSU mapping (RAP -> MSU list)."""
    msu2rap = {}
    with gzip.open(RAP_MAP, "rt", encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[0].startswith("Os") and parts[1] != "None":
                for msu_id in parts[1].split(","):
                    msu_id = msu_id.strip()
                    m = LOCUS_RE.match(msu_id)
                    if m:
                        msu2rap[m.group(0)] = parts[0]
    rap_sym, rap_desc = {}, {}
    with gzip.open(RAP_ANNO, "rt", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            loc = row["Locus_ID"]
            rap_sym[loc] = row["RAP-DB Gene Symbol Synonym(s)"] or ""
            rap_desc[loc] = row["Description"] or ""
    out = {}
    for msu, rap in msu2rap.items():
        out[msu] = (rap_sym.get(rap, ""), rap_desc.get(rap, ""))
    return out


# ----------------------------------------------------------------- alignment
def sw_identity(q, s):
    """Smith-Waterman with traceback -> (identity, q_cov, s_cov)."""
    r = parasail.sw_trace(q, s, SW_OPEN, SW_EXT, parasail.blosum62)
    tb = r.traceback
    comp = tb.comp
    aln = len(comp)
    ident = comp.count("|") / aln if aln else 0.0
    qcov = (len(tb.query) - tb.query.count("-")) / len(q)
    scov = (len(tb.ref) - tb.ref.count("-")) / len(s)
    return ident, qcov, scov


def sanitize(s):
    return s.replace("*", "X").upper()


# ------------------------------------------------------------------ k-mer scan
def build_kmer_index(prots):
    """Global sorted (code, prot_idx) arrays for k-mer prefilter."""
    ids = list(prots)
    codes, owner = [], []
    app_c, app_o = codes.append, owner.append
    for i, pid in enumerate(ids):
        s = sanitize(prots[pid][0])
        for j in range(len(s) - K + 1):
            app_c(kmer_code(s[j:j + K]))
            app_o(i)
    h = np.array(codes, dtype=np.int64)
    o = np.array(owner, dtype=np.int32)
    order = np.argsort(h, kind="stable")
    return ids, h[order], o[order]


def prefilter(qhash, kh, ko, n_prot, min_shared):
    """Candidate protein indices sharing >= min_shared unique query k-mers."""
    qh = np.unique(np.array(qhash, dtype=np.int64))
    pos = np.searchsorted(kh, qh)
    pos = np.clip(pos, 0, len(kh) - 1)
    hit = kh[pos] == qh
    cand = ko[pos[hit]]
    if cand.size == 0:
        return []
    cnt = np.bincount(cand, minlength=n_prot)
    idx = np.nonzero(cnt >= min_shared)[0]
    order = np.argsort(-cnt[idx])
    return [(int(i), int(cnt[i])) for i in idx[order[:TOP_CAND]]]


def load_tf_families():
    """family -> [locus] for all 1,679 annotated rice TFs."""
    fam = defaultdict(list)
    with open(ROOT / "database" / "TF" / "rice_TF_families.tsv", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            fam[row["tf_family"]].append(row["gene_id"])
    return fam


def best_iso_per_locus(prots):
    """locus -> (isoform_id, seq, description): longest protein per locus."""
    out = {}
    for pid, (seq, loc, desc) in prots.items():
        if loc not in out or len(seq) > len(out[loc][1]):
            out[loc] = (pid, seq, desc)
    return out


# --------------------------------------------------------------------- tandem
def load_locus_coords():
    """locus -> (chr, start, stop, ori) from MSU7 brief info."""
    coords = {}
    with open(BRIEF, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            coords[row["locus"]] = (row["chr"], int(row["start"]), int(row["stop"]), row["ori"])
    return coords


def tandem_info(loc_a, loc_b):
    """(tandem_flag, genomic_gap_bp). Gap = intergenic distance; negative means
    the loci overlap. Same chromosome and gap <= TANDEM_MAX_GAP -> tandem."""
    a, b = COORDS.get(loc_a), COORDS.get(loc_b)
    if not a or not b or a[0] != b[0]:
        return "no", "NA"
    gap = max(a[1], b[1]) - min(a[2], b[2])
    return ("yes" if gap <= TANDEM_MAX_GAP else "no"), gap


def classify(ident, qcov, scov):
    if ident >= NEAR_ID and qcov >= 0.8 and scov >= 0.8:
        return "near_identical"
    if ident >= MIN_CLOSE_ID and qcov >= MIN_CLOSE_COV and scov >= MIN_CLOSE_COV:
        return "close_paralog"
    if ident >= MIN_HOMOLOG_ID and qcov >= MIN_HOMOLOG_COV and scov >= MIN_HOMOLOG_COV:
        return "homolog"
    return "weak"


# deterministic k-mer hashing: Python's built-in hash() on str is randomized
# per process (PYTHONHASHSEED), which made the prefilter non-reproducible.
_AA_BITS = 5
_AA_CODES = {c: i for i, c in enumerate("ACDEFGHIKLMNPQRSTVWYXBZU")}
_UNKNOWN_CODE = 30


def kmer_code(s):
    """Deterministic 6-mer code (base-32 packed, fits in int64)."""
    v = 0
    for ch in s:
        v = (v << _AA_BITS) | _AA_CODES.get(ch, _UNKNOWN_CODE)
    return v


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    fam_members = bt.load_top20()

    # candidates: same isoform choice as the trees
    cands = {}                     # locus -> {iso, seq, family}
    for fam in bt.FAMILIES:
        chosen = bt.select_isoforms(fam, sorted(fam_members[fam]),
                                    bt.load_isoforms(sorted(fam_members[fam])),
                                    bt.load_pfam_domains(sorted(fam_members[fam])))
        for g, c in chosen.items():
            cands[g] = {"iso": c["iso"], "seq": sanitize(c["seq"]), "family": fam}

    prots = load_proteome()
    rap = load_rap_symbols()
    tf_fams = load_tf_families()
    locus_best = best_iso_per_locus(prots)
    global COORDS
    COORDS = load_locus_coords()
    print(f"[i] {len(cands)} candidates, proteome {len(prots)} proteins, "
          f"TF families: WRKY={len(tf_fams['WRKY'])} AP2/ERF={len(tf_fams['AP2/ERF'])} "
          f"bZIP={len(tf_fams['bZIP'])}")

    ids, kh, ko = build_kmer_index(prots)
    id2idx = {p: i for i, p in enumerate(ids)}

    def symbol(loc):
        return rap.get(loc, ("", ""))

    # ---- 1) all-vs-all within candidates
    rows = []
    cl = list(cands)
    for i in range(len(cl)):
        for j in range(i + 1, len(cl)):
            a, b = cl[i], cl[j]
            ident, qc, sc = sw_identity(cands[a]["seq"], cands[b]["seq"])
            cls = classify(ident, qc, sc)
            tan, gap = tandem_info(a, b)
            rows.append([a, cands[a]["family"], b, cands[b]["family"],
                         f"{ident:.3f}", f"{qc:.2f}", f"{sc:.2f}", cls,
                         tan, gap])
    with open(OUT / "candidate_pairwise.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["tf_a", "family_a", "tf_b", "family_b", "identity",
                    "query_cov", "subject_cov", "class", "tandem", "genomic_gap_bp"])
        w.writerows(rows)

    # ---- 2) homolog scan per candidate
    #   (a) exhaustive Smith-Waterman vs all annotated TFs of the same family
    #   (b) k-mer prefilter scan vs the non-family proteome (non-TF homologs)
    hom_rows, summary = [], []
    for g in cl:
        info = cands[g]
        fam_universe = {loc for loc in tf_fams.get(info["family"], []) if loc != g}
        seen_loci = set()

        def record(loc, pid, ident, qc, sc, cls):
            nonlocal best, n_close, n_near, tandem_best
            if loc in seen_loci:
                return
            seen_loci.add(loc)
            tan, gap = tandem_info(g, loc)
            sym, desc = symbol(loc)
            fam_hit = cands[loc]["family"] if loc in cands else ""
            hom_rows.append([g, info["family"], loc, pid, fam_hit, f"{ident:.3f}",
                             f"{qc:.2f}", f"{sc:.2f}", cls, tan, gap,
                             sym, (desc or prots[pid][2])[:150]])
            if cls in ("close_paralog", "near_identical"):
                n_close += 1
            if cls == "near_identical":
                n_near += 1
            if tan:
                tandem_best = "yes"
            if best is None or ident > best[2]:
                best = (loc, pid, ident, cls, sym)

        best, n_close, n_near, tandem_best = None, 0, 0, "no"

        # (a) exhaustive same-family TF scan
        for loc in sorted(fam_universe):
            pid, seq, _ = locus_best[loc]
            ident, qc, sc = sw_identity(info["seq"], sanitize(seq))
            cls = classify(ident, qc, sc)
            if cls != "weak":
                record(loc, pid, ident, qc, sc, cls)

        # (b) k-mer scan of the remaining proteome (close non-TF homologs)
        fam_idx = {id2idx[p] for p, (s, l, d) in prots.items() if l in fam_universe}
        qhash = [kmer_code(info["seq"][j:j + K]) for j in range(len(info["seq"]) - K + 1)]
        min_shared = max(3, int(0.03 * len(qhash)))
        for idx, shared in prefilter(qhash, kh, ko, len(ids), min_shared):
            if idx in fam_idx:
                continue
            pid = ids[idx]
            loc = prots[pid][1]
            if loc == g or loc in seen_loci:
                continue
            ident, qc, sc = sw_identity(info["seq"], sanitize(prots[pid][0]))
            cls = classify(ident, qc, sc)
            if cls != "weak":
                record(loc, pid, ident, qc, sc, cls)
        # partner among candidates
        pair_rows = [r for r in rows if (r[0] == g or r[2] == g) and r[7] != "weak"]
        best_pair = max(pair_rows, key=lambda r: float(r[4])) if pair_rows else None
        best_pair_txt = ""
        if best_pair:
            partner = best_pair[2] if best_pair[0] == g else best_pair[0]
            best_pair_txt = f"{partner}({best_pair[4]})"
        sym_self = symbol(g)
        summary.append([g, info["family"], len(fam_members[info["family"]][g]["targets"]),
                        sym_self[0], f"{best[0]}|{best[2]:.2f}|{best[3]}" if best else "none",
                        "yes" if best and best[0] in cands else "no",
                        n_close, n_near, tandem_best,
                        "yes" if n_close == 0 else "no",
                        best_pair_txt if best_pair_txt else "none"])

    with open(OUT / "homologs_per_TF.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["candidate", "family", "homolog_locus", "homolog_isoform",
                    "in_candidates", "identity", "query_cov", "subject_cov",
                    "class", "tandem", "genomic_gap_bp", "rap_symbol", "description"])
        hom_rows.sort(key=lambda r: (r[0], -float(r[5])))
        w.writerows(hom_rows)
    with open(OUT / "candidate_homology_summary.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["candidate", "family", "n_targets", "rap_symbol", "best_genome_hit",
                    "best_hit_is_candidate", "n_close_paralogs", "n_near_identical",
                    "tandem_with_best_hit", "unique_in_family", "best_candidate_pair(identity)"])
        w.writerows(summary)

    # ---- console digest
    print("\n=== candidate-vs-candidate (class != weak) ===")
    for r in sorted(rows, key=lambda r: -float(r[4])):
        if r[7] != "weak":
            print(f"  {r[0]} ({r[1]}) vs {r[2]} ({r[3]}): id={r[4]} qcov={r[5]} scov={r[6]} "
                  f"[{r[7]}] tandem={r[8]}")
    print("\n=== per-candidate summary ===")
    for s in summary:
        print(f"  {s[0]} [{s[1]}] targets={s[2]} symbol={s[3] or '-'} | best_hit={s[4]} "
              f"in_cands={s[5]} close={s[6]} near={s[7]} tandem={s[8]} unique={s[9]} "
              f"| best_pair={s[10]}")
    near = [r for r in hom_rows if r[8] == "near_identical"]
    print(f"\n[i] near-identical genome pairs: {len(near)}; "
          f"candidates with zero close paralog: {sum(1 for s in summary if s[9] == 'yes')}/{len(summary)}")
    print(f"[DONE] outputs under {OUT}")


if __name__ == "__main__":
    main()
