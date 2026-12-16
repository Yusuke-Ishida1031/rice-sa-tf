# -*- coding: utf-8 -*-
"""
Phase 2: Top3 candidate TF family (WRKY / AP2/ERF / bZIP) phylogenetic trees.

Method
- Members: unique TFs of each family appearing in any SA target's top20
  (results/05_integration/top20_TF_per_SA_gene.tsv)
- Isoform: the longest transcript carrying the family's Pfam DNA-binding
  domain (ties: higher bit score); longest protein if no domain hit. Within
  that isoform the C-terminal-most domain hit is used, so multi-domain genes
  (Group I WRKY N+C) are represented consistently. Terminal stop '*' stripped.
- Primary tree: Pfam domain region only (full-length paralog alignments are
  dominated by divergent non-domain sequence; see tree_comparison.tsv).
- Secondary tree: full-length protein (sensitivity check, RF vs primary).
- Alignment: FAMSA (pyfamsa); columns with >50% gaps removed.
- Distance: p-distance over shared non-gap positions; NJ (Bio.Phylo).
- Support: 1000 nonparametric bootstrap replicates (alignment-column resampling),
  split canonicalization anchored on a fixed leaf (unrooted convention).
  Short alignments show a few points of node-support variance by resampling:
  nodes with support <50 are treated as unresolved and never used for
  construct/decisions; only terminal branches with support >=70 are cited.
- Domain choice (within the chosen isoform): WRKY takes the C-terminal-most hit
  (Group I N+C design); AP2/ERF and bZIP take the highest bit-score hit (ties:
  longer hit, then C-terminal-most). Hits covering <80% of the Pfam model are
  flagged partial in members.tsv (kept, positions cited cautiously).
- Cross-checks (domain alignment, per family):
  * JTT-corrected distance + NJ + 1000 bootstrap (in-house JTT correction:
    PAML/pyvolve exchangeability matrix, uniform-rate mean-diagonal inversion
    of 1 - sum_i pi_i P_ii(t); Biopython DistanceCalculator has no JTT model)
  * ML tree: IQ-TREE, JTT + 1000 ultrafast bootstrap (external binary, optional)

Outputs (results/07_phylogeny/)
- {WRKY,AP2ERF,bZIP}/members.tsv                     member + isoform + domain info (+coverage)
- .../alignment_domain_{full,trimmed}.fa             domain MSA used for primary tree
- .../alignment_fulllen_{full,trimmed}.fa            full-length MSA (sensitivity)
- .../tree.nwk / tree.png / tree_clades.tsv          primary (domain) tree
- .../tree_jtt.nwk / tree_clades_jtt.tsv             JTT-corrected cross-check tree
- .../tree_ml.nwk / tree_clades_ml.tsv               IQ-TREE ML cross-check tree
- .../tree_fulllen.nwk / tree_clades_fulllen.tsv     full-length tree
- redundant_pairs.tsv                                zero-distance duplicate pairs (keep one)
- top3_family_trees.pdf                              3-page figure (one page per family)
- top3_family_members.tsv, tree_comparison.tsv       summary + method sensitivity

Usage: python modules/phylogeny/build_trees.py
"""
import csv
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
from Bio import Phylo
from Bio.Phylo.TreeConstruction import (DistanceMatrix,
                                        DistanceTreeConstructor)
from pyfamsa import Aligner, Sequence as FSSeq

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle
from matplotlib import colormaps
from matplotlib.colors import Normalize

ROOT = Path(__file__).resolve().parents[2]
TOP20 = ROOT / "results" / "05_integration" / "top20_TF_per_SA_gene.tsv"
PEP = ROOT / "database" / "annotation" / "all.pep"
PFAM = ROOT / "database" / "annotation" / "all.pfam"
OUT = ROOT / "results" / "07_phylogeny"

FAMILIES = {"WRKY": "WRKY", "AP2/ERF": "AP2ERF", "bZIP": "bZIP"}
FAM_MODELS = {                      # Pfam DNA-binding domain per family
    "WRKY": {"PF03106"},
    "AP2/ERF": {"PF00847"},
    "bZIP": {"PF00170", "PF07716"},
}
LOCUS_RE = re.compile(r"LOC_Os\d{2}g\d{5}")
GAP_MAX_FRAC = 0.5                  # drop alignment columns with >50% gaps
N_BOOT = 1000
RNG_SEED = 20261119
DOMAIN_PICK = {"WRKY": "cterminal",        # WRKY: C-terminal-most (Group I N+C design)
               "AP2/ERF": "bestbit",       # AP2/ERF, bZIP: highest bit-score hit
               "bZIP": "bestbit"}
COV_MIN = 0.8                       # domain hits covering <80% of the Pfam model -> partial
# Pfam model lengths used as the coverage denominator. Source: max hmm_match_end
# observed across the full all.pfam annotation (66,337 proteins); PF00170 has a
# full 1-63 hit, matching the official Pfam LENG=63. PF07716 observed max is 54;
# 55 is kept as a conservative +1 denominator (official LENG unavailable --
# pfam.xfam.org offline), which can only lower coverage; the two PF07716
# candidates (0.95/0.98) are "ok" under either value. A +/-1 shift does not
# change any candidate's partial/ok call at COV_MIN=0.8.
HMM_MODEL_LEN = {"PF03106": 60, "PF00847": 55, "PF00170": 63, "PF07716": 55}
IQTREE_EXE = ROOT / "work" / "tools" / "iqtree" / "iqtree-2.4.0-Windows" / "bin" / "iqtree2.exe"


# --------------------------------------------------------------------------- input
def load_top20():
    """family -> tf_id -> {family, annotation, targets:set, ranks:list, meta_r:dict}"""
    fam_members = defaultdict(dict)
    with open(TOP20, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            fam, fid = row["tf_family"], row["tf_id"]
            if fam not in FAMILIES:
                continue
            info = fam_members[fam].setdefault(
                fid, {"tf_id": fid, "family": fam, "annotation": row["annotation"],
                      "targets": set(), "ranks": [], "meta_r": {}})
            info["targets"].add(row["target_name"])
            info["ranks"].append(int(row["rank_in_target"]))
            info["meta_r"][row["target_name"]] = float(row["coexpr_r_meta"])
    return fam_members


def load_isoforms(loci):
    """locus -> {isoform_id: protein_seq}. Terminal stop codon '*' stripped."""
    want = set(loci)
    out = defaultdict(dict)
    cur_id, cur_seq = None, []

    def _flush():
        if cur_id is None:
            return
        m = LOCUS_RE.match(cur_id)
        if m and m.group(0) in want:
            seq = "".join(cur_seq).rstrip("*")
            if seq:
                out[m.group(0)][cur_id] = seq

    with open(PEP, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                _flush()
                cur_id, cur_seq = line[1:].split()[0], []
            else:
                cur_seq.append(line.strip())
    _flush()
    return out


def load_pfam_domains(loci):
    """locus -> [(pfam_acc, start, end, bit_score, isoform_id, hmm_start, hmm_end)]
    (protein coords 1-based inclusive; hmm coords track the model coverage)."""
    want = set(loci)
    hits = defaultdict(list)
    with open(PFAM, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            m = LOCUS_RE.match(row["model"])
            if not m or m.group(0) not in want:
                continue
            try:
                hits[m.group(0)].append((row["hmm_acc"].split(".")[0],
                                         int(row["prot_match_start"]),
                                         int(row["prot_match_end"]),
                                         float(row["bit_score"]), row["model"],
                                         int(row["hmm_match_start"]),
                                         int(row["hmm_match_end"])))
            except ValueError:
                continue
    return hits


def select_isoforms(fam, loci, isoforms, domains):
    """Pick one isoform per locus and the domain used for the primary tree.

    Isoform choice: among isoforms carrying a family domain hit, take the
    longest protein (ties: higher domain bit score, then isoform id); if no
    isoform carries a domain hit, take the longest protein. This avoids
    truncated isoforms and keeps the choice independent of where the domain
    happens to sit in each isoform.
    Domain choice (within the chosen isoform):
    - WRKY: the C-terminal-most hit, so multi-domain genes (Group I N+C) are
      represented consistently;
    - AP2/ERF, bZIP: the highest bit-score hit (ties: longer model span, then
      C-terminal-most) -- the C-terminal rule was designed for WRKY Group I.
    The hit's coverage of the Pfam model is recorded; hits below COV_MIN are
    flagged partial in members.tsv (kept, tree positions cited cautiously).
    """
    chosen = {}
    for loc in loci:
        recs = isoforms.get(loc, {})
        if not recs:
            continue
        by_iso = defaultdict(list)
        for h in domains.get(loc, []):
            if h[0] in FAM_MODELS[fam]:
                by_iso[h[4]].append(h)
        if by_iso:
            # longest domain-carrying isoform; tie -> best bit -> lowest id
            iso = sorted(by_iso,
                         key=lambda k: (-len(recs.get(k, "")),
                                        -max(h[3] for h in by_iso[k]), k))[0]
            hits = by_iso[iso]
            if DOMAIN_PICK[fam] == "cterminal":
                h = max(hits, key=lambda x: (x[1], x[3]))       # C-terminal-most
            else:
                h = max(hits, key=lambda x: (x[3], x[6] - x[5], x[1]))  # best bit
            cov = (h[6] - h[5] + 1) / HMM_MODEL_LEN[h[0]] if h[0] in HMM_MODEL_LEN else None
            chosen[loc] = {"iso": iso, "seq": recs[iso],
                           "domain": (h[1], h[2]), "bit": h[3], "pfam": h[0],
                           "coverage": cov}
        else:
            iso = max(recs, key=lambda k: (len(recs[k]), k))
            chosen[loc] = {"iso": iso, "seq": recs[iso], "domain": None, "bit": None,
                           "pfam": None, "coverage": None}
    return chosen


# ---------------------------------------------------------------------- alignment
def align(seqs):
    fs = [FSSeq(n.encode(), s.encode()) for n, s in seqs]
    aln = Aligner(threads=0).align(fs)
    return [(rec.id.decode(), bytes(rec.sequence).decode()) for rec in aln]


def trim_alignment(aln, gap_max_frac=GAP_MAX_FRAC):
    arr = np.array([list(s) for _, s in aln], dtype="U1")
    keep = (arr == "-").mean(axis=0) <= gap_max_frac
    kept = arr[:, keep]
    return [(n, "".join(row)) for (n, _), row in zip(aln, kept)], keep


# ----------------------------------------------------------------------- distance
def p_distance_matrix(aln_trim):
    names = [n for n, _ in aln_trim]
    arr = np.array([list(s) for _, s in aln_trim], dtype="U1")
    n = len(names)
    dm = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            m = (arr[i] != "-") & (arr[j] != "-")
            cov = int(m.sum())
            p = 1.0 - (arr[i][m] == arr[j][m]).sum() / cov if cov else 1.0
            dm[i, j] = dm[j, i] = p
    return names, dm


def nj_tree(names, dm):
    lt = [[dm[i, j] for j in range(i + 1)] for i in range(len(names))]
    return DistanceTreeConstructor().nj(DistanceMatrix(names=names, matrix=lt))


# JTT-corrected distances (cross-check for uncorrected p-distance, which
# underestimates distances at this level of divergence, esp. AP2/ERF 0.674).
# JTT model (Jones, Taylor & Thornton 1992): exchangeability rates and residue
# frequencies from the PAML distribution (as bundled in pyvolve
# empirical_matrices.py); amino-acid order ACDEFGHIKLMNPQRSTVWY.
AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"
JTT_RATES = np.array([
    [0.0, 56.0, 81.0, 105.0, 15.0, 179.0, 27.0, 36.0, 35.0, 30.0, 54.0, 54.0, 194.0, 57.0, 58.0, 378.0, 475.0, 298.0, 9.0, 11.0],
    [56.0, 0.0, 10.0, 5.0, 78.0, 59.0, 69.0, 17.0, 7.0, 23.0, 31.0, 34.0, 14.0, 9.0, 113.0, 223.0, 42.0, 62.0, 115.0, 209.0],
    [81.0, 10.0, 0.0, 767.0, 4.0, 130.0, 112.0, 11.0, 26.0, 7.0, 15.0, 528.0, 15.0, 49.0, 16.0, 59.0, 38.0, 31.0, 4.0, 46.0],
    [105.0, 5.0, 767.0, 0.0, 5.0, 119.0, 26.0, 12.0, 181.0, 9.0, 18.0, 58.0, 18.0, 323.0, 29.0, 30.0, 32.0, 45.0, 10.0, 7.0],
    [15.0, 78.0, 4.0, 5.0, 0.0, 5.0, 40.0, 89.0, 4.0, 248.0, 43.0, 10.0, 17.0, 4.0, 5.0, 92.0, 12.0, 62.0, 53.0, 536.0],
    [179.0, 59.0, 130.0, 119.0, 5.0, 0.0, 23.0, 6.0, 27.0, 6.0, 14.0, 81.0, 24.0, 26.0, 137.0, 201.0, 33.0, 47.0, 55.0, 8.0],
    [27.0, 69.0, 112.0, 26.0, 40.0, 23.0, 0.0, 16.0, 45.0, 56.0, 33.0, 391.0, 115.0, 597.0, 328.0, 73.0, 46.0, 11.0, 8.0, 573.0],
    [36.0, 17.0, 11.0, 12.0, 89.0, 6.0, 16.0, 0.0, 21.0, 229.0, 479.0, 47.0, 10.0, 9.0, 22.0, 40.0, 245.0, 961.0, 9.0, 32.0],
    [35.0, 7.0, 26.0, 181.0, 4.0, 27.0, 45.0, 21.0, 0.0, 14.0, 65.0, 263.0, 21.0, 292.0, 646.0, 47.0, 103.0, 14.0, 10.0, 8.0],
    [30.0, 23.0, 7.0, 9.0, 248.0, 6.0, 56.0, 229.0, 14.0, 0.0, 388.0, 12.0, 102.0, 72.0, 38.0, 59.0, 25.0, 180.0, 52.0, 24.0],
    [54.0, 31.0, 15.0, 18.0, 43.0, 14.0, 33.0, 479.0, 65.0, 388.0, 0.0, 30.0, 16.0, 43.0, 44.0, 29.0, 226.0, 323.0, 24.0, 18.0],
    [54.0, 34.0, 528.0, 58.0, 10.0, 81.0, 391.0, 47.0, 263.0, 12.0, 30.0, 0.0, 15.0, 86.0, 45.0, 503.0, 232.0, 16.0, 8.0, 70.0],
    [194.0, 14.0, 15.0, 18.0, 17.0, 24.0, 115.0, 10.0, 21.0, 102.0, 16.0, 15.0, 0.0, 164.0, 74.0, 285.0, 118.0, 23.0, 6.0, 10.0],
    [57.0, 9.0, 49.0, 323.0, 4.0, 26.0, 597.0, 9.0, 292.0, 72.0, 43.0, 86.0, 164.0, 0.0, 310.0, 53.0, 51.0, 20.0, 18.0, 24.0],
    [58.0, 113.0, 16.0, 29.0, 5.0, 137.0, 328.0, 22.0, 646.0, 38.0, 44.0, 45.0, 74.0, 310.0, 0.0, 101.0, 64.0, 17.0, 126.0, 20.0],
    [378.0, 223.0, 59.0, 30.0, 92.0, 201.0, 73.0, 40.0, 47.0, 59.0, 29.0, 503.0, 285.0, 53.0, 101.0, 0.0, 477.0, 38.0, 35.0, 63.0],
    [475.0, 42.0, 38.0, 32.0, 12.0, 33.0, 46.0, 245.0, 103.0, 25.0, 226.0, 232.0, 118.0, 51.0, 64.0, 477.0, 0.0, 112.0, 12.0, 21.0],
    [298.0, 62.0, 31.0, 45.0, 62.0, 47.0, 11.0, 961.0, 14.0, 180.0, 323.0, 16.0, 23.0, 20.0, 17.0, 38.0, 112.0, 0.0, 25.0, 16.0],
    [9.0, 115.0, 4.0, 10.0, 53.0, 55.0, 8.0, 9.0, 10.0, 52.0, 24.0, 8.0, 6.0, 18.0, 126.0, 35.0, 12.0, 25.0, 0.0, 71.0],
    [11.0, 209.0, 46.0, 7.0, 536.0, 8.0, 573.0, 32.0, 8.0, 24.0, 18.0, 70.0, 10.0, 24.0, 20.0, 63.0, 21.0, 16.0, 71.0, 0.0]])
JTT_FREQS = np.array([0.07674791846504161, 0.019802979603940406, 0.05154394896912101,
                      0.06182993876340122, 0.04012595919748081, 0.07315192853696142,
                      0.022943979541120405, 0.05376094892478102, 0.05867593882648122,
                      0.09190390816192183, 0.02382597952348041, 0.042644959147100814,
                      0.05090094898198102, 0.04075195918496081, 0.05169094896618102,
                      0.06876492862470142, 0.05856493882870122, 0.06600492867990142,
                      0.014260989714780204, 0.032101969357960614])

# Q normalized to 1 expected substitution/site per unit t; symmetrized by the
# sqrt-frequency transform so eigh gives exp(tQ) diagonal terms V_ik^2 exactly.
_Q = JTT_RATES * JTT_FREQS[None, :]
np.fill_diagonal(_Q, -_Q.sum(axis=1))
_Q /= float((-JTT_FREQS * np.diag(_Q)).sum())
_SQ = np.sqrt(JTT_FREQS)[:, None] * _Q / np.sqrt(JTT_FREQS)[None, :]
_SQ = (_SQ + _SQ.T) / 2.0
_LAM, _VEC = np.linalg.eigh(_SQ)
_C = (JTT_FREQS[:, None] * _VEC ** 2).sum(axis=0)     # f(t) = sum_k C_k e^{t lam_k}
_T_GRID = np.linspace(0.0, 10.0, 2049)
_F_GRID = (_C[:, None] * np.exp(np.outer(_LAM, _T_GRID))).sum(axis=0)
_P_GRID = np.clip(1.0 - _F_GRID, 0.0, 1.0 - _F_GRID[-1] + 1e-12)  # monotone increasing


def jtt_correct(p):
    """p-distance -> JTT-corrected expected substitutions/site (grid interpolation)."""
    return float(np.interp(np.clip(p, 0.0, _P_GRID[-1]), _P_GRID, _T_GRID))


def jtt_distance_matrix(aln_trim):
    """JTT-corrected distance matrix (same shared-non-gap p-distance convention),
    returns (DistanceMatrix, mean corrected distance)."""
    names = [n for n, _ in aln_trim]
    arr = np.array([list(s) for _, s in aln_trim], dtype="U1")
    n = len(names)
    dm = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            m = (arr[i] != "-") & (arr[j] != "-")
            cov = int(m.sum())
            p = 1.0 - (arr[i][m] == arr[j][m]).sum() / cov if cov else 1.0
            dm[i, j] = dm[j, i] = jtt_correct(p)
    lt = [[dm[i, j] for j in range(i + 1)] for i in range(n)]
    return DistanceMatrix(names=names, matrix=lt), float(np.mean(dm[np.triu_indices(n, 1)]))


# ---------------------------------------------------------------------- bootstrap
def split_key(leaves, names, anchor):
    """Canonical unrooted bipartition: the side that does NOT contain the anchor."""
    s = frozenset(leaves)
    return (frozenset(names) - s) if anchor in s else s


def splits_of(tree, names):
    anchor, full = sorted(names)[0], frozenset(names)
    out = set()
    for cl in tree.get_nonterminals(order="preorder"):
        if cl is tree.root:
            continue
        s = split_key((t.name for t in cl.get_terminals()), names, anchor)
        if 1 < len(s) < len(full) - 1:
            out.add(s)
    return out


def bootstrap_support(aln_trim, dist="p", n_boot=N_BOOT, seed=RNG_SEED):
    rng = np.random.default_rng(seed)
    arr = np.array([list(s) for _, s in aln_trim], dtype="U1")
    names = [n for n, _ in aln_trim]
    ncol = arr.shape[1]
    cnt = Counter()
    for _ in range(n_boot):
        cols = rng.integers(0, ncol, ncol)
        if dist == "jtt":
            sub = [(nm, "".join(np.array(list(s), dtype="U1")[cols])) for nm, s in aln_trim]
            t = DistanceTreeConstructor().nj(jtt_distance_matrix(sub)[0])
        else:
            sub = arr[:, cols]
            n = len(names)
            dm = np.zeros((n, n))
            for i in range(n):
                for j in range(i + 1, n):
                    m = (sub[i] != "-") & (sub[j] != "-")
                    cov = int(m.sum())
                    p = 1.0 - (sub[i][m] == sub[j][m]).sum() / cov if cov else 1.0
                    dm[i, j] = dm[j, i] = p
            t = nj_tree(names, dm)
        for s in splits_of(t.root, names):
            cnt[s] += 1
    return {s: c / n_boot for s, c in cnt.items()}


def annotate_support(tree, names, support):
    for cl in tree.get_nonterminals(order="preorder"):
        if cl is tree.root:
            cl.confidence = None
            continue
        key = split_key((t.name for t in cl.get_terminals()), names, sorted(names)[0])
        cl.confidence = round(100.0 * support.get(key, 0.0), 1)


def clamp_negative(tree):
    n = 0
    for cl in tree.find_clades():
        if (cl.branch_length or 0) < 0:
            cl.branch_length, n = 0.0, n + 1
    return n


# ------------------------------------------------------------------------ plotting
def _nice_scale(span):
    """Round scale-bar length (~1/5 of tree span) to 1-2-5 x 10^k."""
    raw = max(span / 5.0, 1e-9)
    mag = 10 ** np.floor(np.log10(raw))
    for m in (1, 2, 5, 10):
        if raw <= m * mag:
            return m * mag
    return 10 * mag


def _short_tip(name):
    """LOC_Os01g07120 -> 01g07120 (full IDs documented in the page footnote)."""
    return name[6:] if name.startswith("LOC_Os") else name


def _tip_color(n_targets):
    """red >=3 targets, orange ==2, black <=1 (threshold-based: 4+ targets
    must stay red, a dict lookup would fall through to the default)."""
    return "#b2182b" if n_targets >= 3 else ("#e08214" if n_targets == 2 else "#4a4a4a")


def _render_tree(ax, tree, members, partial, unit="aa substitutions/site"):
    """Rectangular cladogram with short tip labels and support above nodes."""
    tips = tree.get_terminals()
    n = len(tips)
    y_of, xs = {}, {}

    def assign_y(cl, counter):
        if cl.is_terminal():
            y_of[id(cl)] = counter[0]
            counter[0] += 1
        else:
            for ch in cl.clades:
                assign_y(ch, counter)
            ys = [y_of[id(ch)] for ch in cl.clades]
            y_of[id(cl)] = (min(ys) + max(ys)) / 2

    assign_y(tree.root, [0])

    def assign_x(cl, x0):
        x = x0 + (cl.branch_length or 0.0)
        xs[id(cl)] = x
        for ch in cl.clades:
            assign_x(ch, x)

    assign_x(tree.root, 0.0)
    span = max(max(xs.values()), 1e-6)
    edge = "#2b2b2b"

    for cl in tree.get_nonterminals(order="preorder"):
        x_node = xs[id(cl)]
        ys = []
        for ch in cl.clades:
            ys.append(y_of[id(ch)])
            ax.plot([x_node, xs[id(ch)]], [y_of[id(ch)]] * 2, color=edge, lw=1.2,
                    solid_capstyle="round", zorder=2)
        ax.plot([x_node, x_node], [min(ys), max(ys)], color=edge, lw=1.2,
                solid_capstyle="round", zorder=2)

    # support values: place each number just LEFT of the node's vertical line,
    # floating above the incoming horizontal branch (ha=right, va=bottom). This
    # keeps the vertical line from cutting through the digits (the centered
    # style looked awkward), and the tip labels (which extend rightward) never
    # collide with it either.
    for cl in tree.get_nonterminals(order="preorder"):
        if cl is tree.root or cl.confidence is None:
            continue
        c = "#1a7f37" if cl.confidence >= 70 else ("#6b6b6b" if cl.confidence >= 50 else "#b0b0b0")
        ax.text(xs[id(cl)] - 0.012 * span, y_of[id(cl)] + 0.12, f"{cl.confidence:.0f}",
                fontsize=6.8, color=c, ha="right", va="bottom", zorder=6)

    for t in tips:
        nt = len(members[t.name]["targets"]) if t.name in members else 0
        col = _tip_color(nt)
        star = " *" if t.name in partial else ""
        ax.plot([xs[id(t)]], [y_of[id(t)]], marker="o", ms=4.5,
                mfc=col, mec="white", mew=0.7, zorder=5)
        ax.text(xs[id(t)] + 0.015 * span, y_of[id(t)], _short_tip(t.name) + star,
                fontsize=8, color=col, fontweight="bold" if nt >= 3 else "normal",
                va="center")

    sb = _nice_scale(span)
    ax.plot([0, sb], [-0.62, -0.62], color=edge, lw=1.4)
    ax.text(sb / 2, -0.78, f"{sb:g} {unit}", fontsize=7.5,
            ha="center", va="top", color=edge)

    ax.set_xlim(-0.05 * span, span * 1.30)
    # ylim deliberately matches the co-expression heatmap (-1.9..n-0.3, no flip)
    # so row i of the heatmap sits at exactly the same height as tips[i].
    ax.set_ylim(-1.9, n - 0.3)
    ax.axis("off")


def plot_family_page(tree, jtree, mtree, fam_label, members, target_order,
                     members_note, partial=None, pdf_pages=None, out_png=None):
    """2x2 page: NJ domain tree + meta-coexpression heatmap (top),
    JTT-corrected and IQ-TREE ML cross-check trees (bottom)."""
    partial = partial or set()
    tips = tree.get_terminals()
    n = len(tips)

    fig = plt.figure(figsize=(17, 11.2))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.55, 1.0], height_ratios=[1, 1],
                          left=0.035, right=0.985, top=0.865, bottom=0.105,
                          wspace=0.05, hspace=0.40)
    ax_nj, ah = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    ax_j, ax_m = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])

    _render_tree(ax_nj, tree, members, partial)
    ax_nj.set_title(f"主树：结构域序列 NJ（p-distance，bootstrap {N_BOOT}次）",
                    fontsize=10.5, loc="left", color="#222222")
    _render_tree(ax_j, jtree, members, partial)
    ax_j.set_title(f"交叉验证：JTT 校正距离 NJ（bootstrap {N_BOOT}次）",
                   fontsize=10.5, loc="left", color="#222222")
    if mtree is not None:
        _render_tree(ax_m, mtree, members, partial)
    else:
        ax_m.text(0.5, 0.5, "IQ-TREE 未运行，ML 树缺失", ha="center", va="center",
                  fontsize=11, color="#888888", transform=ax_m.transAxes)
        ax_m.axis("off")
    ax_m.set_title(f"交叉验证：IQ-TREE 最大似然（JTT 模型，UFBoot {N_BOOT}次）",
                   fontsize=10.5, loc="left", color="#222222")

    cmap, norm = colormaps["RdBu_r"], Normalize(vmin=-1, vmax=1)
    # Row i = tips[i], drawn at y=i on the same non-flipped ylim as the trees
    # (previously the heatmap ylim was reversed, which put tips[0] -- the tree's
    # BOTTOM leaf -- on the heatmap's TOP row, silently misaligning every row
    # against the adjacent tree). A per-row TF label makes the correspondence
    # explicit, since the JTT/ML trees have their own leaf orders.
    for i, t in enumerate(tips):
        mr = members.get(t.name, {}).get("meta_r", {})
        nt = len(members[t.name]["targets"]) if t.name in members else 0
        star = " *" if t.name in partial else ""
        ah.text(-0.08, i, _short_tip(t.name) + star, fontsize=7.5,
                color=_tip_color(nt), ha="right", va="center",
                fontweight="bold" if nt >= 3 else "normal")
        for j, tg in enumerate(target_order):
            r = mr.get(tg)
            face = "#efefef" if r is None else cmap(norm(r))
            ah.add_patch(Rectangle((j + 0.06, i - 0.38), 0.88, 0.76,
                                   facecolor=face, edgecolor="white", lw=1))
            if r is not None:
                ah.text(j + 0.5, i, f"{r:.2f}", fontsize=6.5, ha="center", va="center",
                        color="white" if abs(r) > 0.55 else "#222222", zorder=5)
    for j, tg in enumerate(target_order):
        ah.text(j + 0.5, -1.05, tg, fontsize=8, ha="center", va="top",
                rotation=40, color="#333333")
    ah.set_xlim(-1.05, len(target_order))
    ah.set_ylim(-1.9, n - 0.3)
    ah.axis("off")
    ah.set_title("与9个SA靶基因的meta共表达相关系数 r", fontsize=10, pad=14, color="#333333")

    fig.suptitle(f"{fam_label} 候选TF系统发育树（Pfam结构域，三法对比）",
                 fontsize=13.5, fontweight="bold", x=0.035, ha="left", y=0.972)
    fig.text(0.035, 0.932, members_note, fontsize=9, color="#444444", ha="left")
    fig.text(0.035, 0.900,
             f"FAMSA比对（gap>50%列剔除）；节点数字 = 支持率(%)：绿≥70 可引用 / 深灰50-70 / "
             f"浅灰<50 = unresolved（短比对重采样方差大，<50不作决策依据；决策仅引用≥70的末端分支）",
             fontsize=9, color="#555555", ha="left")
    fig.text(0.035, 0.052,
             "叶点标签为 LOC_Os 位点号（省略前缀）；颜色 = 关联靶基因数（红≥3 / 橙2 / 黑1）；"
             "* = Pfam域部分匹配（覆盖率<80%），树内位置谨慎引用",
             fontsize=9, color="#555555", ha="left")
    fig.text(0.035, 0.024,
             "热图 = coexpr_r_meta（红正、蓝负、灰未入top20）；热图行序与主树（左上）叶序一致（每行左侧标注TF号，"
             "JTT/ML 树叶序不同需按行标签核对）；三棵树均基于同一结构域比对，拓扑分歧与RF距离见 tree_comparison.tsv",
             fontsize=9, color="#555555", ha="left")

    if out_png is not None:
        fig.savefig(out_png, dpi=200)
    if pdf_pages is not None:
        pdf_pages.savefig(fig)
    plt.close(fig)


# --------------------------------------------------------------------------- main
def write_tree_files(tree, fdir, nwk_name, clades_name):
    """Write Newick + support-sorted clade table. NJ builder assigns internal
    names "InnerN"; the Newick writer concatenates name+confidence, which
    corrupts support labels -> clear internal names before writing."""
    for cl in tree.get_nonterminals():
        cl.name = None
    Phylo.write(tree, fdir / nwk_name, "newick")
    with open(fdir / clades_name, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["support_pct", "clade_size", "clade_members"])
        for cl in sorted((c for c in tree.get_nonterminals(order="preorder") if c is not tree.root),
                         key=lambda c: -(c.confidence or 0)):
            w.writerow([cl.confidence, len(cl.get_terminals()),
                        ",".join(sorted(x.name for x in cl.get_terminals()))])


def run_tree(seqs, fdir, label, primary):
    """Align -> trim -> p-distance NJ -> bootstrap -> save.
    Returns (tree, names, split set, stats incl. alignment and distance matrix)."""
    aln = align(seqs)
    with open(fdir / f"alignment_{label}_full.fa", "w", encoding="utf-8") as fh:
        for n, s in aln:
            fh.write(f">{n}\n{s}\n")
    aln_trim, keep = trim_alignment(aln)
    with open(fdir / f"alignment_{label}_trimmed.fa", "w", encoding="utf-8") as fh:
        for n, s in aln_trim:
            fh.write(f">{n}\n{s}\n")

    names, dm = p_distance_matrix(aln_trim)
    tree = nj_tree(names, dm)
    annotate_support(tree.root, names, bootstrap_support(aln_trim, dist="p"))
    stats = {"nseq": len(names), "ncol_full": keep.size, "ncol_trim": int(keep.sum()),
             "mean_pid": 1.0 - float(np.mean(dm[np.triu_indices(len(names), 1)])),
             "neg_branch": clamp_negative(tree), "aln_trim": aln_trim,
             "names": names, "dm": dm}

    nwk = "tree.nwk" if primary else "tree_fulllen.nwk"
    clades = "tree_clades.tsv" if primary else "tree_clades_fulllen.tsv"
    write_tree_files(tree, fdir, nwk, clades)
    return tree, names, splits_of(tree.root, names), stats


def run_ml_tree(fdir, tag):
    """IQ-TREE ML cross-check: JTT + ultrafast bootstrap on the trimmed domain
    alignment. Runs in an ASCII temp dir (external binary vs CJK project paths).
    Returns path of the written tree_ml.nwk, or None."""
    if not IQTREE_EXE.exists():
        print(f"[WARN] IQ-TREE not found at {IQTREE_EXE}; ML tree skipped", file=sys.stderr)
        return None
    with tempfile.TemporaryDirectory(prefix="iqtree_run_") as tmp:
        tmp = Path(tmp)
        shutil.copyfile(fdir / "alignment_domain_trimmed.fa", tmp / "aln.fa")
        cmd = [str(IQTREE_EXE), "-s", "aln.fa", "-m", "JTT", "-B", str(N_BOOT),
               "-T", "1", "--seed", str(RNG_SEED), "--prefix", "ml"]
        try:
            r = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8",
                               errors="replace", timeout=3600, cwd=tmp)  # IQ-TREE prints GBK on Windows
        except (OSError, subprocess.TimeoutExpired) as e:
            print(f"[WARN] IQ-TREE launch failed for {tag}: {e}", file=sys.stderr)
            return None
        if r.returncode != 0 or not (tmp / "ml.treefile").exists():
            print(f"[WARN] IQ-TREE failed for {tag}:\n{(r.stderr or r.stdout)[-600:]}",
                  file=sys.stderr)
            return None
        out = fdir / "tree_ml.nwk"
        shutil.copyfile(tmp / "ml.treefile", out)
    return out


def find_zero_pairs(fam, members, names, dm, fl_names, fl_dm):
    """Zero-distance leaf pairs on the primary domain tree: functional duplicate
    candidates -- one construct suffices, do not build both. Preference rule
    (transparent): keep the gene linked to more SA targets; tie -> lower locus id."""
    rows = []
    for i, j in combinations(range(len(names)), 2):
        if dm[i, j] != 0:
            continue
        a, b = names[i], names[j]
        ai, bj = fl_names.index(a), fl_names.index(b)
        fl_pid = 1.0 - fl_dm[ai, bj]
        ta, tb = len(members[a]["targets"]), len(members[b]["targets"])
        keep = a if ta > tb or (ta == tb and a < b) else b
        rows.append([fam, a, b, f"{1 - dm[i, j]:.3f}", f"{fl_pid:.3f}",
                     a[6:8] == b[6:8], ta, tb, keep])
    return rows


def main():
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False

    OUT.mkdir(parents=True, exist_ok=True)
    fam_members = load_top20()
    all_ids = [m["tf_id"] for fam in fam_members.values() for m in fam.values()]
    isoforms = load_isoforms(all_ids)
    domains = load_pfam_domains(all_ids)

    target_order = []
    with open(TOP20, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["target_name"] not in target_order:
                target_order.append(row["target_name"])

    summary, comparison, zero_pairs = [], [], []
    pdf = PdfPages(OUT / "top3_family_trees.pdf")
    for fam, tag in FAMILIES.items():
        members = fam_members[fam]
        fdir = OUT / tag
        fdir.mkdir(exist_ok=True)
        chosen = select_isoforms(fam, sorted(members), isoforms, domains)

        missing = [g for g in members if g not in chosen]
        if missing:
            print(f"[WARN] {fam}: no protein for {missing}", file=sys.stderr)
        no_dom = sorted(g for g, c in chosen.items() if c["domain"] is None)
        if no_dom:
            print(f"[WARN] {fam}: no {sorted(FAM_MODELS[fam])} domain hit for {no_dom}", file=sys.stderr)

        # member table with isoform / domain provenance + model coverage
        with open(fdir / "members.tsv", "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["tf_id", "n_targets", "targets", "best_rank_min", "isoform_used",
                        "protein_length", "pfam_domain", "domain_start", "domain_end",
                        "domain_length", "domain_bit_score", "hmm_model_len",
                        "domain_coverage", "domain_flag", "annotation"])
            for g, m in sorted(members.items(), key=lambda x: (-len(x[1]["targets"]), min(x[1]["ranks"]))):
                c = chosen.get(g, {})
                d = c.get("domain")
                cov = c.get("coverage")
                mlen = HMM_MODEL_LEN.get(c.get("pfam") or "", "NA")
                flag = "NA" if cov is None else ("partial" if cov < COV_MIN else "ok")
                w.writerow([g, len(m["targets"]), ";".join(sorted(m["targets"])), min(m["ranks"]),
                            c.get("iso", "NA"), len(c.get("seq", "")), c.get("pfam") or "NA",
                            d[0] if d else "NA", d[1] if d else "NA",
                            (d[1] - d[0] + 1) if d else "NA",
                            f"{c.get('bit'):.1f}" if c.get("bit") else "NA",
                            mlen, f"{cov:.2f}" if cov is not None else "NA", flag,
                            m["annotation"]])

        # ---- primary: Pfam domain tree (p-distance NJ)
        dom = [(g, c["seq"][c["domain"][0] - 1:c["domain"][1]])
               for g, c in chosen.items() if c["domain"]]
        if len(dom) < 4:
            print(f"[SKIP] {fam}: too few domain sequences", file=sys.stderr)
            continue
        dlen = sorted(len(s) for _, s in dom)
        note = (f"基于Pfam保守DNA结合结构域 {sorted(FAM_MODELS[fam])}，"
                f"{len(dom)}条序列，结构域长度 {dlen[0]}-{dlen[-1]} aa")
        tree, names, dom_splits, st = run_tree(dom, fdir, "domain", primary=True)
        partial = {g for g, c in chosen.items()
                   if c.get("coverage") is not None and c["coverage"] < COV_MIN}

        # ---- cross-check 1: JTT-corrected distance NJ (same trimmed alignment)
        jdm, jtt_mean = jtt_distance_matrix(st["aln_trim"])
        jtree = DistanceTreeConstructor().nj(jdm)
        annotate_support(jtree.root, names, bootstrap_support(st["aln_trim"], dist="jtt"))
        clamp_negative(jtree)
        write_tree_files(jtree, fdir, "tree_jtt.nwk", "tree_clades_jtt.tsv")
        jtt_splits = splits_of(jtree.root, names)
        jtt_shared, jtt_rf = len(dom_splits & jtt_splits), len(dom_splits ^ jtt_splits)

        # ---- cross-check 2: IQ-TREE ML (JTT + UFBoot)
        ml_shared, ml_rf = "NA", "NA"
        mtree = None
        ml_nwk = run_ml_tree(fdir, tag)
        if ml_nwk:
            mtree = Phylo.read(ml_nwk, "newick")
            clamp_negative(mtree)
            write_tree_files(mtree, fdir, "tree_ml.nwk", "tree_clades_ml.tsv")
            ml_splits = splits_of(mtree.root, names)
            ml_shared, ml_rf = len(dom_splits & ml_splits), len(dom_splits ^ ml_splits)

        # ---- page: NJ + heatmap (top), JTT + ML (bottom)
        plot_family_page(tree, jtree, mtree, fam, members, target_order,
                         members_note=note, partial=partial,
                         pdf_pages=pdf, out_png=fdir / "tree.png")

        # ---- sensitivity: full-length tree
        fl = [(g, c["seq"]) for g, c in chosen.items() if c["domain"]]
        fl_tree, fl_names, fl_splits, fl_st = run_tree(fl, fdir, "fulllen", primary=False)
        shared = len(dom_splits & fl_splits)
        rf = len(dom_splits ^ fl_splits)
        comparison.append([tag, len(names), st["ncol_trim"], f"{st['mean_pid']:.3f}",
                           fl_st["ncol_trim"], f"{fl_st['mean_pid']:.3f}",
                           len(dom_splits), shared, rf,
                           f"{jtt_mean:.3f}", jtt_shared, jtt_rf, ml_shared, ml_rf])

        zero_pairs.extend(find_zero_pairs(fam, members, names, st["dm"],
                                          fl_names, fl_st["dm"]))

        print(f"[{fam}] domain: {st['nseq']} seqs, cols {st['ncol_trim']}/{st['ncol_full']}, "
              f"mean pid {st['mean_pid']:.3f}, negative branches clamped {st['neg_branch']} | "
              f"JTT mean {jtt_mean:.3f}, shared {jtt_shared}/{len(dom_splits)}, RF {jtt_rf} | "
              f"ML shared {ml_shared}/{len(dom_splits)}, RF {ml_rf} | "
              f"fulllen: cols {fl_st['ncol_trim']}, mean pid {fl_st['mean_pid']:.3f} | "
              f"splits domain={len(dom_splits)} RF vs fulllen={rf}")

        for g, m in sorted(members.items()):
            summary.append([tag, g, len(m["targets"]), ";".join(sorted(m["targets"])),
                            min(m["ranks"]), chosen[g]["iso"], chosen[g]["pfam"] or "NA"])
    pdf.close()

    with open(OUT / "top3_family_members.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["family", "tf_id", "n_targets", "targets", "best_rank_min",
                    "isoform_used", "pfam_domain"])
        w.writerows(summary)
    with open(OUT / "tree_comparison.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["family", "n_taxa", "domain_cols", "domain_mean_pid",
                    "fulllen_cols", "fulllen_mean_pid",
                    "domain_splits", "shared_splits", "RF_distance",
                    "jtt_mean_distance", "jtt_vs_domain_shared", "jtt_vs_domain_RF",
                    "ml_vs_domain_shared", "ml_vs_domain_RF"])
        w.writerows(comparison)
    with open(OUT / "redundant_pairs.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["family", "gene_a", "gene_b", "domain_pid", "fulllen_pid",
                    "same_chromosome", "n_targets_a", "n_targets_b", "recommended_keep"])
        w.writerows(zero_pairs)
    print(f"[DONE] outputs under {OUT}")


if __name__ == "__main__":
    main()
