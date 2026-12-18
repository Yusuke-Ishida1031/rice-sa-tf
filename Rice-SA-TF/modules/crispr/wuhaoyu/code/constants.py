# -*- coding: utf-8 -*-
"""Constants of the pYLCRISPR/Cas9 (pYL) vector system.

All sequences below are public published data and are cited, not invented:

- sgRNA scaffold: extracted from GenBank KR029099 (pYLgRNA series, positions
  20-95 of the sgRNA feature 20..102), identical to the scaffold described in
  Ma X et al., Mol Plant 2015, 8:1274-1284; poly-T terminator follows.
- Promoter 4 nt adapter tails, promoter-specific 17 nt Method-2 prefixes and
  the transcription start-base rule (U3 -> A, U6 -> G) reproduce the behavior
  described in Zeng DC et al. 2018 (Sci Sin Vitae, protocol) and implemented
  by the CRISPR-GE web toolkit (Xie X et al., Mol Plant 2017, 10:1246-1249).
- Universal oligos (U-F, gR-R, Pps/Pgs series, PB-L/R, SP-L1/L2/R, Cas9-f/r)
  are Table 2 of Zeng DC et al. 2018, used verbatim with citation.
- The 93 nt sgRNA reference sequence used by CRISPR-GE for the target-sgRNA
  pairing check is embedded in the toolkit's result page (Xie 2017); it is
  kept here only to reproduce that check alongside the pYL scaffold.
"""

# sgRNA scaffold (76 nt) immediately 3' of the 20 nt protospacer in the pYL
# sgRNA expression cassette; Pol III terminator (7xT) appended separately.
SGRNA_SCAFFOLD_76 = (
    "GTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGC"
)
SGRNA_TERMINATOR = "TTTTTTT"

# 93 nt sgRNA reference used by CRISPR-GE for the "pairing with sgRNA" check.
SGRNA_PAIR_REF = (
    "GTTTCAGAGCTATGCTGGAAACAGCATAGCAAGTTGAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGCTTTT"
)
# pairing check runs against both references; the pYL scaffold is authoritative
SGRNA_PAIR_REFS = (SGRNA_SCAFFOLD_76, SGRNA_PAIR_REF)

# ---------------------------------------------------------------- promoters
# transcription start base: U3 promoters start with A, U6 promoters with G
PROMOTER_START_BASE = {
    "OsU3": "A", "OsU6a": "G", "OsU6b": "G", "OsU6c": "G",
    "AtU3b": "A", "AtU3d": "A", "AtU6-1": "G", "AtU6-29": "G",
}

# Method 1 (adapter ligation): 4 nt overhang contributed by the adapter,
# matching the BsaI(1) cut end of pYLgRNA-U# vectors (5'->3', adapter top strand)
METHOD1_TAIL4 = {
    "OsU3": "GGCA", "OsU6a": "GCCG", "OsU6b": "GTTG", "OsU6c": "TCAG",
    "AtU3b": "GTCA", "AtU3d": "GTCA", "AtU6-1": "ATTG", "AtU6-29": "ATTG",
}
METHOD1_ANTI_TAIL = "AAAC"  # scaffold-side overhang (BsaI(2) end)

# Method 2 (overlapping PCR): 17 nt promoter-specific 3' tail of the U#-T#
# reverse primer (sequence immediately upstream of the transcription start)
METHOD2_PREFIX17 = {
    "OsU3": "TGCCACGGATCATCTGC",
    "OsU6a": "CGGCAGCCAAGCCAGCA",
    "OsU6b": "CAACACAAGCGGCAGC",
    "OsU6c": "CTGAGCCTCAGCGCAG",
    "AtU3b": "TGACCAATGTTGCTCC",
    "AtU3d": "TGACCAATGGTGCTTTG",
    "AtU6-1": "CAATCACTACTTCGTCT",
    "AtU6-29": "CAATCTCTTAGTCGACT",
}
# 17 nt scaffold head appended after the target in the gR-T# forward primer
METHOD2_SCAFFOLD17 = SGRNA_SCAFFOLD_76[:17]  # GTTTTAGAGCTAGAAAT

# Promoter rotation for multi-sgRNA cassettes (monocot set). The first
# cassette uses the LacZ-tagged OsU6a vector as recommended in Zeng 2018
# (Fig. 2 + blue-white screening); the remaining order is a project
# convention -- the web tool lets the user pick a promoter per cassette and
# the paper only requires that promoters differ to avoid recombination.
PROMOTER_CYCLE = ["OsU6a", "OsU6c", "OsU3", "OsU6b"]

# ------------------------------------------------------- universal oligos
# Zeng DC et al. 2018, Table 2 (1st PCR universal primers)
PRIMER_U_F = "CTCCGTTTTACCTGTGGAATCG"
PRIMER_GR_R = "CGGAGGAAAATTCCATCCAC"

# 2nd PCR Golden-Gate position primers (BsaI non-palindromic overhangs);
# Pps-R is cassette position B-R -> 2, Pps-8 closes the array at B-L
PRIMER_PPS = {
    "B-R": "TTCAGAGGTCTCTACCGACTAGTCACGCGTATGGAATCGGCAGCAAA",
    "2": "TTCAGAGGTCTCTCTGACACTGGAATCGGCAGCAAAGG",
    "3": "TTCAGAGGTCTCTAAGACTTTGGAATCGGCAGCAAAGG",
    "4": "TTCAGAGGTCTCTGACTACATGGAATCGGCAGCAAAGG",
    "5": "TTCAGAGGTCTCTGGACTAGTGGAATCGGCAGCAAAGG",
    "6": "TTCAGAGGTCTCTTCTGCAATGGAATCGGCAGCAAAGG",
    "7": "TTCAGAGGTCTCTAGGTTTCTGGAATCGGCAGCAAAGG",
    "8": "TTCAGAGGTCTCTCGCTGATTGGAATCGGCAGCAAAGG",
}
PRIMER_PGS = {
    "2": "AGCGTGGGTCTCGTCAGGGTCCATCCACTCCAAGCTC",
    "3": "AGCGTGGGTCTCGTCTTCACTCCATCCACTCCAAGCTC",
    "4": "AGCGTGGGTCTCGAGTCCTTTCCATCCACTCCAAGCTC",
    "5": "AGCGTGGGTCTCGGTCCACATCCATCCACTCCAAGCTC",
    "6": "AGCGTGGGTCTCGCAGATAGTCCATCCACTCCAAGCTC",
    "7": "AGCGTGGGTCTCGACCTCAATCCATCCACTCCAAGCTC",
    "8": "AGCGTGGGTCTCGAGCGTTCTCCATCCACTCCAAGCTC",
    "B-L": "AGCGTGGGTCTCGCTCGACGCGTATCCATCCACTCCAAGC",
}
# flanking amplification primers for re-amplifying a partially lost array
PRIMER_PB_L = "GCGCGCGGTCTCTACCGACTAGTCACGC"
PRIMER_PB_R = "GCGCGCGGTCTCGCTCGACGCGTATCCATC"
# vector sequencing primers
PRIMER_SP_L1 = "GCGGTGTCATCTATGTTACTAG"
PRIMER_SP_L2 = "GTCGTGCTCCACATGTTGACC"
PRIMER_SP_R = "TGCAATAACTTCGTATAGGCT"
# transformant Cas9 presence check
PRIMER_CAS9_F = "CTGACGCTAACCTCGACAAG"
PRIMER_CAS9_R = "CCGATCTAGTAACATAGATGACACC"

# 2nd-PCR primer pairing table (Zeng 2018, Table 3): n cassettes -> n pairs
def golden_gate_pairings(n_cassettes):
    """Return [(Pps_key, Pgs_key, cassette_index)] for n sgRNA cassettes."""
    if not 1 <= n_cassettes <= 8:
        raise ValueError("pYL Golden Gate array supports 1-8 cassettes per level")
    keys = ["B-R", "2", "3", "4", "5", "6", "7", "8"]
    pairs = []
    for i in range(n_cassettes):
        pps = keys[i]
        pgs = str(i + 2) if i + 1 < n_cassettes else "B-L"
        pairs.append((pps, pgs, i + 1))
    return pairs

# SpeI and MluI sites introduced between cassettes (Zeng 2018, Table 2 note):
# used for diagnostic digestion of assembled binary vectors
DIAG_SITES = {"SpeI": "ACTAGT", "MluI": "ACGCGT"}

# 4 靶点表达盒的启动子排列：pYLCRISPR/Cas9-MH/B 使用说明（刘耀光实验室 2014）4.4：
# 1 靶点 U3；2 靶点 U3-U6a；3 靶点 U3-U6a-U6b；4 靶点 U3-U6a-U6b-U6c。
# 启动子轮换顺序固定后，盒序优化只调整哪个转录本占哪个位置，不再改动启动子序列。
PROMOTER_LAYOUT_4 = ["OsU3", "OsU6a", "OsU6b", "OsU6c"]

# 2 靶点表达盒（单基因双靶点敲除载体）：使用说明 4.4 规定 U3—U6a。
PROMOTER_LAYOUT_2 = ["OsU3", "OsU6a"]

# 各启动子 gRNA 表达盒扩增长度（bp）：BsaI 切前/切后，见使用说明 4.6(b)。
# 原文 U6c 记为 924 bp(984 bp)，切后不应长于切前，按 BsaI 切除 30 bp 计为 894。
CASSETTE_AMPLICON_BP = {
    "OsU3": (564, 534),
    "OsU6a": (629, 599),
    "OsU6b": (515, 485),
    "OsU6c": (924, 894),
}

