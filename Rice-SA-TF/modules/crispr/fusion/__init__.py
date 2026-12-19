# -*- coding: utf-8 -*-
"""Fusion audit layer for the vfinal3_revision1 CRISPR vector method.

This subpackage integrates audited components contributed by team MVPs into
the canonical vfinal3_revision1 pipeline, without relaxing any admission gate:

- ``bcfd.py`` (adapted from wujiaqin's MVP ``bulge_off_target.py`` and
  ``bulge_audit.py``; author May-597): transparent genome-wide bulge-extended
  CFD (bCFD) cross-audit plus a regional brute-force cross-check
  (``scan_region_bruteforce``).
- ``isoform.py`` (adapted from aleph31's MVP ``knockout_bio.RiceIsoformConcordance``):
  RAP-DB 2026-02-05 + Ensembl Plants 57 + PRJDB13649 multi-annotation
  isoform concordance audit.
- ``genotyping_qc.py`` (adapted from aleph31's MVP ``knockout_bio.py`` /
  ``genotyping_pro.py``): SantaLucia (2004) NN Tm, full-length antiparallel
  hairpin and 3'-anchored dimer QC for T0 genotyping primers.
- ``protocol_compat.py`` (inspired by wujiaqin's ``pyl_docx_vectors.py`` and
  wuhaoyu's 2014-manual promoter layout): informational comparison of current
  OsU6a-OsU6c vs 2014-manual OsU3-OsU6a 19/20-nt spacer rules.
- ``backbone_verify.py``: pure-Python SnapGene ``.dna`` parser and read-only
  audit of a user-provided pYLCRISPR/Cas9Pubi-H backbone map against the
  public reference KR029109.1 (sequence variants, BsaI Golden Gate interface,
  primer sites, CDS translation, Phase B 2-cassette compatibility).
- ``vector_assembler.py`` (adapted from aleph31's MVP
  ``vector_assembler_zeng2018.py``): complete Zeng 2018 Method-2 + BsaI Golden
  Gate circular plasmid simulator/assembler with custom backbone support
  (SnapGene ``.dna``/FASTA) and an independent Biopython re-parse verifier.
- ``run_fusion_audit.py``: CLI orchestration; all outputs stay in the local
  data directory (never committed to main).
"""
