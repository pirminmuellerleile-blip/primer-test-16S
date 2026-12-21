# Changelog

## v3.2 (2026-12-21)
- **Primer fix:** 806R_2 corrected from `GGACTACVSGGGTATCTAAT` (typo; S at
  position 9 mismatched 261 of 262 target copies) to `GGACTACNVGGGTWTCTAAT`
  (Apprill et al. 2015). Steps 3 and 5 were rerun; only the 515F_2/806R_2 rows
  changed.
- **New step 6** (`scripts/06_export_excel.py`): all result tables in one
  workbook (`results/all_results.xlsx`, not tracked, ~30 MB).
- **New step 7** (`scripts/07_summary_excel.py`): summary workbook
  (`results/summary.xlsx`) with:
  - the 480 bp length check for Illumina 2 × 250 bp;
  - a weighted score and ranking;
  - charts and a species map.
- **Reproducibility:**
  - `environment.yml` (pinned versions);
  - `run_pipeline.sh` (one command, logs per step, tool check);
  - `scripts/install_obitools4.sh`;
  - `scripts/download_silva.sh` (MD5-verified);
  - `docs/methods.md`.
- The target reference set (`data/taxonomy/`, `data/16S/`) and the SILVA
  habitat classification (`data/offtarget/habitat_terms.tsv`, `summary.tsv`) are
  now tracked. The genome choice and the classification are therefore fixed,
  even if NCBI changes its reference genomes.

## v3.1 (2026-12-03)
- One step 3: the protected 3′ bases (5) and the mismatch settings (0, 2) are
  read from `input/settings.txt` and shared by steps 3 and 5. The separate 3′
  scan (step 3b) was removed.

## v3.0 (2026-12-03)
- Rebuild of the v2.1 notebook as scripts:
  - start from a species list;
  - one reference genome per species;
  - obipcr in silico PCR;
  - chapter 1 (specificity check) and chapter 2 (off-target check against
    freshwater SILVA 144, with optional sewage).
- Validated against v2.1: 25,152 copy-level comparisons, identical.
