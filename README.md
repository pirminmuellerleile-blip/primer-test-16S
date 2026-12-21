# In silico 16S rRNA primer-pair test for freshwater pathogen metabarcoding

This pipeline finds the best 16S rRNA primer pair for metabarcoding freshwater
samples from Kenya and Guatemala for bacterial pathogens. It runs a
reproducible in silico test with two parts:

| Chapter | Question | Key metrics |
|---|---|---|
| **1 Specificity check** | Do the primers amplify the target species, and can the targets be told apart by their amplicon? | coverage, unique resolution |
| **2 Off-target check** | What else does each pair amplify in freshwater (chloroplasts, mitochondria, 18S, host DNA)? Do freshwater bacteria give the same amplicon as a target? | off-target share, decoys, resolution against freshwater |

Then all pairs are ranked under the sequencing limit (Illumina 2 × 250 bp, so the
longest amplicon may be at most 480 bp).

**Current result (v3.2):**
- 27F/534R (up to 546 bp) and 926F/1392R (up to 505 bp) are too long for
  2 × 250 bp.
- Among the remaining pairs, the score ranks **341F/805R** (0.738),
  **338F/806R** (0.736) and **27F/357R** (0.728) at the top.
- Within the length limit, 27F/357R resolves the most targets against
  freshwater (31 of 44), but covers only 29 targets without mismatches.

See [Results](#results) and `results/summary.xlsx`.

---

## Contents
1. [Repository layout](#repository-layout)
2. [Installation](#installation)
3. [Quick start](#quick-start)
4. [Configuration (inputs)](#configuration-inputs)
5. [Pipeline steps](#pipeline-steps)
6. [Outputs](#outputs)
7. [Results](#results)
8. [Validation](#validation)
9. [Assumptions and limitations](#assumptions-and-limitations)
10. [Working in VS Code](#working-in-vs-code)
11. [Methods, references, changelog](#methods-references-changelog)

---

## Repository layout

```
primer-test-16S/
├── README.md                this file
├── CHANGELOG.md             version history
├── environment.yml          conda environment (pinned versions)
├── run_pipeline.sh          runs all or selected steps, with a log per step
├── docs/
│   └── methods.md           methods text + references (for reports and papers)
├── input/                   YOUR files: the only ones you edit
│   ├── settings.txt             questions to answer before a run (mismatches, 3' protection)
│   ├── species.tsv              target species, one name per line (header "species")
│   ├── primers_pairs.tsv        primer pairs to test
│   ├── habitat_keywords.tsv     what counts as freshwater in SILVA (chapter 2)
│   ├── host_mitogenomes.tsv     host mitogenomes (human, livestock, fish)
│   └── species_of_interest.rtf  original species list (not used by the pipeline)
├── scripts/
│   ├── 01_species_to_taxonomy.py     step 1  names -> NCBI TaxID + taxonomy
│   ├── 02_get_16S.py                 step 2  one genome per species -> all 16S copies
│   ├── 03_insilico_pcr.py            step 3  in silico PCR, coverage, resolution
│   ├── 04_get_freshwater_reference.py step 4 freshwater reference from SILVA
│   ├── 05_offtarget_check.py         step 5  off-target + decoy check
│   ├── 06_export_excel.py            step 6  all tables in one workbook
│   ├── 07_summary_excel.py           step 7  summary workbook: ranking + charts
│   ├── install_obitools4.sh          installs obipcr into the conda env
│   └── download_silva.sh             downloads SILVA 144 (MD5-checked)
├── data/                    created by the pipeline (do not edit)
│   ├── taxonomy/   16S/         tracked: the exact target reference set used
│   ├── offtarget/               tracked: habitat_terms.tsv, summary.tsv only
│   └── genomes/  silva/         NOT tracked (2.7 GB, re-downloaded by steps 2 and 4)
├── results/
│   ├── 1_specificity_check/
│   ├── 2_offtarget_check/
│   ├── summary.xlsx             key metrics, ranking, charts
│   └── all_results.xlsx         all tables (NOT tracked, ~30 MB, step 6)
└── logs/                    what each step printed
```

Files that are **not on GitHub** because of their size are rebuilt by the
pipeline:
- `data/genomes/`, `data/silva/`, the large files in `data/offtarget/`;
- `results/2_offtarget_check/*_decoy_hits.tsv` (35–100 MB);
- `results/all_results.xlsx`.

## Installation

The pipeline was developed on macOS (Apple Silicon). It runs on any
macOS or Linux system with conda.

```bash
# 1. get the code
git clone https://github.com/pirminmuellerleile-blip/primer-test-16S.git
cd primer-test-16S

# 2. conda environment (python, NCBI datasets, samtools, barrnap, entrez-direct, openpyxl)
conda env create -f environment.yml
conda activate primers

# 3. OBITools4 (obipcr) - not on bioconda; installs the official release binaries
bash scripts/install_obitools4.sh

# 4. SILVA 144 SSU Ref + metadata (~2.5 GB, once; only needed for chapter 2)
bash scripts/download_silva.sh

# 5. check that everything is found
bash run_pipeline.sh check
```

Run every command from the project folder. Run `conda activate primers` in
every new terminal.

| Tool | Version | Used for |
|---|---|---|
| Python | 3.13 | all steps (standard library; openpyxl 3.1.5 for steps 6–7) |
| NCBI Datasets CLI (`datasets`, `dataformat`) | 18.41.1 | taxonomy, genome selection and download (steps 1–2) |
| samtools | 1.24 | cutting out the 16S copies (step 2) |
| barrnap | 1.10.6 | independent 16S copy count (step 2, cross-check) |
| OBITools4 (`obipcr`) | 4.5.3 | in silico PCR (steps 3, 5) |
| Entrez Direct (`efetch`) | 26.0 | host mitogenomes (step 4) |
| SILVA SSU Ref | 144 | freshwater reference (step 4) |

## Quick start

```bash
conda activate primers
bash run_pipeline.sh              # all steps 1-7 (download SILVA first, see Installation)
bash run_pipeline.sh 3 5 6 7      # after changing primers or settings
bash run_pipeline.sh 4 5 6 7      # after changing habitat keywords
bash run_pipeline.sh 1 2 3 5 6 7  # after changing the species list
```

Every step writes its log to `logs/<step>.log`. You can also run each script
on its own (`python scripts/03_insilico_pcr.py`); `--help` lists the options.

## Configuration (inputs)

### `input/settings.txt`: answer before a run
Steps 3 and 5 both use these answers, so both chapters follow the same rules:

| Question | Setting | Current answer |
|---|---|---|
| How many bases at the 3′ end of each primer must match perfectly? (the polymerase starts there; a 3′ mismatch usually blocks the PCR) | `protected_3prime_bases` | **5** |
| How many mismatches per primer should be allowed? (one block of result columns per value) | `mismatches` | **0 2** |
| Optional: how many bases at the 5′ end must match perfectly? | `protected_5prime_bases` | 0 |

The settings of each run are saved next to its results (`settings_used.txt`).

### `input/primers_pairs.tsv`
Tab-separated with this header:
```
Primer F	Primer rev	Primer name F	Primer name rev
```
- One row per pair.
- Sequences 5′→3′; the reverse primer exactly as published.
- IUPAC codes allowed.
- Every pair needs a unique name pair.

Check the tabs with `cat -et input/primers_pairs.tsv` (tab = `^I`).

| Pair | Forward (5′→3′) | Reverse (5′→3′) | Region |
|---|---|---|---|
| 27F / 534R | AGAGTTTGATCCTGGCTCAG | ATTACCGCGGCTGCTGG | V1–V3 |
| 341F / 805R | CCTACGGGNGGCWGCAG | GACTACHVGGGTATCTAATCC | V3–V4 |
| 515F / 806R_3 | GTGYCAGCMGCCGCGGTAA | GGACTACNVGGGTWTCTAAT | V4 |
| 27F / 357R | AGAGTTTGATCCTGGCTCAG | CTGCTGCCTYCCGTA | V1–V2 |
| 338F / 806R | ACTCCTACGGGAGGCAGCA | GGACTAC**H**VGGGTWTCTAAT | V3–V4 |
| 515F_2 / 806R_2 | GTGCCAGCMGCCGCGGTAA | GGACTACNVGGGTWTCTAAT | V4 |
| 799F / 1193R | AACMGGATTAGATACCCKG | ACGTCATCCCCACCTTCC | V5–V7 |
| 926F / 1392R | AAACTYAAAKGAATTGRCGG | ACGGGCGGTGWGTRC | V6–V8 |

**Note on 806R, H versus N at position 8:**
- 338F/806R uses the original EMP 806R (Caporaso et al. 2011, `…CTAC`**H**`VGG…`).
- The 515F pairs use the revised version (Apprill et al. 2015, **N**), which also
  binds SAR11/LD12.
- For the 44 targets both versions give identical amplicons.
- In freshwater, N amplifies about 450 more SAR11/LD12 sequences with 0
  mismatches. With 515F and 2 mismatches it also amplifies more eukaryotic 18S
  and chloroplast sequences (+1,121 18S, +410 chloroplast).

### `input/species.tsv`
One name per line, header `species`. Old names are resolved automatically
(*Clostridium difficile* → *Clostridioides difficile*). Misspellings are not
guessed: they go to `data/taxonomy/names_to_check.tsv` with NCBI's suggestions.

### `input/habitat_keywords.tsv` and `input/host_mitogenomes.tsv`
- `habitat_keywords.tsv`: one regular expression per row and category, used in
  step 4.
- `host_mitogenomes.tsv`: GenBank accession and name of each host mitogenome.

## Pipeline steps

| Chapter | Step | Script | Main output |
|---|---|---|---|
| 1 Specificity | 1 Species names → TaxID + taxonomy | `01_species_to_taxonomy.py` | `data/taxonomy/` |
| 1 Specificity | 2 One reference genome per bacterium → all 16S copies | `02_get_16S.py` | `data/16S/all_16S.fa` |
| 1 Specificity | 3 In silico PCR, coverage, resolution | `03_insilico_pcr.py` | `results/1_specificity_check/` |
| 2 Off-target | 4 Freshwater reference from SILVA + host mitogenomes | `04_get_freshwater_reference.py` | `data/offtarget/` |
| 2 Off-target | 5 Off-target + decoy check (with and without `--sewage`) | `05_offtarget_check.py` | `results/2_offtarget_check/` |
| Report | 6 All result tables in one workbook | `06_export_excel.py` | `results/all_results.xlsx` |
| Report | 7 Summary: length check, score, ranking, charts | `07_summary_excel.py` | `results/summary.xlsx` |

### Step 1: species names → taxonomy
Each name is looked up with `datasets summary taxonomy`.
- Bacteria go to `species_bacteria.tsv` and are used in the 16S test.
- All others go to `species_not_bacteria.tsv`. They need a different marker
  (for example 18S) and are not tested here.

### Step 2: 16S reference set
Exactly **one complete genome per species**, chosen in this order:
1. NCBI reference genome;
2. otherwise the type strain;
3. otherwise any complete RefSeq genome (lowest accession).

All 16S copies come from NCBI's GFF3 annotation and are cut out with
`samtools faidx`. barrnap counts the copies independently as a check.

Check before step 3:
- `data/16S/problems.txt` is empty.
- `copies_per_species.tsv` looks plausible (compare with
  [rrnDB](https://rrndb.umms.med.umich.edu)).
- `genomes_used.tsv` lists the assembly and strain per species (for your
  methods).

### Step 3: in silico PCR, coverage and resolution
`obipcr` runs every pair against all 16S copies, once per mismatch setting.
- **mmN**: up to N mismatches per primer.
- **Degenerate bases** match every base they encode.
- **Indels** in the primer sites are not modelled.
- **Protected 3′ end**: no mismatch in the last N bases of each primer.
- **One amplicon per 16S copy**: the one with the fewest mismatches, then the
  shortest.
- **Resolution** is computed on the amplicon *without* primers, by exact
  sequence identity, which is how DADA2 sees ASVs. A species is *uniquely
  resolved* only if none of its copies shares an amplicon with another species.

### Step 4: freshwater reference set
SILVA records are classified by their habitat text (`isolation_source`,
`habitat_slv`). The categories are tested in this order and the first match
wins:

| Category | Meaning | Used in step 5 |
|---|---|---|
| exclude | saline/soda lakes (incl. Magadi, Natron, Bogoria, …), marine, hot springs, sediment/soil, oil/landfill/mines, digesters, host-associated | never |
| sewage | sewage, wastewater, sludge, effluent | only with `--sewage` |
| drinking | drinking/tap water, groundwater, wells, boreholes, rainwater, water treatment | always |
| surface | lakes, rivers, streams, ponds, reservoirs, wetlands, irrigation water | always |

Records without habitat text, and records labelled only "water" (which may be
seawater), are not used. The host mitogenomes from
`input/host_mitogenomes.tsv` are added.

Check: `data/offtarget/habitat_terms.tsv` lists every habitat text and the
category it was given.

### Step 5: off-target and decoy check
Same in silico PCR and settings as step 3, run on the targets **and** the
freshwater reference set.

**Decoys** are freshwater sequences whose amplicon (without primers) is
identical to a target's amplicon. They are classified by their SILVA label:

| Class | Meaning |
|---|---|
| other genus | counted as a confusion |
| same genus, other species | counted as a confusion |
| unclear | no species label or no genus; listed, not counted |
| same species / other target | not a decoy |

The genus comparison uses both the NCBI genus and the genus SILVA assigns to
the target. For example, SILVA 144 places the *B. cereus* group in
"Aliineobacillus".

### Steps 6 and 7: Excel reports
- **Step 6** writes every result table as one sheet: header frozen, filters on,
  matrices coloured. `--no-decoy-hits` leaves out the two large sheets.
- **Step 7** writes the summary workbook:
  - **Summary**: one row per pair with the length check, coverage, resolution,
    off-target share, score and rank. Yellow cells (read length, length limit,
    score weights) are inputs; the formulas update when you change them.
  - **Charts**.
  - **Species map**: species × pair at mm2, against targets + freshwater.
  - **Notes**: definitions and assumptions.

Score (only pairs within the length limit):

> 0.5 × resolved(+freshwater)/targets + 0.3 × covered(mm0)/targets + 0.2 × (1 − off-target share / highest share)

The weights are a project choice, not a standard.

## Outputs

| File | Content |
|---|---|
| `results/1_specificity_check/primer_test_results_matrix.tsv` | **Best overview.** Species × pair × mm: `resolved` / `covered only` / `no amplicon`, plus count rows |
| `results/1_specificity_check/primer_test_results.tsv` | One row per pair: covered, uniquely resolved, collapsed groups, shared groups, species names per class, amplicon length |
| `results/1_specificity_check/primer_test_results_species.tsv` | One row per pair × mm × species: status, confused with, copies amplified, mismatches F/R |
| `results/1_specificity_check/primer_test_results_amplicons/` | Amplicons (FASTA) per pair and mm |
| `results/2_offtarget_check/offtarget.tsv` | One row per pair: bacteria/archaea coverage %, chloroplast, mitochondria, 18S, host, off-target share %, resolution with freshwater |
| `results/2_offtarget_check/offtarget_matrix.tsv` | Species × pair: resolved / resolved, check / covered only: targets, freshwater, or both / no amplicon |
| `results/2_offtarget_check/offtarget_species.tsv` | Per target: which freshwater organisms share its amplicon |
| `results/2_offtarget_check/offtarget_with_sewage*` | The same with the sewage/wastewater category |
| `results/summary.xlsx` | Ranking, charts, species map |
| `*/settings_used.txt` | The settings of the run |

Columns of the main tables:
- **Covered**: species with at least one amplified 16S copy.
- **Uniquely resolved**: covered, and the amplicon is not shared with another
  species.
- **Collapsed groups**: groups of species that cannot be told apart.
- **Shared**: the members of those groups.

Quick looks in the terminal:
```bash
cut -f3,4,5,6,7,14,15 results/1_specificity_check/primer_test_results.tsv | column -t -s$'\t'
awk -F'\t' '$5==2 && $7=="unresolved"' results/1_specificity_check/primer_test_results_species.tsv | cut -f1,2,6,8 | column -t -s$'\t'
```

## Results

Run of 2026-12-03, updated 2026-12-14 (806R_2 corrected). Settings: 5
protected 3′ bases; 0 and 2 mismatches.

**Inputs:**
- 89 names → 44 bacteria → 262 16S copies (1,457–1,566 bp). NCBI annotation
  and barrnap agree for every species.
- Names to fix (eukaryotes, not part of the 16S test): *Entamoeba nuttalii*,
  *Plasmophora halstedii*, *Leishmania sp.*, *Giardia intestinales*,
  *Schistosoma spp.*
- *Streptococcus bovis* = *S. equinus* at NCBI and is counted once.
- *S. enterica* serovar Typhi is kept as its own entry.
- SILVA 144 Ref: 9.2 M records → 76,366 surface and drinking water sequences
  (64,496 bacteria, 3,542 archaea, 1,346 chloroplast, 93 mitochondria, 6,889
  eukaryotic 18S), plus 66,063 sewage/wastewater sequences and 8 host
  mitogenomes.

### Chapter 1: specificity (44 targets)

| Pair | Length incl. primers, median (min–max) | Covered mm0 | Resolved mm0 | Covered mm2 | Resolved mm2 |
|---|---|---|---|---|---|
| 27F / 534R | 527 (468–546) | 28 | 24 | 44 | 35 |
| 341F / 805R | 465 (439–467) | 43 | 25 | 44 | 26 |
| 515F / 806R_3 | 292 (291–294) | 43 | 20 | 44 | 21 |
| 27F / 357R | 350 (316–369) | 29 | 25 | 44 | 33 |
| 338F / 806R | 469 (443–471) | 43 | 25 | 44 | 26 |
| 515F_2 / 806R_2 | 292 (291–294) | 43 | 20 | 44 | 21 |
| 799F / 1193R | 414 (407–420) | 33 | 22 | 44 | 32 |
| 926F / 1392R | 500 (496–505) | 39 | 32 | 44 | 37 |

### Chapter 2: off-target (mm2)

| Pair | Bacteria coverage % | Off-target share % | 18S | Host mito | Resolved: targets only | + freshwater | + freshwater & sewage |
|---|---|---|---|---|---|---|---|
| 27F / 534R | 97.1 | 1.4 | 4 | – | 35 | 35 | 33 |
| 341F / 805R | 96.6 | 0.9 | 2 | – | 26 | 23 | 20 |
| 515F / 806R_3 | 96.2 | 4.0 | 1,594 | – | 21 | 16 | 14 |
| 27F / 357R | 97.3 | 1.2 | 4 | – | 33 | 31 | 29 |
| 338F / 806R | 93.2 | 1.0 | 3 | – | 26 | 23 | 20 |
| 515F_2 / 806R_2 | 96.2 | 4.0 | 1,594 | – | 21 | 16 | 14 |
| 799F / 1193R | 82.5 | 0.3 | 2 | – | 32 | 22 | 19 |
| 926F / 1392R | 98.4 | 10.7 | 5,860 | 8 of 8 | 37 | 25 | 21 |

### Ranking (`results/summary.xlsx`, max 480 bp)

| Rank | Pair | Score | Note |
|---|---|---|---|
| 1 | 341F / 805R | 0.738 | high mm0 coverage (43), low off-target |
| 2 | 338F / 806R | 0.736 | same resolution as 341F/805R |
| 3 | 27F / 357R | 0.728 | best resolution against freshwater within the limit (31), but 27F covers only 29 targets at mm0 |
| 4 | 799F / 1193R | 0.669 | lowest off-target, but loses most resolution against freshwater |
| 5 | 515F / 806R_3, 515F_2 / 806R_2 | 0.600 | short V4 amplicon: lowest resolution, most 18S |
| – | 27F / 534R, 926F / 1392R | too long | 546 / 505 bp > 480 bp |

**Findings:**
- Protecting the last 5 bases changes no species count. Only one *Y. pestis*
  and one *E. hirae* copy lose their amplicon at mm2.
- 27F has a mismatch 9 bases from the 3′ end in 14 targets, so a degenerate 27F
  is worth testing.
- 926F/1392R amplifies all 8 host mitogenomes and a lot of 18S.

## Validation

- **obipcr against the v2.1 matcher**: 8 pairs × mm0/mm2 × 3′ protection
  0/5/8/9/12/25 × 262 copies = 25,152 comparisons, all identical.
- **Pilot comparison**: the 30 pilot species reproduce every covered/resolved
  number of v2.1.
- **Copy numbers**: NCBI annotation and barrnap agree for all 44 genomes.
- **SILVA files**: MD5 checksums are verified on download.
- **Excel workbooks**: every sheet of `all_results.xlsx` was compared with its
  source table. The formulas of `summary.xlsx` were checked against an
  independent Python calculation.
- **Run script**: `run_pipeline.sh 3` reproduces the tracked chapter 1 results
  byte for byte for every unchanged pair.

## Assumptions and limitations

- **In silico only.** Real PCR also depends on annealing temperature, primer
  concentration and template competition. Mismatch counts are a proxy for
  these.
- **No indels in primer sites.** For example, *E. hirae* copy 2 has a 1-base
  insertion in the 806R site, so that copy gives no amplicon here.
- **One genome per species.** Strain variation within a species is not
  represented. For the selected genomes, intragenomic copy variation is
  represented.
- **Habitat assignment uses free text.** The SILVA submitter text can be wrong
  or missing, so check `habitat_terms.tsv`. Species labels in SILVA can also be
  wrong; that is why same-genus decoys are reported separately.
- **Resolution means exact identity.** It shows what an ASV can separate in
  principle. Sequencing errors and the classifier and reference database you
  choose come on top.
- **The score weights are a choice.** Change them in `summary.xlsx` to test how
  sensitive the ranking is.

## Working in VS Code

1. **Open the project**: File → Open Folder… → the project folder.
2. **Open a terminal**: Terminal → New Terminal (Ctrl + `). Check with `pwd`
   that you are in the project folder, then run `conda activate primers`.
3. **Optional extensions**:
   - **Rainbow CSV** colours table columns.
   - **Python**: Cmd+Shift+P → "Python: Select Interpreter" → `primers`.
4. **Show tabs**: Settings → "render whitespace" → `all` shows tabs as →.
5. **Excel files**: right-click → Reveal in Finder, then open with Excel.

## Methods, references, changelog

- [`docs/methods.md`](docs/methods.md): methods text for reports and
  manuscripts, with references for the tools, SILVA and the primers.
- [`CHANGELOG.md`](CHANGELOG.md): version history.
- Next planned step: export the reference set for taxonomic assignment
  (DADA2 / QIIME 2).
