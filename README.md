# In silico primer-pair test for 16S rRNA (v3)

Finds the best 16S primer pair for screening freshwater (Kenya, Guatemala) for
bacterial pathogens. Two chapters:

1. **Specificity check:** do the primers amplify the target species (**coverage**),
   and can the targets be told apart by the amplicon (**resolution**)?
2. **Off-target check:** what else does each pair amplify in freshwater
   (chloroplasts, mitochondria, 18S, host DNA), and do freshwater bacteria give the
   same amplicon as a target (**decoys**)?

Version 3 replaces v2.1 (the long .txt notebook): scripts are real files in
`scripts/`, and the run starts from a plain list of species names.

## Folder structure

```
PrimerTest_VS/
├── README.md        this file
├── input/           YOUR files, the only ones you edit
│   ├── settings.txt           the questions to answer before a run (see below)
│   ├── species.tsv            one species name per line, header "species"
│   ├── primers_pairs.tsv      one row per primer pair (see below)
│   ├── habitat_keywords.tsv   what counts as freshwater in SILVA (chapter 2)
│   ├── host_mitogenomes.tsv   human/livestock mitogenomes (chapter 2)
│   └── species_of_interest.rtf   original list (not used by the pipeline)
├── scripts/         the pipeline (run, don't edit unless you know why)
├── data/            created by the pipeline: taxonomy, genomes, 16S, SILVA (don't edit)
├── results/
│   ├── 1_specificity_check/
│   └── 2_offtarget_check/
└── logs/            what each step printed
```

Fresh start: delete `data/` and `results/` (everything is downloaded again,
incl. 2.5 GB SILVA).

## Working in VS Code

1. **Open the project:** File → Open Folder… → `Desktop/PrimerTest_VS`.
2. **Terminal:** Terminal → New Terminal (Ctrl + `). It opens in the project folder.
   Check with `pwd`: all commands must be run from this folder.
3. **In every new terminal:** `conda activate primers` (prompt starts with `(primers)`).
4. Helpful: Settings → "render whitespace" → `all` (shows tabs as →); extension
   **Rainbow CSV** (colours table columns); extension **Python** → Cmd+Shift+P →
   "Python: Select Interpreter" → `primers`.
5. Click any `.tsv` file in the Explorer (left) to look at it. For Excel:
   right-click → Reveal in Finder → open with Excel; filter or colour by value.

## Software

All tools live in the conda environment `primers`:
NCBI Datasets (`datasets`, `dataformat`), samtools, barrnap (cross-check only),
entrez-direct (`efetch`), seqkit, OBITools4 4.5.3 (`obipcr`, in silico PCR),
Python 3 (standard library only).

```
conda install -n primers -c conda-forge -c bioconda --override-channels samtools
```
OBITools4 is not on bioconda; it is installed from its GitHub release (see
"Installing OBITools4" at the end).

## Before you start: settings (`input/settings.txt`)

Open `input/settings.txt` and answer the questions (number after the `=`).
Steps 3 and 5 both use these answers, so both chapters use the same rules:

| Question | Setting | Current answer |
|---|---|---|
| How many bases at the 3' end of each primer must match perfectly? (the polymerase starts there; a mismatch there usually blocks the PCR) | `protected_3prime_bases` | **5** |
| How many mismatches per primer should be allowed? (one block of result columns per value) | `mismatches` | **0 2** |
| Optional: how many bases at the 5' end must match perfectly? | `protected_5prime_bases` | 0 |

The settings of the last run are saved next to the results (`settings_used.txt`).
After changing an answer, run steps 3 and 5 again.

## Running the pipeline

Each step reads the output of the previous one. Run them in order:

| Chapter | Step | Command | Output |
|---|---|---|---|
| 1 Specificity | 1 Species names → TaxID + taxonomy | `python scripts/01_species_to_taxonomy.py \| tee logs/01_species_to_taxonomy.log` | `data/taxonomy/` |
| 1 Specificity | 2 One reference genome per bacterium → all 16S copies | `python scripts/02_get_16S.py \| tee logs/02_get_16S.log` | `data/16S/all_16S.fa` |
| 1 Specificity | 3 In silico PCR + coverage/resolution | `python scripts/03_insilico_pcr.py \| tee logs/03_insilico_pcr.log` | `results/1_specificity_check/` |
| 2 Off-target | 4 Freshwater reference from SILVA (download once, see below) | `python scripts/04_get_freshwater_reference.py \| tee logs/04_get_freshwater_reference.log` | `data/offtarget/` |
| 2 Off-target | 5 Off-target + decoy check | `python scripts/05_offtarget_check.py \| tee logs/05_offtarget_check.log` | `results/2_offtarget_check/` |
| 2 Off-target | 5 … with sewage/wastewater | `python scripts/05_offtarget_check.py --sewage \| tee logs/05_offtarget_check_with_sewage.log` | `results/2_offtarget_check/offtarget_with_sewage*` |

---------------------------------------------------------------------------

# Chapter 1: Specificity check

### Step 1: species names → taxonomy
Looks up every name at NCBI. Old names are resolved automatically
(e.g. *Clostridium difficile* → *Clostridioides difficile*). Misspelled names
are **not** guessed: they go to `data/taxonomy/names_to_check.tsv` with NCBI's
suggestions. Fix them in `input/species.tsv` and run step 1 again.
Bacteria → `species_bacteria.tsv` (used for the 16S test); all others →
`species_not_bacteria.tsv` (need an 18S/other-marker test, not part of this).

### Step 2: 16S reference set
Per species exactly ONE complete genome: NCBI reference genome → else type
strain → else any complete RefSeq genome (lowest accession). All 16S copies are
taken from NCBI's own genome annotation and cut out with `samtools faidx`.
barrnap counts the copies independently as a check.
**Check before step 3:**
- `data/16S/problems.txt` should be empty (no genome, no 16S, excluded copies,
  copy counts that differ between NCBI and barrnap)
- `data/16S/copies_per_species.tsv`: copies per species, compare with rrnDB
  (https://rrndb.umms.med.umich.edu)
- `data/16S/genomes_used.tsv`: assembly + strain per species (for your methods)

### Step 3: in silico PCR + coverage / resolution
`obipcr` (OBITools4) runs every primer pair against all 16S copies, separately
for each mismatch setting in `input/settings.txt`.
- **mmN** = up to N mismatches **per primer**. Degenerate letters (Y, M, N, …)
  count as a match for every base they allow. No insertions/deletions in the
  primer sites.
- **Protected 3' end:** no mismatch at all in the last N bases of each primer
  (N = `protected_3prime_bases`; forward and reverse primer as written 5'→3').
  Mismatches are only allowed further inside the primer.
- **One amplicon per 16S copy** (the one with the fewest mismatches).
- **Resolution** is computed on the amplicon **without primers** (exact sequence
  identity, as DADA2 ASVs see it). A species is *uniquely resolved* only if
  none of its copies shares an amplicon with another species.

Outputs in `results/1_specificity_check/`:
- `primer_test_results_matrix.tsv`: **the easiest overview.** One row per
  species, one column per pair × mm, cell = `resolved` (amplified and unique),
  `covered only` (amplified, but shares its amplicon with another species; the
  species table says with which one) or `no amplicon`. The last two rows count
  covered and resolved species per column.
- `primer_test_results.tsv`: one row per pair. Per mmN: Covered, Uniquely
  resolved, Collapsed groups, Shared (groups of inseparable species), and the
  names: No Amplicon / Covered / Uniquely resolved / Unresolved species. Amplicon
  length = median (min-max) **with** primers at the highest mm setting.
- `primer_test_results_species.tsv`: one row per pair × mm × species:
  Status (resolved / unresolved / no_amplicon), Confused with, Copies amplified
  (5/7 = 5 of 7 copies), Mismatches F/R (best copy).
- `primer_test_results_amplicons/`: the amplicons (FASTA), per pair and mm.
- `settings_used.txt`: the settings of this run.

### Looking at the results in the terminal
```
# overview (columns: names, length, covered/resolved mm0, covered/resolved mm2)
cut -f3,4,5,6,7,14,15 results/1_specificity_check/primer_test_results.tsv | column -t -s$'\t'
# unresolved species at mm2 and their partners (species table columns:
# 1 name F, 2 name rev, 5 mismatches, 6 species, 7 status, 8 confused with)
awk -F'\t' '$5==2 && $7=="unresolved"' results/1_specificity_check/primer_test_results_species.tsv | cut -f1,2,6,8 | column -t -s$'\t'
```

### Validation (2026-12-03)
- obipcr was compared with the v2.1 matcher (own IUPAC matcher) copy by copy: 8
  pairs × mm0/mm2 × strict3 0/5/8/9/12/25 × 262 copies = 25,152 comparisons,
  identical amplicon sequences in all of them.
- The 30 pilot species reproduce every covered/resolved number and the whole
  strictness scan of v2.1 (section 6). Small differences in amplicon length
  ranges and copy totals come from the genome choice (E. coli now 1 genome,
  not 2).
- Known case: *Enterococcus hirae* copy 2 has a 1-base insertion (ACCCC) in the
  806R site, so no amplicon from that copy (indels are not modelled).

---------------------------------------------------------------------------

# Chapter 2: Off-target check

### Download SILVA (once, ~2.5 GB)
SILVA SSU **Ref** (not NR99: NR99 keeps the habitat of only one sequence per
99 % cluster) + its metadata table. Release 144:
```
mkdir -p data/silva && cd data/silva
B=https://ftp.arb-silva.de/release_144/Exports
curl -C - -O $B/SILVA_144_SSURef_tax_silva_trunc.fasta.gz
curl -C - -O $B/full_metadata/SILVA_144_SSURef.full_metadata.gz
curl -O $B/SILVA_144_SSURef_tax_silva_trunc.fasta.gz.md5
curl -O $B/full_metadata/SILVA_144_SSURef.full_metadata.gz.md5
md5 -r *.gz; cat *.md5          # the checksums must be identical
cd ../..
```

### Step 4: freshwater reference set
SILVA records are classified by their habitat text (`isolation_source`, free
text from the submitter) with the keywords in `input/habitat_keywords.tsv`, in
this order (first match wins):

| Category | Meaning | Used in step 5 |
|---|---|---|
| exclude | saline/soda lakes (incl. named ones: Magadi, Natron, Bogoria, …), marine, hot springs, sediment/soil, oil/landfill/mines, digesters, host-associated (gut, skin, …) | never |
| sewage | sewage, wastewater, sludge, effluent | only with `--sewage` |
| drinking | drinking water, tap water, groundwater, wells, boreholes, rainwater, water supply/treatment | always |
| surface | lakes, rivers, streams, ponds, reservoirs, wetlands, irrigation water | always |

Records without a matching text (incl. ~30 % without any habitat text, and plain
"water", which may be seawater) are not used. Plus the host mitogenomes in
`input/host_mitogenomes.tsv` (human, cattle, goat, sheep, pig, chicken, dog,
Nile tilapia; add rows as needed).
**Check:** `data/offtarget/habitat_terms.tsv` lists every habitat text and what
it became. If something is wrong, edit `input/habitat_keywords.tsv` (one regular
expression per line) and run step 4 again (~1 min).

### Step 5: off-target + decoy check
Same in silico PCR and settings as chapter 1 (`input/settings.txt`), run on the
targets AND the freshwater reference. Outputs in
`results/2_offtarget_check/` (`offtarget*`; `offtarget_with_sewage*` with `--sewage`):

- `offtarget.tsv`, one row per pair:
  - **Bacteria / Archaea coverage %** = amplified / evaluable. *Evaluable* = the
    SILVA sequence contains the primer region at all (amplicon of plausible
    length with up to 5 mismatches). Needed because many SILVA sequences are not
    full length (most start after the 27F site).
  - **Chloroplast, Mitochondria, Eukaryote 18S** (counts), **Host mitochondria** (names)
  - **Off-target share %** = (chloroplast + mitochondria + 18S + host) / all amplified
  - **Resolved among targets** (= chapter 1) vs **Resolved among targets +
    freshwater**, and the targets **Confused with freshwater**
- `offtarget_matrix.tsv`: target species × pair, cell = `resolved`,
  `resolved, check` (only unclear matches, see below), `covered only: targets`,
  `covered only: freshwater`, `covered only: targets + freshwater`, `no amplicon`.
- `offtarget_species.tsv`: per pair × mm × target: which freshwater organisms
  share its amplicon, with counts.
- `offtarget_decoy_hits.tsv`: every freshwater sequence that shares a target's
  amplicon, with SILVA ID, taxonomy, habitat text and country (to check single cases).

**Decoys** = freshwater sequences with EXACTLY the same amplicon (without
primers) as a target. Classified by the SILVA label:
- *other genus*: confusion (a different organism looks like the target)
- *same genus, other species*: confusion (but SILVA species labels can be wrong)
- *unclear*: same genus without species name ("*Vibrio* sp.", "uncultured") or no
  genus: listed, not counted
- *same species* / *other target*: not a decoy (the target itself, or a
  confusion already shown in chapter 1)
- The genus comparison uses the NCBI genus AND the genus SILVA gives the target
  species (SILVA 144 e.g. puts the *B. cereus* group into "Aliineobacillus").

---------------------------------------------------------------------------

## Primer table (`input/primers_pairs.tsv`)

Tab-separated, header required, one row per pair, sequences 5'→3', the reverse
primer exactly as published, IUPAC codes allowed:

```
Primer F	Primer rev	Primer name F	Primer name rev
```
Exactly ONE tab between columns. Every pair needs a unique name pair.
Check: `cat -et input/primers_pairs.tsv` (tab = `^I`, line end = `$`).

## Status / log

- **2026-12-03** Chapter 1, steps 1–2 on the 89-name list:
  - 44 bacteria; 262 16S copies (1,457–1,566 bp); NCBI annotation and barrnap
    agree for every species.
  - Names to fix (eukaryotes, not part of the 16S test): *Entamoeba nuttalii*,
    *Plasmophora halstedii*, *Leishmania sp.*, *Giardia intestinales*,
    *Schistosoma spp.*
  - *Streptococcus bovis* = *S. equinus* at NCBI (counted once).
  - *S. enterica* serovar Typhi is kept as its own entry (below species level).
- **2026-12-03** Chapter 1, step 3, 44 bacteria × 8 pairs, 5 protected 3' bases
  (protecting 5 bases changes no species count; only one *Y. pestis* and one
  *E. hirae* 16S copy lose their amplicon at mm2):

  | Pair | Length | Covered mm0 | Resolved mm0 | Covered mm2 | Resolved mm2 |
  |---|---|---|---|---|---|
  | 27F / 534R | 527 (468-546) | 28 | 24 | 44 | 35 |
  | 341F / 805R | 465 (439-467) | 43 | 25 | 44 | 26 |
  | 515F / 806R_3 | 292 (291-294) | 43 | 20 | 44 | 21 |
  | 27F / 357R | 350 (316-369) | 29 | 25 | 44 | 33 |
  | 338F / 806R | 469 (443-471) | 43 | 25 | 44 | 26 |
  | 515F_2 / 806R_2 | 292 (291-294) | 0 | 0 | 44 | 21 |
  | 799F / 1193R | 414 (407-420) | 33 | 22 | 44 | 32 |
  | 926F / 1392R | 500 (496-505) | 39 | 32 | 44 | 37 |

- **2026-12-03** Chapter 2, SILVA 144 Ref: 9.2 M records → 76,366 surface +
  drinking water sequences (64,496 bacteria, 3,542 archaea, 1,346 chloroplast,
  93 mitochondria, 6,889 eukaryote 18S) + 66,063 sewage/wastewater + 8 host
  mitogenomes. Results at mm2, 5 protected 3' bases:

  | Pair | Bacteria coverage % | Off-target share % | 18S | Host mito | Resolved: targets only | + freshwater | + freshwater & sewage |
  |---|---|---|---|---|---|---|---|
  | Pair | Bacteria coverage % | Off-target share % | 18S | Host mito | Resolved: targets only | + freshwater | + freshwater & sewage |
  |---|---|---|---|---|---|---|---|
  | 27F / 534R | 97.1 | 1.4 | 4 | – | 35 | 35 | 33 |
  | 341F / 805R | 96.6 | 0.9 | 2 | – | 26 | 23 | 20 |
  | 515F / 806R_3 | 96.2 | 4.0 | 1,594 | – | 21 | 16 | 14 |
  | 27F / 357R | 97.3 | 1.2 | 4 | – | 33 | 31 | 29 |
  | 338F / 806R | 93.2 | 1.0 | 3 | – | 26 | 23 | 20 |
  | 515F_2 / 806R_2 | 96.3 | 1.6 | 367 | – | 21 | 16 | 14 |
  | 799F / 1193R | 82.5 | 0.3 | 2 | – | 32 | 22 | 19 |
  | 926F / 1392R | 98.4 | 10.7 | 5,860 | 8 of 8 | 37 | 25 | 21 |

  Validation notes: obipcr's `--json-output` mixes formats with large inputs, so
  the scripts read its FASTA output (chapter 1 results unchanged, byte for byte).
  The earlier 3' scan (N = 5, 8, 9, 12, all) showed: 27F/534R and 27F/357R lose 14
  targets when the last 9 bases are protected (mismatch 9 bases from the 3' end);
  a degenerate 27F is worth testing.
  Minus-strand hits (spurious at high mismatch numbers) are ignored.

## Next steps (planned)
- Export of the reference set for taxonomic assignment (DADA2 / QIIME 2).

## Installing OBITools4

Use the terminal (not the browser) for the download, inside VS Code:
```
conda activate primers
cd ~/Downloads
curl -L -o obitools4.tar.gz https://github.com/metabarcoding/obitools4/releases/download/Release_4.5.3/obitools4_4.5.3_darwin_arm64.tar.gz
mkdir -p obitools4 && tar -xzf obitools4.tar.gz -C obitools4
cp obitools4/obi* "$CONDA_PREFIX/bin/"
obipcr --version
cd ~/Desktop/PrimerTest_VS
```
