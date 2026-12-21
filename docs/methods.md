# Methods: in silico evaluation of 16S rRNA primer pairs

Draft text for a methods section. Numbers refer to the run documented in the
README (2026-12). Update them if inputs or settings change.

## Target species and 16S reference set

A list of 89 waterborne pathogens and indicator organisms (`input/species.tsv`)
was resolved against the NCBI Taxonomy database with the NCBI Datasets command
line tools (v18.41.1). Synonyms were mapped to the current names; names that
could not be matched unambiguously were flagged for manual curation. 44
bacterial species (including *Salmonella enterica* serovar Typhi as a separate
entry) went into the 16S rRNA analysis.

For each bacterial species, exactly one complete genome was selected. The
priority order was: NCBI RefSeq reference genome, then type-material genome,
then any complete RefSeq genome (lowest accession). All 16S rRNA gene copies
annotated in the NCBI GFF3 annotation of that genome were extracted with
samtools faidx (v1.24); copies on the minus strand were reverse-complemented.
Copy numbers were cross-checked against an independent prediction with barrnap
(v1.10.6). The two methods agreed for all genomes, giving a reference set of
262 16S rRNA sequences (1,457–1,566 bp). Using one genome per species avoids
weighting species by the number of genomes deposited in public databases, while
keeping the intragenomic copy variation that affects amplicon sequence variants
(ASVs).

## In silico PCR

Eight primer pairs (`input/primers_pairs.tsv`) were tested with obipcr
(OBITools4 v4.5.3). IUPAC degenerate bases counted as a match for every
nucleotide they encode. Two settings were evaluated: up to 0 and up to 2
mismatches per primer. In both settings, no mismatch was allowed in the five
3′-terminal bases of either primer. Insertions and deletions in primer-binding
sites were not modelled. When a 16S copy gave several products, the product
with the fewest total mismatches was kept, and then the shortest. Products on
the minus strand were discarded.

**Coverage** was the number of target species with at least one amplified 16S
copy. **Resolution** was assessed on primer-trimmed amplicons by exact sequence
identity, which is the information available to an ASV-based workflow such as
DADA2. Species sharing at least one identical amplicon were linked, and
connected groups were formed (union-find). A species was *uniquely resolved*
only if none of its amplicons was identical to an amplicon of another species.

## Off-target and decoy analysis

To estimate amplification of non-target DNA in freshwater samples, a reference
set was built from SILVA SSU Ref release 144 (Quast et al. 2013). The Ref
dataset was used rather than NR99, because NR99 keeps habitat metadata for only
one representative per 99% cluster. Records were assigned to habitat categories
by matching the `isolation_source` and `habitat_slv` metadata against curated
regular expressions (`input/habitat_keywords.tsv`). The categories were tested
in a fixed order, and the first match decided:

1. Excluded: marine, saline and soda lakes (including named East African soda
   lakes), hot springs, sediment and soil, industrial sites, host-associated
   samples.
2. Sewage and wastewater.
3. Drinking water: tap water, groundwater, wells, boreholes, rainwater, treatment
   plants.
4. Surface freshwater: lakes, rivers, streams, ponds, reservoirs, wetlands.

This gave 76,366 surface and drinking water sequences and 66,063
sewage/wastewater sequences. Complete mitochondrial genomes of human and common
livestock (`input/host_mitogenomes.tsv`) were added to represent host DNA.

The in silico PCR settings were the same as for the targets. For each pair the
following were reported:
- **Bacterial and archaeal coverage**: amplified sequences divided by
  *evaluable* sequences. Evaluable sequences gave a product of plausible length
  with up to 5 mismatches; this corrects for partial SILVA sequences.
- **Off-target share**: chloroplast, mitochondrial, eukaryotic 18S and host
  sequences as a fraction of all amplified sequences.
- **Decoys**: freshwater sequences whose primer-trimmed amplicon was identical
  to that of a target species, classified by SILVA taxonomy:
  - other genus or same genus/other species: counted as a confusion;
  - unclear (no species label): listed but not counted.

  Resolution was then recomputed against targets plus freshwater, without and
  with the sewage category.

## Ranking

Pairs whose longest amplicon including primers exceeded 480 bp were excluded.
That length still leaves at least 20 bp of overlap for merging Illumina
2 × 250 bp paired-end reads. The remaining pairs were ranked by a weighted
score:

> 0.5 × (resolved among targets + freshwater) / targets
> + 0.3 × (covered with 0 mismatches) / targets
> + 0.2 × (1 − off-target share / highest off-target share)

The weights are a project-specific choice and can be changed in
`results/summary.xlsx`.

## Software

Python 3.13 (standard library; openpyxl 3.1.5 for the Excel reports), NCBI
Datasets CLI 18.41.1, samtools 1.24, barrnap 1.10.6, Entrez Direct 26.0,
OBITools4 4.5.3, SILVA SSU Ref 144. All code is in `scripts/`; the conda
environment is in `environment.yml`.

## References

- Apprill A, McNally S, Parsons R, Weber L (2015) Minor revision to V4 region SSU rRNA 806R gene primer greatly increases detection of SAR11 bacterioplankton. *Aquat Microb Ecol* 75:129–137.
- Caporaso JG, Lauber CL, Walters WA, et al. (2011) Global patterns of 16S rRNA diversity at a depth of millions of sequences per sample. *PNAS* 108:4516–4522.
- Callahan BJ, McMurdie PJ, Rosen MJ, et al. (2016) DADA2: high-resolution sample inference from Illumina amplicon data. *Nat Methods* 13:581–583.
- Danecek P, Bonfield JK, Liddle J, et al. (2021) Twelve years of SAMtools and BCFtools. *GigaScience* 10:giab008.
- Klindworth A, Pruesse E, Schweer T, et al. (2013) Evaluation of general 16S ribosomal RNA gene PCR primers for classical and next-generation sequencing-based diversity studies. *Nucleic Acids Res* 41:e1.
- O'Leary NA, Cox E, Holmes JB, et al. (2024) Exploring and retrieving sequence and metadata for species across the tree of life with NCBI Datasets. *Sci Data* 11:732.
- Parada AE, Needham DM, Fuhrman JA (2016) Every base matters: assessing small subunit rRNA primers for marine microbiomes with mock communities, time series and global field samples. *Environ Microbiol* 18:1403–1414.
- Quast C, Pruesse E, Yilmaz P, et al. (2013) The SILVA ribosomal RNA gene database project: improved data processing and web-based tools. *Nucleic Acids Res* 41:D590–D596.
- Seemann T. barrnap: BAsic Rapid Ribosomal RNA Predictor. https://github.com/tseemann/barrnap
- OBITools4. https://github.com/metabarcoding/obitools4
