#!/usr/bin/env python3
"""SPECIFICITY CHECK, STEP 2: one reference genome per bacterium -> all of its 16S rRNA copies.

Input   data/taxonomy/species_bacteria.tsv   (from step 1: taxid<TAB>species)
Output  data/16S/all_16S.fa            all 16S copies of all species (sense strand)
        data/16S/per_species/<Species>.16S.fa
        data/16S/genomes_used.tsv      which genome was used per species (methods!)
        data/16S/copies_per_species.tsv
        data/16S/problems.txt          species without genome / without 16S, excluded copies
        data/genomes/<accession>/      genome FASTA + NCBI annotation (GFF3)

Genome choice per species (exactly ONE genome, first rule that gives a hit):
  1. NCBI "reference genome", complete, RefSeq
  2. complete RefSeq genome from TYPE material
  3. any complete RefSeq genome
  several hits -> lowest accession (deterministic; for E. coli: K-12 MG1655)

16S copies come from NCBI's own genome annotation (GFF3 feature "rRNA" with
product "16S ribosomal RNA"). Excluded and REPORTED, never dropped silently:
copies flagged partial or pseudo, and copies outside MIN_LEN..MAX_LEN.
The copies are cut out with samtools faidx (-i = reverse complement for copies
on the minus strand), so every sequence is in sense orientation.
Cross-check: barrnap counts the 16S genes independently; a different count is
listed in problems.txt (COUNT DIFFERS).

FASTA headers:  >Species_name|taxid|copyN assembly contig:start-end(strand)

Resumable: genomes already in data/genomes/ are not downloaded again.
To rebuild from scratch: delete data/16S (and data/genomes for new downloads).
"""
import argparse, glob, os, re, shutil, subprocess, sys

MIN_LEN, MAX_LEN = 1300, 1700          # CHANGE only for unusual taxa


def run(cmd):
    return subprocess.run(cmd, capture_output=True, text=True)


def choose_genome(taxid):
    """Return (accession, organism, strain, rule) or None."""
    rules = [("reference", ["--reference"]), ("type material", ["--from-type"]), ("any complete", [])]
    for rule, extra in rules:
        s = run(["datasets", "summary", "genome", "taxon", taxid, "--assembly-level", "complete",
                 "--assembly-source", "RefSeq", "--as-json-lines"] + extra)
        if s.returncode != 0 or not s.stdout.strip():
            continue
        t = subprocess.run(["dataformat", "tsv", "genome", "--fields",
                            "accession,organism-name,organism-infraspecific-strain"],
                           input=s.stdout, capture_output=True, text=True)
        rows = sorted(l.split("\t") for l in t.stdout.splitlines()[1:] if l.strip())
        if rows:
            acc, org, strain = (rows[0] + ["", ""])[:3]
            return acc, org, strain, rule
    return None


def download(acc, gdir):
    """Download genome + GFF3 into data/genomes/<acc>/; return (fna, gff) paths."""
    dest = os.path.join(gdir, acc)
    fna, gff = os.path.join(dest, "genome.fna"), os.path.join(dest, "genomic.gff")
    if os.path.exists(fna) and os.path.exists(gff):
        return fna, gff
    os.makedirs(dest, exist_ok=True)
    z = os.path.join(dest, "download.zip")
    d = run(["datasets", "download", "genome", "accession", acc, "--include", "genome,gff3", "--filename", z])
    if d.returncode != 0:
        raise RuntimeError(d.stderr.strip())
    run(["unzip", "-qo", z, "-d", os.path.join(dest, "unzipped")])
    files = glob.glob(os.path.join(dest, "unzipped", "ncbi_dataset", "data", acc, "*"))
    fnas = [f for f in files if f.endswith(".fna")]
    gffs = [f for f in files if f.endswith(".gff")]
    if not fnas or not gffs:
        raise RuntimeError("genome FASTA or GFF3 missing in the download")
    shutil.move(fnas[0], fna)
    shutil.move(gffs[0], gff)
    shutil.rmtree(os.path.join(dest, "unzipped"))
    os.remove(z)
    return fna, gff


def find_16S(gff):
    """16S rRNA features from the NCBI GFF3: (kept, excluded)."""
    kept, excluded = [], []
    for line in open(gff):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        # product names differ between old and new annotations ("16S ribosomal RNA",
        # "16S Ribosomal RNA", "Small Subunit Ribosomal RNA; ssuRNA; 16S ribosomal RNA")
        product = next((x[8:] for x in f[8].split(";") if x.startswith("product=")), "") if len(f) >= 9 else ""
        if len(f) < 9 or f[2] != "rRNA" or not re.search(r"16S (ribosomal RNA|rRNA)", product, re.I):
            continue
        contig, s, e, strand, attrs = f[0], int(f[3]), int(f[4]), f[6], f[8].lower()
        length = e - s + 1
        if "partial=true" in attrs or "pseudo=true" in attrs:
            excluded.append((contig, s, e, strand, length, "flagged partial/pseudo by NCBI"))
        elif not MIN_LEN <= length <= MAX_LEN:
            excluded.append((contig, s, e, strand, length, f"length outside {MIN_LEN}-{MAX_LEN}"))
        else:
            kept.append((contig, s, e, strand))
    return sorted(kept), excluded


def barrnap_count(fna):
    """Independent check: number of full-length 16S found by barrnap (cached)."""
    out = os.path.join(os.path.dirname(fna), "barrnap.gff")
    if not os.path.exists(out):
        p = run(["barrnap", "--kingdom", "bac", "--quiet", fna])
        if p.returncode != 0:
            return "NA"
        open(out, "w").write(p.stdout)
    return sum(1 for l in open(out) if "Name=16S_rRNA" in l and "partial" not in l.lower())


def faidx(fna, regions, revcomp):
    """Cut regions with samtools faidx; returns sequences in the same order."""
    if not regions:
        return []
    cmd = ["samtools", "faidx", fna] + (["-i"] if revcomp else []) + [f"{c}:{s}-{e}" for c, s, e in regions]
    p = run(cmd)
    if p.returncode != 0:
        raise RuntimeError(p.stderr.strip())
    seqs, buf = [], None
    for line in p.stdout.splitlines():
        if line.startswith(">"):
            if buf is not None:
                seqs.append("".join(buf).upper())
            buf = []
        else:
            buf.append(line.strip())
    if buf is not None:
        seqs.append("".join(buf).upper())
    return seqs


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species", default="data/taxonomy/species_bacteria.tsv")
    ap.add_argument("--genomes", default="data/genomes")
    ap.add_argument("--outdir", default="data/16S")
    a = ap.parse_args()
    for tool in ("datasets", "dataformat", "samtools", "barrnap"):
        if not shutil.which(tool):
            sys.exit(f"'{tool}' not found: run 'conda activate primers' first")
    os.makedirs(os.path.join(a.outdir, "per_species"), exist_ok=True)

    species = []
    for i, line in enumerate(open(a.species)):
        c = line.rstrip("\n").split("\t")
        if i == 0 or len(c) < 2:
            continue
        species.append((c[0].strip(), c[1].strip()))
    print(f"{len(species)} species from {a.species}")

    used, counts, problems = [], [], []
    for taxid, name in species:
        tag = name.replace(" ", "_")
        print(f"== {name} ({taxid})")
        g = choose_genome(taxid)
        if g is None:
            print("   NO COMPLETE GENOME")
            problems.append(f"NO GENOME\t{name}\t{taxid}")
            counts.append((taxid, name, "-", 0, "NA"))
            continue
        acc, org, strain, rule = g
        print(f"   {acc} {org} [{rule}]")
        try:
            fna, gff = download(acc, a.genomes)
        except RuntimeError as err:
            print(f"   DOWNLOAD FAILED: {err}")
            problems.append(f"DOWNLOAD FAILED\t{name}\t{acc}\t{err}")
            counts.append((taxid, name, acc, 0, "NA"))
            continue
        kept, excluded = find_16S(gff)
        plus = [(c, s, e) for c, s, e, st in kept if st == "+"]
        minus = [(c, s, e) for c, s, e, st in kept if st == "-"]
        seqs = dict(zip(plus, faidx(fna, plus, False)))
        seqs.update(zip(minus, faidx(fna, minus, True)))
        with open(os.path.join(a.outdir, "per_species", f"{tag}.16S.fa"), "w") as fh:
            for n, (c, s, e, st) in enumerate(kept, 1):
                fh.write(f">{tag}|{taxid}|copy{n} {acc} {c}:{s}-{e}({st})\n{seqs[(c, s, e)]}\n")
        n_barrnap = barrnap_count(fna)
        print(f"   {len(kept)} 16S copies, {len(excluded)} excluded (barrnap finds {n_barrnap})")
        if n_barrnap != len(kept) + len(excluded):
            problems.append(f"COUNT DIFFERS\t{name}\t{acc}\tNCBI annotation {len(kept) + len(excluded)}, barrnap {n_barrnap}")
        for c, s, e, st, length, why in excluded:
            print(f"   EXCLUDED {c}:{s}-{e}({st}) {length} bp: {why}")
            problems.append(f"EXCLUDED COPY\t{name}\t{acc}\t{c}:{s}-{e}({st}) {length} bp: {why}")
        if not kept:
            problems.append(f"NO 16S\t{name}\t{acc}")
        used.append((taxid, name, acc, org, strain, rule))
        counts.append((taxid, name, acc, len(kept), n_barrnap))

    with open(os.path.join(a.outdir, "genomes_used.tsv"), "w") as fh:
        fh.write("taxid\tspecies\tassembly\torganism\tstrain\tchosen_as\n")
        for row in used:
            fh.write("\t".join(row) + "\n")
    with open(os.path.join(a.outdir, "copies_per_species.tsv"), "w") as fh:
        fh.write("taxid\tspecies\tassembly\tn_16S_copies\tn_16S_barrnap_check\n")
        for row in counts:
            fh.write("\t".join(map(str, row)) + "\n")
    with open(os.path.join(a.outdir, "problems.txt"), "w") as fh:
        fh.write("\n".join(problems) + ("\n" if problems else ""))
    with open(os.path.join(a.outdir, "all_16S.fa"), "w") as out:
        for taxid, name in species:
            f = os.path.join(a.outdir, "per_species", f"{name.replace(' ', '_')}.16S.fa")
            if os.path.exists(f):
                out.write(open(f).read())

    total = sum(c[3] for c in counts)
    print(f"\n{total} 16S copies from {len(used)} genomes -> {a.outdir}/all_16S.fa")
    print(f"copies per species: {a.outdir}/copies_per_species.tsv")
    print(f"problems: {len(problems)} (see {a.outdir}/problems.txt)" if problems else "problems: none")


if __name__ == "__main__":
    main()
