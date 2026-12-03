#!/usr/bin/env python3
"""OFF-TARGET CHECK, STEP 4: freshwater reference set from SILVA + host mitogenomes.

Input   data/silva/SILVA_144_SSURef_tax_silva_trunc.fasta.gz     SILVA SSU Ref (not NR99)
        data/silva/SILVA_144_SSURef.full_metadata.gz              its metadata
        input/habitat_keywords.tsv     which isolation sources count as what (EDITABLE)
        input/host_mitogenomes.tsv     human/livestock mitogenomes (EDITABLE)
Output  data/offtarget/freshwater_ref.fa    sequences (DNA, header = ID only)
        data/offtarget/freshwater_ref.tsv   per ID: category, group, taxonomy, isolation
                                            source, country, environmental sample
        data/offtarget/habitat_terms.tsv    every isolation source text and what it became
                                            (CHECK THIS: kept / excluded / not matched)
        data/offtarget/summary.tsv          sequences per category x group

Habitat = SILVA metadata "isolation_source" (+ "habitat_slv"), free text written
by the submitter. Each text is tested against input/habitat_keywords.tsv in this
order: exclude -> sewage -> drinking -> surface; the first match wins.
  exclude   saline/marine/soda lakes, hot springs, sediment/soil, host-associated
  sewage    sewage / wastewater / sludge / effluent (switch on/off in step 5)
  drinking  drinking water, groundwater, wells, boreholes, water supply
  surface   lakes, rivers, streams, ponds, reservoirs, wetlands, irrigation water
Records with no matching text (incl. ~30 % without any isolation source) are not used.

Group (from the SILVA taxonomy): bacteria, archaea, chloroplast, mitochondria,
eukaryote 18S; plus "host mitochondria" for the mitogenomes.
"""
import argparse, collections, os, re, subprocess, sys

ORDER = ["exclude", "sewage", "drinking", "surface"]


def gz_lines(path):
    p = subprocess.Popen(["gzip", "-dc", path], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    yield from p.stdout
    if p.wait() != 0:
        sys.exit(f"could not read {path} (incomplete download?)")


def group_of(tax):
    if "Chloroplast" in tax:
        return "chloroplast"
    if "Mitochondria" in tax:
        return "mitochondria"
    return {"Bacteria": "bacteria", "Archaea": "archaea", "Eukaryota": "eukaryote 18S"}.get(tax.split(";")[0], "other")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", default="data/silva/SILVA_144_SSURef_tax_silva_trunc.fasta.gz")
    ap.add_argument("--metadata", default="data/silva/SILVA_144_SSURef.full_metadata.gz")
    ap.add_argument("--keywords", default="input/habitat_keywords.tsv")
    ap.add_argument("--hosts", default="input/host_mitogenomes.tsv")
    ap.add_argument("--outdir", default="data/offtarget")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    # habitat keywords
    pats = collections.defaultdict(list)
    for i, line in enumerate(open(a.keywords)):
        c = line.rstrip("\n").split("\t")
        if i == 0 or len(c) < 2 or not c[1].strip():
            continue
        if c[0] not in ORDER:
            sys.exit(f"{a.keywords} line {i + 1}: unknown category '{c[0]}' (use {', '.join(ORDER)})")
        pats[c[0]].append(re.compile(c[1], re.I))

    def classify(text):
        for cat in ORDER:
            for p in pats[cat]:
                m = p.search(text)
                if m:
                    return cat, m.group(0)
        return None, ""

    # 1. metadata -> category per SILVA ID (accession.start.stop)
    print("reading SILVA metadata ...")
    keep, terms = {}, collections.Counter()
    lines = gz_lines(a.metadata)
    head = next(lines).rstrip("\n").split("\t")
    ix = {h: i for i, h in enumerate(head)}
    n = 0
    for line in lines:
        f = line.rstrip("\n").split("\t")
        if len(f) < len(head):
            continue
        n += 1
        text = " ".join(x for x in (f[ix["isolation_source"]], f[ix["habitat_slv"]]) if x).strip()
        if not text:
            continue
        cat, hit = classify(text)
        terms[(text[:200], cat or "not matched", hit)] += 1
        if cat and cat != "exclude":
            sid = f"{f[ix['acc']]}.{f[ix['start']]}.{f[ix['stop']]}"
            keep[sid] = (cat, text, f[ix["country"]], f[ix["env_sample"]])
    print(f"   {n:,} metadata rows, {len(keep):,} freshwater records "
          f"({', '.join(f'{c}: {sum(v[0] == c for v in keep.values()):,}' for c in ORDER[1:])})")

    # 2. sequences
    print("reading SILVA sequences ...")
    fa = open(f"{a.outdir}/freshwater_ref.fa", "w")
    tsv = open(f"{a.outdir}/freshwater_ref.tsv", "w")
    tsv.write("id\tcategory\tgroup\ttaxonomy\tisolation_source\tcountry\tenv_sample\n")
    summary = collections.Counter()
    sid, take, found = None, False, 0
    for line in gz_lines(a.fasta):
        if line.startswith(">"):
            sid, _, tax = line[1:].rstrip("\n").partition(" ")
            take = sid in keep
            if take:
                found += 1
                cat, text, country, env = keep[sid]
                grp = group_of(tax)
                summary[(cat, grp)] += 1
                fa.write(f">{sid}\n")
                tsv.write("\t".join([sid, cat, grp, tax, text, country, env]) + "\n")
        elif take:
            fa.write(line.strip().upper().replace("U", "T") + "\n")
    print(f"   {found:,} freshwater sequences written")

    # 3. host mitogenomes (NCBI)
    hosts = [l.rstrip("\n").split("\t") for i, l in enumerate(open(a.hosts)) if i > 0 and l.strip()]
    if hosts:
        print(f"downloading {len(hosts)} host mitogenomes ...")
        p = subprocess.run(["efetch", "-db", "nuccore", "-id", ",".join(h[0] for h in hosts), "-format", "fasta"],
                           capture_output=True, text=True)
        if p.returncode != 0 or not p.stdout.startswith(">"):
            sys.exit("efetch failed (run 'conda activate primers'; internet?):\n" + p.stderr)
        name = dict((h[0].split(".")[0], h[1]) for h in hosts)
        for line in p.stdout.splitlines():
            if line.startswith(">"):
                acc = line[1:].split()[0]
                fa.write(f">{acc}\n")
                tsv.write("\t".join([acc, "host", "host mitochondria",
                                     f"Eukaryota;host mitochondrion;{name.get(acc.split('.')[0], acc)}",
                                     "host mitogenome (NCBI)", "", ""]) + "\n")
                summary[("host", "host mitochondria")] += 1
            elif line.strip():
                fa.write(line.strip().upper() + "\n")
    fa.close()
    tsv.close()

    with open(f"{a.outdir}/habitat_terms.tsv", "w") as fh:
        fh.write("isolation_source\tcategory\tmatched_keyword\tn_records\n")
        for (text, cat, hit), k in sorted(terms.items(), key=lambda x: (x[0][1], -x[1])):
            fh.write(f"{text}\t{cat}\t{hit}\t{k}\n")
    groups = ["bacteria", "archaea", "chloroplast", "mitochondria", "eukaryote 18S", "host mitochondria", "other"]
    with open(f"{a.outdir}/summary.tsv", "w") as fh:
        fh.write("category\t" + "\t".join(groups) + "\ttotal\n")
        for cat in ["surface", "drinking", "sewage", "host"]:
            row = [summary[(cat, g)] for g in groups]
            fh.write(cat + "\t" + "\t".join(map(str, row)) + f"\t{sum(row)}\n")
    print(open(f"{a.outdir}/summary.tsv").read())
    print(f"check the habitat assignment: {a.outdir}/habitat_terms.tsv")


if __name__ == "__main__":
    main()
