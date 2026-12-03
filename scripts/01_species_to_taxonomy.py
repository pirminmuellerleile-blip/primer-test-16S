#!/usr/bin/env python3
"""SPECIFICITY CHECK, STEP 1: species names -> NCBI TaxID + full taxonomy.

Input   input/species.tsv   one species name per line, header "species"
                            (extra columns are ignored)
Output  data/taxonomy/species_taxonomy.tsv    every input name + result + lineage
        data/taxonomy/species_bacteria.tsv    taxid<TAB>species  (used by step 2)
        data/taxonomy/species_not_bacteria.tsv taxid<TAB>species  (eukaryotes etc.,
                                              not used by the 16S test)
        data/taxonomy/names_to_check.tsv      names that need your attention

Each name is looked up with NCBI Datasets ("datasets summary taxonomy taxon").
NCBI resolves synonyms (e.g. Clostridium difficile -> Clostridioides difficile).
Misspelled names are NOT corrected automatically: they are listed in
names_to_check.tsv with NCBI's suggestions. Fix them in input/species.tsv and
run this step again.

Status column
  OK              exact species name
  RENAMED         synonym / old name; NCBI's current name is used
  BELOW_SPECIES   subspecies, serovar, strain ...: kept, but it sits inside a
                  species (its 16S will likely equal that species' 16S)
  ABOVE_SPECIES   genus or higher (e.g. "Schistosoma"): NOT used
  DUPLICATE       same TaxID as an earlier line (e.g. two synonyms): NOT used
  NOT_FOUND       no exact match; see suggestions: NOT used
"""
import argparse, json, os, re, subprocess, sys, time

RANKS = ["domain", "kingdom", "phylum", "class", "order", "family", "genus", "species"]


def lookup(name):
    """Return (taxonomy dict, None) or (None, error text)."""
    p = subprocess.run(["datasets", "summary", "taxonomy", "taxon", name, "--as-json-lines"],
                       capture_output=True, text=True)
    if p.returncode == 0 and p.stdout.strip():
        return json.loads(p.stdout.splitlines()[0])["taxonomy"], None
    return None, p.stderr


def suggestions(err):
    """NCBI's suggestions from the error text, e.g. 'Plasmopara halstedii (species, taxid: 4781, ...)'."""
    out = []
    for m in re.finditer(r"^(.+?) \(([\w_ -]+), taxid: (\d+)", err, re.M):
        out.append(f"{m.group(1)} [{m.group(2)}, {m.group(3)}]")
    return "; ".join(out[:4]) or err.strip().splitlines()[0] if err.strip() else "no answer from NCBI"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species", default="input/species.tsv")
    ap.add_argument("--outdir", default="data/taxonomy")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    names = []
    for i, line in enumerate(open(a.species, encoding="utf-8-sig")):
        name = line.rstrip("\r\n").split("\t")[0].strip()
        if not name or (i == 0 and name.lower() == "species"):
            continue
        names.append(name)
    print(f"{len(names)} names in {a.species}")

    cols = ["query", "status", "used", "taxid", "ncbi_name", "rank", "note"] + \
           [f"{r}{s}" for r in RANKS for s in ("", "_taxid")]
    rows, seen_taxid = [], {}
    for name in names:
        clean = re.sub(r"\s+(spp?\.?)$", "", name)          # "Schistosoma spp." -> "Schistosoma"
        tax, err = lookup(clean)
        time.sleep(0.35)                                     # NCBI: max ~3 requests/s without API key
        r = {c: "" for c in cols}
        r["query"] = name
        if tax is None:
            r.update(status="NOT_FOUND", used="no", note="NCBI suggests: " + suggestions(err))
        else:
            cls = tax.get("classification", {})
            for rk in RANKS:
                r[rk] = cls.get(rk, {}).get("name", "")
                r[f"{rk}_taxid"] = str(cls.get(rk, {}).get("id", ""))
            taxid = str(tax["tax_id"])
            ncbi_name = tax.get("current_scientific_name", {}).get("name", "")
            rank = tax.get("rank", "NO_RANK").lower()
            r.update(taxid=taxid, ncbi_name=ncbi_name, rank=rank)
            if taxid in seen_taxid:
                r.update(status="DUPLICATE", used="no", note=f"same TaxID as '{seen_taxid[taxid]}'")
            elif rank != "species" and r["species"] and r["species"] != ncbi_name:
                r.update(status="BELOW_SPECIES", used="yes",
                         note=f"{rank or 'no rank'} within {r['species']} (taxid {r['species_taxid']})")
            elif rank != "species":
                r.update(status="ABOVE_SPECIES", used="no", note=f"rank '{rank}': give a species name")
            elif ncbi_name != clean:
                r.update(status="RENAMED", used="yes", note=f"current NCBI name: {ncbi_name}")
            else:
                r.update(status="OK", used="yes")
            seen_taxid.setdefault(taxid, name)
        rows.append(r)
        print(f"  {r['status']:<14} {name}" + (f"  ->  {r['ncbi_name']} ({r['taxid']})" if r["taxid"] else ""))

    def write(path, rs, columns):
        with open(path, "w") as fh:
            fh.write("\t".join(columns) + "\n")
            for x in rs:
                fh.write("\t".join(x[c] for c in columns) + "\n")

    used = [r for r in rows if r["used"] == "yes"]
    bact = [dict(r, species_name=r["ncbi_name"]) for r in used if r["domain"] == "Bacteria"]
    other = [dict(r, species_name=r["ncbi_name"]) for r in used if r["domain"] != "Bacteria"]
    check = [r for r in rows if r["status"] not in ("OK",)]
    write(f"{a.outdir}/species_taxonomy.tsv", rows, cols)
    write(f"{a.outdir}/species_bacteria.tsv", [{"taxid": r["taxid"], "species": r["species_name"]} for r in bact],
          ["taxid", "species"])
    write(f"{a.outdir}/species_not_bacteria.tsv", [{"taxid": r["taxid"], "species": r["species_name"]} for r in other],
          ["taxid", "species"])
    write(f"{a.outdir}/names_to_check.tsv", check, ["query", "status", "used", "taxid", "ncbi_name", "note"])

    n = lambda s: sum(r["status"] == s for r in rows)
    print(f"\n{len(names)} names: {n('OK')} OK, {n('RENAMED')} renamed, {n('BELOW_SPECIES')} below species, "
          f"{n('ABOVE_SPECIES')} above species, {n('DUPLICATE')} duplicates, {n('NOT_FOUND')} not found")
    print(f"-> {len(bact)} bacteria  ({a.outdir}/species_bacteria.tsv, used for the 16S test)")
    print(f"-> {len(other)} other    ({a.outdir}/species_not_bacteria.tsv, not used)")
    if check:
        print(f"CHECK {a.outdir}/names_to_check.tsv ({len(check)} names)")


if __name__ == "__main__":
    main()
