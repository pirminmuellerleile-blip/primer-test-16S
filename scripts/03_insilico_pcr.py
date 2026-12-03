#!/usr/bin/env python3
"""SPECIFICITY CHECK, STEP 3: in silico PCR of every primer pair (obipcr) + coverage / resolution.

Input   input/settings.txt               protected 3' bases, mismatch settings (EDIT THIS)
        input/primers_pairs.tsv            one row per primer pair
        data/16S/all_16S.fa                 from step 2
        data/taxonomy/species_bacteria.tsv  from step 1
Output  results/1_specificity_check/
          primer_test_results.tsv          one row per primer pair
          primer_test_results_species.tsv  one row per pair x mismatch setting x species
          primer_test_results_matrix.tsv   species x primer pair overview: resolved /
                                           covered only / no amplicon
          primer_test_results_amplicons/   amplicons per pair and setting (FASTA, primers removed)
          settings_used.txt                the settings of this run

In silico PCR: obipcr (OBITools4), run separately for every mismatch setting.
  mmN        up to N mismatches PER PRIMER (forward and reverse each)
  degenerate primer letters (Y, M, N ...) count as a match for every base they
  allow; no insertions/deletions in the primer sites
  protected 3' bases (input/settings.txt): no mismatch in the last N bases (3' end)
               of each primer as written 5'->3' (forward AND reverse); passed to
               obipcr as '#' marks. The same for the 5' end (rarely needed).
  one amplicon per 16S copy; if obipcr reports several, the one with the fewest
  mismatches is kept (ties: the shortest)

Resolution is computed on the amplicons WITHOUT primers (obipcr removes them),
i.e. on the internal region that tells species apart. Exact sequence identity
(as ASV pipelines such as DADA2 see it). A species is "uniquely resolved" only
if NONE of its copies' amplicons equals an amplicon of another species.

Columns per mismatch setting mmN (main table):
  Covered            species with >=1 amplicon (count)
  Uniquely resolved  covered species never sharing an amplicon with another species
  Collapsed groups   number of groups of species that cannot be separated
  Shared             those groups ("; " within, " | " between groups)
  No Amplicon / Covered species / Uniquely resolved species / Unresolved species
                     the species NAMES
  Amplicon length    median (min-max) INCLUDING primers, at the highest mm setting
"""
import argparse, collections, json, os, re, shutil, statistics, subprocess, sys

IUPAC = set("ACGTRYSWKMBDHVN")


def read_settings(path="input/settings.txt"):
    """input/settings.txt -> (mismatch settings, protected 3' bases, protected 5' bases)."""
    if not os.path.exists(path):
        sys.exit(f"{path} not found: it holds the pipeline settings (see README)")
    v = {}
    for line in open(path):
        line = line.split("#")[0].strip()
        if "=" in line:
            k, _, val = line.partition("=")
            v[k.strip()] = val.strip()
    try:
        mm = sorted({int(x) for x in v.get("mismatches", "0 2").replace(",", " ").split()})
        return mm, int(v.get("protected_3prime_bases", 0)), int(v.get("protected_5prime_bases", 0))
    except ValueError:
        sys.exit(f"{path}: the answers must be whole numbers")


def settings_text(mm, strict3, strict5):
    return (f"protected_3prime_bases = {strict3}\nmismatches = {' '.join(map(str, mm))}\n"
            f"protected_5prime_bases = {strict5}\n")


def mark(primer, strict5, strict3):
    """Primer with obipcr '#' marks (= this base must match exactly)."""
    L = len(primer)
    return "".join(b + ("#" if (i < strict5 or i >= L - strict3) else "") for i, b in enumerate(primer))


def obipcr(ref, fwd, rev, mm, strict5, strict3, max_len):
    cmd = ["obipcr", "--forward", mark(fwd, strict5, strict3), "--reverse", mark(rev, strict5, strict3),
           "-e", str(mm), "-L", str(max_len), "--no-progressbar", ref]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        sys.exit(f"obipcr failed:\n{' '.join(cmd)}\n{p.stderr[-2000:]}")
    # FASTA output, annotations as JSON in the header: >id {"forward_error":0,...}
    # (obipcr's --json-output is NOT used: with large inputs it mixes formats)
    records, cur = [], None
    for line in p.stdout.splitlines():
        if line.startswith(">"):
            rid, _, ann = line[1:].partition(" ")
            cur = {"id": rid, "annotations": json.loads(ann) if ann.strip() else {}, "sequence": ""}
            records.append(cur)
        elif cur is not None:
            cur["sequence"] += line.strip()
    return records


def best_per_copy(records):
    """{copy id: (sequence, fwd mismatches, rev mismatches)}; best hit per 16S copy.
    All reference sequences are in sense orientation, so hits on the minus strand
    (forward primer binding the reverse complement) are spurious and ignored."""
    best = {}
    for r in records:
        copy_id = re.sub(r"_sub\[\d+\.\.\d+\]$", "", r["id"])
        a = r["annotations"]
        if a.get("direction", "forward") != "forward":
            continue
        seq = r["sequence"].upper()
        key = (a["forward_error"] + a["reverse_error"], len(seq))
        if copy_id not in best or key < best[copy_id][0]:
            best[copy_id] = (key, seq, a["forward_error"], a["reverse_error"])
    return {k: v[1:] for k, v in best.items()}


def components(seq2sp):
    """Groups of species linked by shared amplicon sequences (union-find)."""
    parent = {}
    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for sps in seq2sp.values():
        sps = sorted(sps)
        for s in sps[1:]:
            parent[find(s)] = find(sps[0])
    groups = collections.defaultdict(set)
    for s in list(parent):
        groups[find(s)].add(s)
    return sorted(sorted(g) for g in groups.values() if len(g) > 1)


def analyse(amps, copy2sp, all_species):
    seq2sp, seen = collections.defaultdict(set), set()
    copies, best_mm = collections.Counter(), {}
    for copy_id, (seq, fe, re_) in amps.items():
        sp = copy2sp.get(copy_id)
        if sp is None or not seq:
            continue
        seq2sp[seq].add(sp)
        seen.add(sp)
        copies[sp] += 1
        if sp not in best_mm or fe + re_ < sum(best_mm[sp]):
            best_mm[sp] = (fe, re_)
    groups = components(seq2sp)
    in_groups = {s for g in groups for s in g}
    join = lambda xs: "; ".join(sorted(xs)) or "-"
    return dict(covered=len(seen), resolved=len(seen - in_groups), groups=len(groups),
                shared=" | ".join("; ".join(g) for g in groups) or "-",
                noamp=join(set(all_species) - seen), covered_sp=join(seen),
                resolved_sp=join(seen - in_groups), unresolved_sp=join(seen & in_groups),
                group_list=groups, seen=seen, copies=copies, best_mm=best_mm)


def read_primers(path):
    pairs, names = [], set()
    lines = [l.rstrip("\r\n") for l in open(path, encoding="utf-8-sig")]
    header = lines[0].split("\t")
    need = ["Primer F", "Primer rev", "Primer name F", "Primer name rev"]
    if any(n not in header for n in need):
        sys.exit(f"{path}: header must contain the columns " + " | ".join(need))
    idx = {n: header.index(n) for n in header}
    for i, line in enumerate(lines[1:], 2):
        if not line.strip():
            continue
        c = [x.strip() for x in line.split("\t")]
        if len(c) > len(header):
            print(f"line {i}: SKIPPED (too many columns - double TAB?)")
            continue
        c += [""] * (len(header) - len(c))
        r = {n: c[idx[n]] for n in header}
        r["Primer F"], r["Primer rev"] = r["Primer F"].upper(), r["Primer rev"].upper()
        key = (r["Primer name F"], r["Primer name rev"])
        bad = [k for k in ("Primer F", "Primer rev") if not r[k] or set(r[k]) - IUPAC]
        if bad:
            print(f"line {i}: SKIPPED (invalid/empty {', '.join(bad)})")
        elif not all(key):
            print(f"line {i}: SKIPPED (empty primer name - missing or double TAB?)")
        elif key in names:
            print(f"line {i}: SKIPPED (pair name {key[0]} / {key[1]} already used)")
        else:
            names.add(key)
            pairs.append(r)
    return pairs, "Region" in header


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--primers", default="input/primers_pairs.tsv")
    ap.add_argument("--ref", default="data/16S/all_16S.fa")
    ap.add_argument("--species", default="data/taxonomy/species_bacteria.tsv")
    ap.add_argument("--out", default="results/1_specificity_check/primer_test_results.tsv")
    ap.add_argument("--settings", default="input/settings.txt")
    ap.add_argument("--max-length", type=int, default=2000, help="maximum amplicon length without primers")
    # for testing only (normally everything comes from input/settings.txt):
    ap.add_argument("--mm", type=int, nargs="+", help=argparse.SUPPRESS)
    ap.add_argument("--strict3", type=int, help=argparse.SUPPRESS)
    ap.add_argument("--strict5", type=int, help=argparse.SUPPRESS)
    a = ap.parse_args()
    if not shutil.which("obipcr"):
        sys.exit("'obipcr' not found: run 'conda activate primers' first")
    mm, s3_, s5_ = read_settings(a.settings)
    a.mm = sorted(set(a.mm)) if a.mm else mm
    a.strict3 = s3_ if a.strict3 is None else a.strict3
    a.strict5 = s5_ if a.strict5 is None else a.strict5

    # species list (step 1) and which 16S copy belongs to which species (via TaxID)
    taxid2sp = {}
    for i, line in enumerate(open(a.species)):
        c = line.rstrip("\n").split("\t")
        if i > 0 and len(c) >= 2:
            taxid2sp[c[0].strip()] = c[1].strip()
    all_species = sorted(taxid2sp.values())
    copy2sp, ref_copies = {}, collections.Counter()
    for line in open(a.ref):
        if line.startswith(">"):
            copy_id = line[1:].split()[0]
            sp = taxid2sp.get(copy_id.split("|")[1])
            if sp is None:
                print(f"WARNING: {copy_id} has a TaxID that is not in {a.species} (ignored)")
                continue
            copy2sp[copy_id] = sp
            ref_copies[sp] += 1
    for sp in sorted(set(all_species) - set(ref_copies)):
        print(f"WARNING: {sp} has no 16S sequence in {a.ref} (always 'No Amplicon')")

    pairs, has_region = read_primers(a.primers)
    print(f"{len(all_species)} species, {len(copy2sp)} 16S copies, {len(pairs)} primer pairs, mismatch settings {a.mm}"
          + f", protected 3' bases: {a.strict3}" + (f", protected 5' bases: {a.strict5}" if a.strict5 else ""))

    stem = os.path.splitext(a.out)[0]
    ampdir, sp_path, mx_path = stem + "_amplicons", stem + "_species.tsv", stem + "_matrix.tsv"
    matrix = collections.OrderedDict()      # column name -> {species: status}
    os.makedirs(ampdir, exist_ok=True)
    with open(os.path.join(os.path.dirname(a.out) or ".", "settings_used.txt"), "w") as fh:
        fh.write(settings_text(a.mm, a.strict3, a.strict5)
                 + f"max_length = {a.max_length}\nref = {a.ref}\nspecies = {a.species}\nprimers = {a.primers}\n")

    cols = ["Primer F", "Primer rev", "Primer name F", "Primer name rev"] + (["Region"] if has_region else []) + \
           ["Amplicon length"]
    for mm in a.mm:
        cols += [f"Covered mm{mm}", f"Uniquely resolved mm{mm}", f"Collapsed groups mm{mm}", f"Shared mm{mm}",
                 f"No Amplicon mm{mm}", f"Covered species mm{mm}", f"Uniquely resolved species mm{mm}",
                 f"Unresolved species mm{mm}"]
    sp_cols = ["Primer name F", "Primer name rev", "Primer F", "Primer rev", "Mismatches", "Species", "Status",
               "Confused with", "Copies amplified", "Mismatches F/R (best copy)"]
    main_fh, sp_fh = open(a.out, "w"), open(sp_path, "w")
    main_fh.write("\t".join(cols) + "\n")
    sp_fh.write("\t".join(sp_cols) + "\n")

    for r in pairs:
        fwd, rev = r["Primer F"], r["Primer rev"]
        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", f"{r['Primer name F']}__{r['Primer name rev']}")
        res, lens_top = {}, []
        for mm in a.mm:
            amps = best_per_copy(obipcr(a.ref, fwd, rev, mm, a.strict5, a.strict3, a.max_length))
            with open(f"{ampdir}/{safe}.mm{mm}.fa", "w") as fh:
                for copy_id, (seq, fe, re_) in sorted(amps.items()):
                    fh.write(f">{copy_id} forward_mismatches={fe} reverse_mismatches={re_}\n{seq}\n")
            res[mm] = analyse(amps, copy2sp, all_species)
            if mm == a.mm[-1]:
                lens_top = [len(s) + len(fwd) + len(rev) for s, _, _ in amps.values()]
        length = (f"{int(round(statistics.median(lens_top)))} ({min(lens_top)}-{max(lens_top)})"
                  if lens_top else "NA")
        row = [fwd, rev, r["Primer name F"], r["Primer name rev"]] + ([r["Region"] or "NA"] if has_region else []) \
              + [length]
        for mm in a.mm:
            d = res[mm]
            row += [d["covered"], d["resolved"], d["groups"], d["shared"], d["noamp"], d["covered_sp"],
                    d["resolved_sp"], d["unresolved_sp"]]
            group_of = {s: g for g in d["group_list"] for s in g}
            matrix[f"{r['Primer name F']} / {r['Primer name rev']} mm{mm}"] = {
                sp: ("no amplicon" if sp not in d["seen"] else "covered only" if sp in group_of else "resolved")
                for sp in all_species}
            for sp in all_species:
                if sp not in d["seen"]:
                    status, with_, mmfr = "no_amplicon", "-", "-"
                else:
                    status, with_ = ("unresolved", "; ".join(x for x in group_of[sp] if x != sp)) \
                        if sp in group_of else ("resolved", "-")
                    mmfr = "{}/{}".format(*d["best_mm"][sp])
                sp_fh.write("\t".join([r["Primer name F"], r["Primer name rev"], fwd, rev, str(mm), sp, status,
                                       with_, f"{d['copies'].get(sp, 0)}/{ref_copies.get(sp, 0)}", mmfr]) + "\n")
        main_fh.write("\t".join(map(str, row)) + "\n")
        summ = "  ".join(f"mm{mm}: cov {res[mm]['covered']}/{len(all_species)}, res {res[mm]['resolved']}"
                         for mm in a.mm)
        print(f"{r['Primer name F']} / {r['Primer name rev']}  len {length}  {summ}")
    main_fh.close()
    sp_fh.close()
    with open(mx_path, "w") as fh:          # species x primer pair overview
        fh.write("\t".join(["Species"] + list(matrix)) + "\n")
        for sp in all_species:
            fh.write("\t".join([sp] + [matrix[c][sp] for c in matrix]) + "\n")
        for label, ok in (("Covered (n)", ("resolved", "covered only")), ("Resolved (n)", ("resolved",))):
            fh.write("\t".join([label] + [str(sum(v in ok for v in matrix[c].values())) for c in matrix]) + "\n")
    print(f"results: {a.out}\nper-species table: {sp_path}\nspecies x pair overview: {mx_path}\namplicons: {ampdir}/")


if __name__ == "__main__":
    main()
