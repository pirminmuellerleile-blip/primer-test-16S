#!/usr/bin/env python3
"""OFF-TARGET CHECK, STEP 5: what else does each primer pair amplify in freshwater?

Input   input/primers_pairs.tsv
        data/16S/all_16S.fa, data/taxonomy/species_taxonomy.tsv   (targets, steps 1-2)
        data/offtarget/freshwater_ref.fa/.tsv                       (step 4)
Output  results/2_offtarget_check/<name>.tsv            one row per primer pair
        results/2_offtarget_check/<name>_species.tsv    one row per pair x mm x target species
        results/2_offtarget_check/<name>_matrix.tsv     target species x pair overview
        results/2_offtarget_check/<name>_decoy_hits.tsv every freshwater sequence whose
                                                        amplicon equals a target's amplicon
        results/2_offtarget_check/settings_used.txt
        <name> = offtarget, or offtarget_with_sewage with --sewage

Same in silico PCR as the specificity check (obipcr; mmN = up to N mismatches
per primer; degenerate letters match; protected 3' bases; best hit per sequence),
with the settings from input/settings.txt.
Freshwater reference = SILVA sequences from surface + drinking water (step 4)
+ host mitogenomes; --sewage adds sewage/wastewater sequences.

A. OFF-TARGET AMPLIFICATION (main table, per mm setting)
   Bacteria / Archaea coverage %  amplified / evaluable. "Evaluable" = sequence that
       contains the primer region at all (gives an amplicon of plausible length
       with up to EVAL_MM mismatches): many SILVA sequences are not full length
       (e.g. they start after the 27F site) and would otherwise look "missed".
   Chloroplast, Mitochondria, Eukaryote 18S, Host mitochondria: amplified sequences
   Off-target share %  (chloroplast + mitochondria + 18S + host) / all amplified

B. DECOYS: does a freshwater sequence give EXACTLY the same amplicon (without
   primers) as a target species? Each match is classified with the SILVA label:
     other genus               -> confusion (a different organism looks like the target)
     same genus, other species -> confusion (but SILVA species labels can be wrong)
     unclear                   -> same genus without species name ("Vibrio sp.",
                                  "uncultured") or no genus assigned: listed, not counted
     same species / other target -> not a decoy (the target itself, or already in
                                  the specificity check)
   Status per target: resolved / resolved, check (only unclear matches) /
   covered only: targets / covered only: freshwater / covered only: targets + freshwater /
   no amplicon
"""
import argparse, collections, importlib.util, os, re, sys

EVAL_MM = 5                   # mismatches per primer for "primer region present"
GROUPS = ["bacteria", "archaea", "chloroplast", "mitochondria", "eukaryote 18S", "host mitochondria"]
OFF = ["chloroplast", "mitochondria", "eukaryote 18S", "host mitochondria"]
UNNAMED = re.compile(r"uncultured|unidentified|unclassified|metagenome|\bsp\.|bacterium\b|clone|environmental", re.I)

spec = importlib.util.spec_from_file_location(
    "s3", os.path.join(os.path.dirname(os.path.abspath(__file__)), "03_insilico_pcr.py"))
s3 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s3)


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def silva_label(tax):
    """(genus level of SILVA taxonomy, organism name) from a SILVA taxonomy string.
    SILVA 144, Bacteria/Archaea: domain;kingdom;phylum;class;order;family;genus;organism
    (8 levels; the genus is the second to last). Others: no genus used."""
    lv = tax.split(";")
    genus = lv[-2] if lv[0] in ("Bacteria", "Archaea") and len(lv) >= 8 else ""
    return genus, lv[-1]


def in_genus(target, g, org):
    """Is a SILVA sequence (genus level g, organism label org) in the target's genus?
    Uses the NCBI genus name AND the genus SILVA itself gives that species (SILVA
    144 e.g. puts the B. cereus group into 'Aliineobacillus')."""
    G = target["genus"]
    return org.split()[0] == G or G in re.split(r"[-_ ]", g) or g in target["silva_genera"]


def classify(target, tax, targets):
    """Relation of a freshwater sequence (SILVA taxonomy) to a target species."""
    g, org = silva_label(tax)
    named = not UNNAMED.search(org) and len(org.split()) >= 2
    sp = target["species"]
    same_genus = in_genus(target, g, org)
    others = [t for t in targets.values() if t["species"] != sp]
    if named and (org.startswith(sp) or (same_genus and org.split()[1] == sp.split()[-1])):
        return "same species", org
    if named and any(org.startswith(t["species"]) for t in others):
        return "other target", org
    if same_genus:
        return ("same genus, other species", org) if named else ("unclear", f"{target['genus']} (unnamed)")
    if not named and any(in_genus(t, g, org) for t in others):
        return "other target", f"{g} (unnamed; genus of another target)"
    if not named and (not g.strip() or UNNAMED.search(g)):
        return "unclear", "no genus assigned"
    return "other genus", (org if named else g)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--primers", default="input/primers_pairs.tsv")
    ap.add_argument("--targets", default="data/16S/all_16S.fa")
    ap.add_argument("--taxonomy", default="data/taxonomy/species_taxonomy.tsv")
    ap.add_argument("--ref", default="data/offtarget/freshwater_ref.fa")
    ap.add_argument("--ref-table", default="data/offtarget/freshwater_ref.tsv")
    ap.add_argument("--sewage", action="store_true", help="include sewage / wastewater sequences")
    ap.add_argument("--no-hosts", action="store_true", help="leave out the host mitogenomes")
    ap.add_argument("--settings", default="input/settings.txt")
    ap.add_argument("--max-length", type=int, default=2000)
    ap.add_argument("--outdir", default="results/2_offtarget_check")
    a = ap.parse_args()
    a.mm, a.strict3, a.strict5 = s3.read_settings(a.settings)
    os.makedirs(a.outdir, exist_ok=True)
    name = "offtarget" + ("_with_sewage" if a.sewage else "")
    stem = os.path.join(a.outdir, name)

    # targets: species, genus per TaxID
    targets, rows = {}, open(a.taxonomy).read().splitlines()
    head = rows[0].split("\t")
    for line in rows[1:]:
        r = dict(zip(head, line.split("\t")))
        if r["used"] == "yes" and r["domain"] == "Bacteria":
            targets[r["taxid"]] = {"name": r["ncbi_name"], "genus": r["genus"], "species": r["species"] or r["ncbi_name"]}
    tseqs = read_fasta(a.targets)
    copy2sp = {cid: targets[cid.split("|")[1]]["name"] for cid in tseqs if cid.split("|")[1] in targets}
    ref_copies = collections.Counter(copy2sp.values())
    by_name = {t["name"]: t for t in targets.values()}
    all_species = sorted(by_name)

    # freshwater reference subset
    cats = {"surface", "drinking"} | ({"sewage"} if a.sewage else set()) | (set() if a.no_hosts else {"host"})
    meta = {}
    with open(a.ref_table) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(h, line.rstrip("\n").split("\t")))
            if r["category"] in cats:
                meta[r["id"]] = r
    sub = stem + ".reference_subset.fa"
    with open(sub, "w") as out:
        for sid, seq in read_fasta(a.ref).items():
            if sid in meta:
                out.write(f">{sid}\n{seq}\n")
    n_group = collections.Counter(m["group"] for m in meta.values())
    # the genus SILVA uses for each target species (from SILVA sequences labelled with it)
    # (genera with >= 10 % of that species' sequences, so single mislabelled records don't count)
    gcount = {k: collections.Counter() for k in targets}
    with open(a.ref_table) as fh:
        fh.readline()
        for line in fh:
            g, org = silva_label(line.split("\t")[3])
            for k, t in targets.items():
                if g and org.startswith(t["species"]):
                    gcount[k][g] += 1
    for k, t in targets.items():
        n = sum(gcount[k].values())
        t["silva_genera"] = {g for g, c in gcount[k].items() if c >= 0.1 * n}
    print(f"{len(all_species)} target species, {len(copy2sp)} target 16S copies; freshwater reference "
          f"({', '.join(sorted(cats))}): {len(meta):,} sequences "
          f"({', '.join(f'{g} {n_group[g]:,}' for g in GROUPS)})")

    print(f"settings ({a.settings}): mismatches {a.mm}, protected 3' bases: {a.strict3}"
          + (f", protected 5' bases: {a.strict5}" if a.strict5 else ""))
    pairs, has_region = s3.read_primers(a.primers)
    with open(os.path.join(a.outdir, "settings_used.txt"), "w") as fh:
        fh.write(s3.settings_text(a.mm, a.strict3, a.strict5)
                 + f"freshwater categories = surface drinking host (offtarget*), + sewage (offtarget_with_sewage*)\n"
                 f"evaluable = amplicon with <= {EVAL_MM} mismatches per primer\nref = {a.ref}\nprimers = {a.primers}\n")

    cols = ["Primer F", "Primer rev", "Primer name F", "Primer name rev", "Bacteria evaluable", "Archaea evaluable"]
    for mm in a.mm:
        cols += [f"Bacteria amplified mm{mm}", f"Bacteria coverage % mm{mm}", f"Archaea amplified mm{mm}",
                 f"Archaea coverage % mm{mm}", f"Chloroplast mm{mm}", f"Mitochondria mm{mm}",
                 f"Eukaryote 18S mm{mm}", f"Host mitochondria mm{mm}", f"Off-target share % mm{mm}",
                 f"Targets covered mm{mm}", f"Resolved among targets mm{mm}",
                 f"Resolved among targets + freshwater mm{mm}", f"Confused with freshwater mm{mm}"]
    sp_cols = ["Primer name F", "Primer name rev", "Mismatches", "Species", "Status", "Confused with (targets)",
               "Freshwater: other genus", "Freshwater: same genus, other species", "Freshwater: unclear",
               "Freshwater: same species (n)", "Copies amplified"]
    hit_cols = ["Primer name F", "Primer name rev", "Mismatches", "Target species", "Relation", "SILVA label",
                "SILVA id", "Category", "Taxonomy", "Isolation source", "Country"]
    main_fh, sp_fh, hit_fh = open(stem + ".tsv", "w"), open(stem + "_species.tsv", "w"), \
        open(stem + "_decoy_hits.tsv", "w")
    for fh, c in ((main_fh, cols), (sp_fh, sp_cols), (hit_fh, hit_cols)):
        fh.write("\t".join(c) + "\n")
    matrix = collections.OrderedDict()
    pct = lambda x, n: f"{100 * x / n:.1f}" if n else "NA"

    for r in pairs:
        fwd, rev = r["Primer F"], r["Primer rev"]
        label = f"{r['Primer name F']} / {r['Primer name rev']}"
        tamps = {mm: s3.best_per_copy(s3.obipcr(a.targets, fwd, rev, mm, a.strict5, a.strict3, a.max_length))
                 for mm in a.mm}
        famps = {mm: s3.best_per_copy(s3.obipcr(sub, fwd, rev, mm, a.strict5, a.strict3, a.max_length))
                 for mm in a.mm}
        # evaluable: primer region present (relaxed matching, plausible amplicon length)
        tl = [len(s) for s, _, _ in tamps[a.mm[-1]].values()]
        lo, hi = (0.8 * min(tl), 1.2 * max(tl)) if tl else (0, 10 ** 9)
        ev = {sid for sid, (s, _, _) in s3.best_per_copy(
            s3.obipcr(sub, fwd, rev, EVAL_MM, 0, 0, a.max_length)).items() if lo <= len(s) <= hi}
        row = [fwd, rev, r["Primer name F"], r["Primer name rev"]]
        evg = collections.Counter(meta[s]["group"] for s in ev | set().union(*[set(f) for f in famps.values()]))
        row += [evg["bacteria"], evg["archaea"]]
        msg = []
        for mm in a.mm:
            amp_g = collections.Counter(meta[s]["group"] for s in famps[mm])
            hosts = sorted(meta[s]["taxonomy"].split(";")[-1] for s in famps[mm] if meta[s]["group"] == "host mitochondria")
            off = sum(amp_g[g] for g in OFF)
            # targets alone (= specificity check)
            d = s3.analyse(tamps[mm], copy2sp, all_species)
            group_of = {s: g for g in d["group_list"] for s in g}
            # decoys: freshwater amplicons identical to a target amplicon
            fw_by_seq = collections.defaultdict(list)
            for sid, (s, _, _) in famps[mm].items():
                fw_by_seq[s].append(sid)
            rel = {sp: collections.defaultdict(collections.Counter) for sp in all_species}
            seen_hit = set()
            for cid, (s, _, _) in tamps[mm].items():
                sp = copy2sp.get(cid)
                if sp is None:
                    continue
                for sid in fw_by_seq.get(s, []):
                    if (sp, sid) in seen_hit:
                        continue
                    seen_hit.add((sp, sid))
                    m = meta[sid]
                    kind, lab = classify(by_name[sp], m["taxonomy"], targets)
                    rel[sp][kind][lab] += 1
                    hit_fh.write("\t".join([r["Primer name F"], r["Primer name rev"], str(mm), sp, kind, lab, sid,
                                            m["category"], m["taxonomy"], m["isolation_source"], m["country"]]) + "\n")
            col, n_res, conf_fw = {}, 0, []
            for sp in all_species:
                fmt = lambda c: "; ".join(f"{k} ({v})" for k, v in c.most_common()) or "-"
                fw_conf = bool(rel[sp]["other genus"] or rel[sp]["same genus, other species"])
                if sp not in d["seen"]:
                    status = "no amplicon"
                elif sp in group_of and fw_conf:
                    status = "covered only: targets + freshwater"
                elif sp in group_of:
                    status = "covered only: targets"
                elif fw_conf:
                    status = "covered only: freshwater"
                elif rel[sp]["unclear"]:
                    status = "resolved, check"
                else:
                    status = "resolved"
                if status.startswith("resolved"):
                    n_res += 1
                if fw_conf:
                    conf_fw.append(sp)
                col[sp] = status
                sp_fh.write("\t".join([r["Primer name F"], r["Primer name rev"], str(mm), sp, status,
                                       "; ".join(x for x in group_of.get(sp, []) if x != sp) or "-",
                                       fmt(rel[sp]["other genus"]), fmt(rel[sp]["same genus, other species"]),
                                       fmt(rel[sp]["unclear"]), str(sum(rel[sp]["same species"].values())),
                                       f"{d['copies'].get(sp, 0)}/{ref_copies.get(sp, 0)}"]) + "\n")
            matrix[f"{label} mm{mm}"] = col
            row += [amp_g["bacteria"], pct(amp_g["bacteria"], evg["bacteria"]), amp_g["archaea"],
                    pct(amp_g["archaea"], evg["archaea"]), amp_g["chloroplast"], amp_g["mitochondria"],
                    amp_g["eukaryote 18S"], "; ".join(hosts) or "-", pct(off, sum(amp_g.values())),
                    d["covered"], d["resolved"], n_res, "; ".join(conf_fw) or "-"]
            msg.append(f"mm{mm}: bact {pct(amp_g['bacteria'], evg['bacteria'])}%, off-target "
                       f"{pct(off, sum(amp_g.values()))}%, resolved {d['resolved']} -> {n_res}")
        main_fh.write("\t".join(map(str, row)) + "\n")
        print(f"{label}  " + "  ".join(msg))
    for fh in (main_fh, sp_fh, hit_fh):
        fh.close()
    with open(stem + "_matrix.tsv", "w") as fh:
        fh.write("\t".join(["Species"] + list(matrix)) + "\n")
        for sp in all_species:
            fh.write("\t".join([sp] + [matrix[c][sp] for c in matrix]) + "\n")
        fh.write("\t".join(["Resolved (n)"] + [str(sum(v.startswith("resolved") for v in matrix[c].values()))
                                               for c in matrix]) + "\n")
    os.remove(sub)
    print(f"results: {stem}.tsv\nper target species: {stem}_species.tsv\noverview: {stem}_matrix.tsv\n"
          f"decoy hits: {stem}_decoy_hits.tsv")


if __name__ == "__main__":
    main()
