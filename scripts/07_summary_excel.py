#!/usr/bin/env python3
"""STEP 7: summary workbook - the key metrics per primer pair, a ranking and charts.

Input   results/1_specificity_check/primer_test_results.tsv
        results/2_offtarget_check/offtarget.tsv, offtarget_with_sewage.tsv, offtarget_matrix.tsv
        input/settings.txt
Output  results/summary.xlsx
          Summary      one row per primer pair: length check, coverage, resolution, off-target,
                       score and rank (formulas; inputs in the yellow cells can be changed)
          Charts       bar charts comparing the pairs
          Species map  target species x primer pair (mm2, targets + freshwater): who is resolved
          Notes        definitions, score formula, assumptions, sources

Sequencing limit: amplicon (incl. primers) <= MAX_AMPLICON bp, from 2 x READ_LENGTH
paired-end reads that must overlap to merge. Both can be changed in the Summary sheet.
"""
import argparse, csv, os, re, sys

try:
    from openpyxl import Workbook
    from openpyxl.chart import BarChart, LineChart, Reference
    from openpyxl.chart.label import DataLabelList
    from openpyxl.comments import Comment
    from openpyxl.formatting.rule import ColorScaleRule, DataBarRule
    from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
    from openpyxl.utils import get_column_letter
except ImportError:
    sys.exit("openpyxl not found: run 'conda activate primers' first")

READ_LENGTH, MAX_AMPLICON = 250, 480
WEIGHTS = (0.5, 0.3, 0.2)       # resolution vs freshwater / exact-match coverage / low off-target
# 16S variable regions spanned (approximate, E. coli numbering)
REGION = {("27F", "534R"): "V1-V3", ("341F", "805R"): "V3-V4", ("515F", "806R_3"): "V4", ("27F", "357R"): "V1-V2",
          ("338F", "806R"): "V3-V4", ("515F_2", "806R_2"): "V4", ("799F", "1193R"): "V5-V7",
          ("926F", "1392R"): "V6-V8"}

F = lambda **k: Font(name="Arial", **{"size": 10, **k})
BLUE = F(color="0000FF")                      # hardcoded input / data values
HEAD = PatternFill("solid", start_color="1F4E78")
HEADFONT = F(bold=True, color="FFFFFF")
INPUT = PatternFill("solid", start_color="FFFF00")
THIN = Border(bottom=Side(style="thin", color="BFBFBF"))
STATUS_FILL = {"resolved": "C6EFCE", "resolved, check": "E2F0D9", "covered only: targets": "FFEB9C",
               "covered only: freshwater": "F8CBAD", "covered only: targets + freshwater": "F4B183",
               "no amplicon": "D9D9D9"}


def rd(path):
    return {(r["Primer name F"], r["Primer name rev"]): r for r in csv.DictReader(open(path), delimiter="\t")}


def settings():
    v = {}
    for line in open("input/settings.txt"):
        line = line.split("#")[0]
        if "=" in line:
            k, _, x = line.partition("=")
            v[k.strip()] = x.strip()
    return v


def style_chart(ch, title, ytitle):
    ch.title, ch.y_axis.title, ch.x_axis.title = title, ytitle, None
    ch.roundedCorners = False
    ch.x_axis.delete = ch.y_axis.delete = False
    ch.legend.position = "b"
    ch.legend.overlay = False
    ch.title.overlay = False
    ch.y_axis.title.overlay = False
    ch.height, ch.width = 8.5, 17
    return ch


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="results/summary.xlsx")
    a = ap.parse_args()
    s1 = rd("results/1_specificity_check/primer_test_results.tsv")
    s2 = rd("results/2_offtarget_check/offtarget.tsv")
    s3 = rd("results/2_offtarget_check/offtarget_with_sewage.tsv")
    st = settings()
    n_targets = len(list(csv.reader(open("results/1_specificity_check/primer_test_results_matrix.tsv"),
                                    delimiter="\t"))) - 3          # minus header and 2 count rows

    pairs = []
    for k, r in s1.items():
        m = re.match(r"(\d+) \((\d+)-(\d+)\)", r["Amplicon length"])
        med, lo, hi = map(int, m.groups())
        o = s2[k]
        hosts = o["Host mitochondria mm2"]
        p = dict(key=k, name=f"{k[0]} / {k[1]}", region=REGION.get(k, ""), med=med, max=hi,
                 cov0=int(r["Covered mm0"]), cov2=int(r["Covered mm2"]), res_t=int(r["Uniquely resolved mm2"]),
                 res_fw=int(o["Resolved among targets + freshwater mm2"]),
                 res_sw=int(s3[k]["Resolved among targets + freshwater mm2"]),
                 off=float(o["Off-target share % mm2"]), euk=int(o["Eukaryote 18S mm2"]),
                 host=0 if hosts == "-" else len(hosts.split(";")), bact=float(o["Bacteria coverage % mm2"]))
        pairs.append(p)
    # default-weight score in Python: only for the row order (Excel recomputes it with formulas)
    offmax = max(p["off"] for p in pairs) or 1
    for p in pairs:
        p["ok"] = p["max"] <= MAX_AMPLICON
        p["score"] = (WEIGHTS[0] * p["res_fw"] / n_targets + WEIGHTS[1] * p["cov0"] / n_targets
                      + WEIGHTS[2] * (1 - p["off"] / offmax)) if p["ok"] else -1
    pairs.sort(key=lambda p: -p["score"])

    wb = Workbook()
    ws = wb.active
    ws.title = "Summary"
    ws["A1"] = "16S primer pairs for freshwater pathogen screening: summary"
    ws["A1"].font = Font(name="Arial", size=14, bold=True)
    ws["A2"] = (f"{n_targets} target species | mm0 = exact match, mm2 = up to 2 mismatches per primer | "
                f"{st.get('protected_3prime_bases', '?')} protected 3' bases | freshwater = SILVA 144 surface + "
                f"drinking water | full tables: results/all_results.xlsx")
    ws["A2"].font = F(italic=True, color="595959")

    # --- inputs ---------------------------------------------------------------
    inputs = [("Read length (bp), paired-end", READ_LENGTH, "Illumina 2 x 250 bp (user)"),
              ("Max. amplicon length incl. primers (bp)", MAX_AMPLICON,
               "User limit for 2 x 250 bp: reads must overlap to be merged"),
              ("Weight: resolution vs freshwater (mm2)", WEIGHTS[0], "Assumption, adjust to your priorities"),
              ("Weight: exact-match coverage (mm0)", WEIGHTS[1], "Assumption: robust amplification without mismatches"),
              ("Weight: low off-target share (mm2)", WEIGHTS[2], "Assumption: chloroplast/mito/18S/host waste reads"),
              ("Number of target species", n_targets, "From step 1 (bacteria on the species list)")]
    ws["A4"], ws["A4"].font = "Inputs (yellow cells can be changed; everything below updates)", F(bold=True)
    for i, (label, val, note) in enumerate(inputs, 5):
        ws.cell(i, 1, label).font = F()
        c = ws.cell(i, 3, val)
        c.font, c.fill = BLUE, INPUT
        if isinstance(val, float):
            c.number_format = "0.00"
        ws.cell(i, 4, note).font = F(italic=True, color="595959")
    RL, ML, W1, W2, W3, NT = "$C$5", "$C$6", "$C$7", "$C$8", "$C$9", "$C$10"

    # --- main table -----------------------------------------------------------
    H = 12
    cols = ["Rank", "Primer pair", "Region", "Amplicon median (bp)", "Amplicon max (bp)", f"Length OK?",
            "Read overlap at max (bp)", "Targets covered mm0", "Targets covered mm2", "Resolved: targets only (mm2)",
            "Resolved: + freshwater (mm2)", "Resolved: + freshwater & sewage (mm2)", "Off-target share % (mm2)",
            "Eukaryote 18S hits (mm2)", "Host mitogenomes hit (of 8, mm2)", "Freshwater bacteria amplified % (mm2)",
            "Score (0-1)", "Length limit (chart helper)"]
    for j, h in enumerate(cols, 1):
        c = ws.cell(H, j, h)
        c.font, c.fill = HEADFONT, HEAD
        c.alignment = Alignment(wrap_text=True, vertical="center", horizontal="center")
    ws.row_dimensions[H].height = 58
    first, last = H + 1, H + len(pairs)
    for i, p in enumerate(pairs, first):
        r = str(i)
        vals = {2: p["name"], 3: p["region"], 4: p["med"], 5: p["max"], 8: p["cov0"], 9: p["cov2"], 10: p["res_t"],
                11: p["res_fw"], 12: p["res_sw"], 13: p["off"], 14: p["euk"], 15: p["host"], 16: p["bact"]}
        for j, v in vals.items():
            c = ws.cell(i, j, v)
            c.font = BLUE if j > 3 else F(bold=(j == 2))
        ws.cell(i, 6, f'=IF(E{r}<={ML},"yes","no")')
        ws.cell(i, 7, f"=2*{RL}-E{r}")
        ws.cell(i, 17, f'=IF(F{r}="yes",{W1}*K{r}/{NT}+{W2}*H{r}/{NT}+{W3}*(1-M{r}/MAX($M${first}:$M${last})),'
                       f'"too long")')
        ws.cell(i, 1, f'=IF(ISNUMBER(Q{r}),RANK(Q{r},$Q${first}:$Q${last}),"-")')
        ws.cell(i, 18, f"={ML}")
        for j in (1, 6, 7, 17, 18):
            ws.cell(i, j).font = F(bold=(j == 1))
        ws.cell(i, 13).number_format = ws.cell(i, 16).number_format = "0.0"
        ws.cell(i, 14).number_format = "#,##0"
        ws.cell(i, 17).number_format = "0.00"
        for j in range(1, len(cols) + 1):
            ws.cell(i, j).border = THIN
            if j not in (2,):
                ws.cell(i, j).alignment = Alignment(horizontal="center")
    rng = lambda col: f"{col}{first}:{col}{last}"
    green_hi = ColorScaleRule(start_type="min", start_color="F8696B", mid_type="percentile", mid_value=50,
                              mid_color="FFEB84", end_type="max", end_color="63BE7B")
    green_lo = ColorScaleRule(start_type="min", start_color="63BE7B", mid_type="percentile", mid_value=50,
                              mid_color="FFEB84", end_type="max", end_color="F8696B")
    for col in "HIJKL":
        ws.conditional_formatting.add(rng(col), green_hi)
    for col in "MN":
        ws.conditional_formatting.add(rng(col), green_lo)
    ws.conditional_formatting.add(rng("Q"), DataBarRule(start_type="num", start_value=0, end_type="num",
                                                         end_value=1, color="5B9BD5"))
    from openpyxl.formatting.rule import FormulaRule
    ws.conditional_formatting.add(rng("F"), FormulaRule(formula=[f'F{first}="no"'], fill=PatternFill("solid", start_color="F8696B")))
    ws.conditional_formatting.add(rng("F"), FormulaRule(formula=[f'F{first}="yes"'], fill=PatternFill("solid", start_color="C6EFCE")))
    ws.conditional_formatting.add(rng("G"), FormulaRule(formula=[f"G{first}<30"], fill=PatternFill("solid", start_color="FFEB9C")))
    ws.cell(H, 7).comment = Comment("Overlap of the two reads at the longest amplicon. Below ~30 bp (yellow) "
                                    "merging can fail after quality trimming.", "pipeline")
    ws.cell(H, 17).comment = Comment("Score = w1 x resolved(+freshwater)/targets + w2 x covered(mm0)/targets + "
                                     "w3 x (1 - off-target share / highest share). Only pairs within the "
                                     "length limit get a score. See sheet Notes.", "pipeline")

    # best / worst
    b = last + 2
    ws.cell(b, 1, "Best pair (rank 1):").font = F(bold=True)
    ws.cell(b, 3, f'=INDEX($B${first}:$B${last},MATCH(1,$A${first}:$A${last},0))').font = F(bold=True, color="006100")
    ws.cell(b + 1, 1, "Lowest-ranked pair within the length limit:").font = F(bold=True)
    ws.cell(b + 1, 3, f'=INDEX($B${first}:$B${last},MATCH(MAX($A${first}:$A${last}),$A${first}:$A${last},0))'
            ).font = F(bold=True, color="9C0006")
    ws.cell(b + 2, 1, "Pairs over the length limit:").font = F(bold=True)
    ws.cell(b + 2, 3, f'=COUNTIF($F${first}:$F${last},"no")').font = F(bold=True)

    # key findings (written from the default settings; see Notes)
    ok = [p for p in pairs if p["ok"]]
    toolong = [p for p in pairs if not p["ok"]]
    best_res = max(ok, key=lambda p: p["res_fw"])
    f = b + 4
    ws.cell(f, 1, "Key findings (default weights; numbers from the table above)").font = F(bold=True, size=11)
    findings = [
        f"Too long for 2 x {READ_LENGTH} bp: " + "; ".join(f"{p['name']} (up to {p['max']} bp)" for p in toolong)
        + ". They are excluded from the ranking, although 926F/1392R resolves the most species on paper.",
        f"Top 3 within the limit are close: " + "; ".join(f"{p['name']} {p['score']:.2f}" for p in ok[:3])
        + ". The order depends on the weights (yellow cells).",
        f"Best species resolution within the limit: {best_res['name']} ({best_res['res_fw']} of {n_targets} resolved "
        f"against freshwater bacteria), but only {best_res['cov0']} of {n_targets} targets amplify without "
        f"mismatches (27F has a mismatch ~9 bases from its 3' end in many Gammaproteobacteria). "
        f"A degenerate 27F could make it the best pair.",
        "341F/805R and 338F/806R amplify 43 of 44 targets without mismatches and have low off-target (~1 %), "
        "but resolve fewer species; their longest amplicons leave only ~30 bp read overlap (tight).",
        "515F/806R (V4) is short and robust (43/44 at mm0) but resolves the fewest species "
        f"({ok[-1]['res_fw']} vs freshwater) and amplifies ~1,600 eukaryotic 18S sequences. "
        "515F_2/806R_2 gives the same results (same reverse primer).",
        "799F/1193R has the lowest off-target share (0.3 %, avoids chloroplasts), but covers only 33 targets "
        "without mismatches.",
        "Not separable by any 16S pair: E. coli / Shigella, B. anthracis / B. cereus, Brucella spp. "
        "(see sheet Species map).",
    ]
    for i, t in enumerate(findings, f + 1):
        c = ws.cell(i, 1, "• " + t)
        c.font = F()
        ws.merge_cells(start_row=i, start_column=1, end_row=i, end_column=16)
        c.alignment = Alignment(wrap_text=True, vertical="top")
        ws.row_dimensions[i].height = 28
    widths = [7, 18, 8, 11, 11, 9, 10, 10, 10, 11, 11, 12, 11, 11, 12, 12, 9, 9]
    for j, w in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(j)].width = w
    ws.column_dimensions["A"].width = 9
    ws.column_dimensions["R"].hidden = True
    ws.freeze_panes = ws.cell(H + 1, 3)

    # --- charts -----------------------------------------------------------------
    ch = wb.create_sheet("Charts")
    ch["A1"] = "Primer pairs compared (data: sheet Summary)"
    ch["A1"].font = Font(name="Arial", size=14, bold=True)
    cats = Reference(ws, min_col=2, min_row=first, max_row=last)

    def bars(cols_, title, ytitle, anchor, ymax=None):
        c = BarChart()
        c.type, c.grouping = "col", "clustered"
        for col in cols_:
            c.add_data(Reference(ws, min_col=col, min_row=H, max_row=last), titles_from_data=True)
        c.set_categories(cats)
        style_chart(c, title, ytitle)
        if ymax:
            c.y_axis.scaling.max = ymax
        c.y_axis.scaling.min = 0
        ch.add_chart(c, anchor)
        return c

    bars([10, 11, 12], "Species resolution (mm2): fewer when freshwater bacteria are added",
         f"resolved species (of {n_targets})", "A3", ymax=n_targets)
    bars([8, 9], "Target coverage: exact match (mm0) vs up to 2 mismatches (mm2)",
         f"targets amplified (of {n_targets})", "K3", ymax=n_targets)
    # amplicon length with limit line
    lc = BarChart()
    lc.add_data(Reference(ws, min_col=5, min_row=H, max_row=last), titles_from_data=True)
    lc.set_categories(cats)
    style_chart(lc, "Longest amplicon vs. sequencing limit", "bp (incl. primers)")
    lc.y_axis.scaling.min = 0
    line = LineChart()
    line.add_data(Reference(ws, min_col=18, min_row=H, max_row=last), titles_from_data=True)
    line.series[0].graphicalProperties.line.solidFill = "C00000"
    line.series[0].graphicalProperties.line.width = 28000
    line.series[0].marker.symbol = "none"
    lc += line
    ch.add_chart(lc, "A21")
    bars([13], "Off-target share (chloroplast, mitochondria, 18S, host) at mm2", "% of amplified sequences", "K21")
    sc = bars([17], "Overall score (pairs within the length limit; too long = no bar)", "score (0-1)", "A39", ymax=1)
    sc.legend = None

    # --- species map -------------------------------------------------------------
    sm = wb.create_sheet("Species map")
    mx = list(csv.reader(open("results/2_offtarget_check/offtarget_matrix.tsv"), delimiter="\t"))
    head = mx[0]
    col_of = {h: j for j, h in enumerate(head)}
    sm["A1"] = "Target species x primer pair at mm2, resolution against targets + freshwater bacteria"
    sm["A1"].font = Font(name="Arial", size=12, bold=True)
    sm["A2"] = ("green = resolved; light green = resolved, but unclear freshwater matches; yellow/orange = cannot be "
                "separated (from other targets and/or freshwater bacteria); grey = no amplicon. "
                "Column order = ranking in Summary; red header = over the length limit.")
    sm["A2"].font = F(italic=True, color="595959")
    sm.cell(4, 1, "Species").font, sm.cell(4, 1).fill = HEADFONT, HEAD
    for j, p in enumerate(pairs, 2):
        c = sm.cell(4, j, f"{p['name']}\n(max {p['max']} bp)")
        c.font = HEADFONT
        c.fill = HEAD if p["ok"] else PatternFill("solid", start_color="C00000")
        c.alignment = Alignment(wrap_text=True, horizontal="center")
        sm.column_dimensions[get_column_letter(j)].width = 19
    sm.row_dimensions[4].height = 44
    species_rows = [r for r in mx[1:] if r[0] not in ("Resolved (n)",)]
    for i, r in enumerate(species_rows, 5):
        sm.cell(i, 1, r[0]).font = F(italic=True)
        for j, p in enumerate(pairs, 2):
            v = r[col_of[f"{p['name']} mm2"]]
            c = sm.cell(i, j, v)
            c.font = F(size=9)
            c.fill = PatternFill("solid", start_color=STATUS_FILL.get(v, "FFFFFF"))
            c.alignment = Alignment(horizontal="center")
    end = 4 + len(species_rows)
    sm.cell(end + 1, 1, "Resolved (n)").font = F(bold=True)
    for j in range(2, 2 + len(pairs)):
        L = get_column_letter(j)
        c = sm.cell(end + 1, j, f'=COUNTIF({L}5:{L}{end},"resolved*")')
        c.font, c.alignment = F(bold=True), Alignment(horizontal="center")
    sm.column_dimensions["A"].width = 44
    sm.freeze_panes = "B5"

    # --- notes ---------------------------------------------------------------------
    nt = wb.create_sheet("Notes")
    notes = [
        ("What the metrics mean", ""),
        ("Amplicon median / max", "PCR product length incl. primers over all amplified 16S copies (mm2)."),
        ("Length OK?", f"Max amplicon <= the limit in Summary!C6 ({MAX_AMPLICON} bp for 2 x {READ_LENGTH} bp)."),
        ("Read overlap at max", "2 x read length - longest amplicon. < 30 bp marked yellow: merging may fail after trimming."),
        ("Targets covered mm0 / mm2", "Target species with >= 1 amplified 16S copy; mm0 = exact primer match, mm2 = up to "
                                      "2 mismatches per primer, none in the protected 3' bases."),
        ("Resolved: targets only", "Covered species whose amplicon (primers removed) is shared with no other target "
                                   "(specificity check, step 3)."),
        ("Resolved: + freshwater", "Additionally not shared with a freshwater bacterium from SILVA 144 surface and "
                                   "drinking water (off-target check, step 5). '+ sewage' adds wastewater sequences."),
        ("Off-target share %", "Chloroplast + mitochondria + eukaryotic 18S + host mitogenomes, as % of all freshwater "
                               "sequences amplified (mm2). Wasted reads."),
        ("Eukaryote 18S hits", "Number of eukaryotic 18S sequences (algae, protists, fungi) amplified."),
        ("Host mitogenomes hit", "Of 8: human, cattle, goat, sheep, pig, chicken, dog, Nile tilapia."),
        ("Freshwater bacteria amplified %", "Share of freshwater bacteria (with primer region) that amplify. High = the "
                                            "pair is broad: the background competes with the targets for reads. "
                                            "Information only, not in the score."),
        ("", ""),
        ("Score", "w1 x (resolved + freshwater / targets) + w2 x (covered mm0 / targets) + w3 x (1 - off-target "
                  "share / highest off-target share of all pairs). 0 = worst, 1 = best. Only pairs within the "
                  "length limit get a score. Weights are ASSUMPTIONS (Summary!C7:C9), not a standard: change them "
                  "to your priorities; rank and charts update."),
        ("", ""),
        ("Settings of the underlying run", f"protected_3prime_bases = {st.get('protected_3prime_bases')}; "
                                           f"mismatches = {st.get('mismatches')}"),
        ("Sources", "results/1_specificity_check/primer_test_results.tsv; results/2_offtarget_check/offtarget.tsv, "
                    "offtarget_with_sewage.tsv, offtarget_matrix.tsv. Blue numbers in Summary are copied from these "
                    "files; black cells are formulas."),
        ("Regions", "Variable regions spanned are approximate (E. coli numbering)."),
        ("Limits", "In silico only: no PCR efficiency, mismatch type, indels or abundance. Resolution = exact identity "
                   "of the amplicon; species not on the list are only covered via the freshwater SILVA set."),
    ]
    nt.column_dimensions["A"].width, nt.column_dimensions["B"].width = 30, 120
    for i, (k, v) in enumerate(notes, 1):
        nt.cell(i, 1, k).font = F(bold=True, size=11 if i == 1 else 10)
        c = nt.cell(i, 2, v)
        c.font = F()
        c.alignment = Alignment(wrap_text=True, vertical="top")

    wb.calculation.fullCalcOnLoad = True       # Excel computes all formulas when the file opens
    wb.save(a.out)
    print(f"written: {a.out}")
    print("default ranking (Python check of the Excel formulas):")
    for i, p in enumerate(pairs, 1):
        print(f"  {p['name']:<18} max {p['max']} bp  " + (f"score {p['score']:.3f}" if p["ok"] else "too long"))


if __name__ == "__main__":
    main()
