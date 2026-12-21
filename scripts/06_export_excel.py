#!/usr/bin/env python3
"""STEP 6: all result tables in ONE Excel workbook, one sheet per result file.

Input   results/1_specificity_check/*.tsv, results/2_offtarget_check/*.tsv
        (+ settings_used.txt of both chapters)
Output  results/all_results.xlsx
        first sheet "Overview": what each sheet contains + the settings used

Run it after steps 3 and 5. Needs openpyxl (in the conda environment "primers").
The two decoy-hit sheets are large (100,000s of rows), so the file takes a moment
to open; leave them out with --no-decoy-hits.
"""
import argparse, csv, os, sys

try:
    from openpyxl import Workbook
    from openpyxl.cell import WriteOnlyCell
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter
except ImportError:
    sys.exit("openpyxl not found: run 'conda activate primers' first")

csv.field_size_limit(10 ** 8)
C1, C2 = "results/1_specificity_check", "results/2_offtarget_check"
# (sheet name, source file, description)
SHEETS = [
    ("1 Results", f"{C1}/primer_test_results.tsv",
     "Specificity check: one row per primer pair. Covered / uniquely resolved / collapsed groups "
     "and the species names, per mismatch setting (mm0, mm2)."),
    ("1 Matrix", f"{C1}/primer_test_results_matrix.tsv",
     "Specificity check overview: target species x primer pair; resolved / covered only / no amplicon."),
    ("1 Species", f"{C1}/primer_test_results_species.tsv",
     "Specificity check per pair x mismatch setting x species: status, confused with, copies amplified, "
     "mismatches F/R of the best copy."),
    ("2 Off-target", f"{C2}/offtarget.tsv",
     "Off-target check (surface + drinking water + host mitochondria): one row per primer pair. "
     "Bacteria/archaea coverage, chloroplast, mitochondria, 18S, host hits, off-target share, "
     "resolution among targets and among targets + freshwater."),
    ("2 Matrix", f"{C2}/offtarget_matrix.tsv",
     "Off-target check overview: target species x primer pair; resolved / resolved, check / "
     "covered only: targets / freshwater / targets + freshwater / no amplicon."),
    ("2 Species", f"{C2}/offtarget_species.tsv",
     "Off-target check per pair x mismatch setting x target: freshwater organisms sharing its amplicon."),
    ("2 Decoy hits", f"{C2}/offtarget_decoy_hits.tsv",
     "Every freshwater SILVA sequence with the same amplicon as a target (ID, taxonomy, habitat, country)."),
    ("2 Sewage Off-target", f"{C2}/offtarget_with_sewage.tsv", "As '2 Off-target', with sewage/wastewater added."),
    ("2 Sewage Matrix", f"{C2}/offtarget_with_sewage_matrix.tsv", "As '2 Matrix', with sewage/wastewater added."),
    ("2 Sewage Species", f"{C2}/offtarget_with_sewage_species.tsv", "As '2 Species', with sewage/wastewater added."),
    ("2 Sewage Decoy hits", f"{C2}/offtarget_with_sewage_decoy_hits.tsv",
     "As '2 Decoy hits', with sewage/wastewater added."),
]
FONT, BOLD = Font(name="Arial", size=10), Font(name="Arial", size=10, bold=True)
HEAD_FILL = PatternFill("solid", start_color="D9E1F2")
STATUS_FILL = {  # matrix sheets: colour by status
    "resolved": "C6EFCE", "resolved, check": "E2F0D9", "covered only": "FFEB9C",
    "covered only: targets": "FFEB9C", "covered only: freshwater": "F8CBAD",
    "covered only: targets + freshwater": "F4B183", "no amplicon": "D9D9D9"}


def value(x):
    """Numbers as numbers, everything else as text ('5/6', '292 (291-294)', '-' stay text)."""
    try:
        return int(x) if x.lstrip("-").isdigit() else float(x) if x.replace(".", "", 1).lstrip("-").isdigit() else x
    except ValueError:
        return x


def cell(ws, v, font=FONT, fill=None, wrap=False):
    c = WriteOnlyCell(ws, value=v)
    c.font = font
    if isinstance(v, float):
        c.number_format = "0.0"                 # percentages: 4.0 stays "4.0", not "4"
    if fill:
        c.fill = PatternFill("solid", start_color=fill)
    if wrap:
        c.alignment = Alignment(wrap_text=True, vertical="top")
    return c


def add_table(wb, name, path):
    rows = list(csv.reader(open(path, newline=""), delimiter="\t"))
    ws = wb.create_sheet(name)
    ncol = max(len(r) for r in rows)
    for j in range(ncol):                       # column width from the first 2,000 rows
        width = max((len(r[j]) for r in rows[:2000] if j < len(r)), default=8)
        ws.column_dimensions[get_column_letter(j + 1)].width = min(max(width, 8) + 2, 60)
    ws.freeze_panes = "B2" if "Matrix" in name else "A2"
    ws.auto_filter.ref = f"A1:{get_column_letter(ncol)}{len(rows)}"
    ws.append([cell(ws, h, BOLD, "D9E1F2") for h in rows[0]])
    matrix = "Matrix" in name
    for r in rows[1:]:
        ws.append([cell(ws, value(v), BOLD if (matrix and j == 0) else FONT,
                        STATUS_FILL.get(v) if matrix and j > 0 else None) for j, v in enumerate(r)])
    return len(rows) - 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="results/all_results.xlsx")
    ap.add_argument("--no-decoy-hits", action="store_true", help="leave out the two large decoy-hit sheets")
    a = ap.parse_args()

    wb = Workbook(write_only=True)
    ov = wb.create_sheet("Overview")
    ov.column_dimensions["A"].width, ov.column_dimensions["B"].width = 22, 55
    ov.column_dimensions["C"].width, ov.column_dimensions["D"].width = 10, 100
    ov.append([cell(ov, "In silico 16S primer-pair test: all results", Font(name="Arial", size=14, bold=True))])
    ov.append([cell(ov, "One sheet per result file. Column explanations: README.md of the project.")])
    ov.append([])
    ov.append([cell(ov, h, BOLD, "D9E1F2") for h in ("Sheet", "Source file", "Rows", "Content")])
    done = []
    for name, path, desc in SHEETS:
        if a.no_decoy_hits and "Decoy" in name:
            continue
        if not os.path.exists(path):
            print(f"missing, skipped: {path} (run steps 3 and 5 first)")
            continue
        done.append((name, path, desc))
    counts = {}
    for name, path, desc in done:
        n = sum(1 for _ in open(path)) - 1          # data rows (without header)
        ov.append([cell(ov, name, BOLD), cell(ov, path), cell(ov, n), cell(ov, desc, wrap=True)])
    # settings used
    ov.append([])
    ov.append([cell(ov, "Settings used", BOLD, "D9E1F2"), cell(ov, "", BOLD, "D9E1F2")])
    for chap, folder in (("Specificity check", C1), ("Off-target check", C2)):
        f = os.path.join(folder, "settings_used.txt")
        if os.path.exists(f):
            for line in open(f):
                if "=" in line:
                    k, _, v = line.partition("=")
                    ov.append([cell(ov, chap), cell(ov, f"{k.strip()} = {v.strip()}")])
    for name, path, desc in done:
        counts[name] = add_table(wb, name, path)
        print(f"{name:<22} {counts[name]:>8,} rows  <- {path}")
    wb.save(a.out)
    print(f"written: {a.out} ({os.path.getsize(a.out) / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
