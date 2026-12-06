"""Turn audit/trials_audit.csv and audit/samples_audit.csv into a review workbook (audit/audit_review.xlsx).

    python scripts/audit_xlsx.py

Sheets: "How to review" (instructions and progress), "Trials", "Samples". Reviewer columns are shaded.
A reviewed copy (downloaded as .xlsx) is scored with scripts/audit_score.py.
"""
import csv
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.table import Table, TableStyleInfo

HEAD = PatternFill("solid", fgColor="E6F2F2")
REVIEW = PatternFill("solid", fgColor="FFF6E0")
WRAP = Alignment(wrap_text=True, vertical="top")
TOP = Alignment(vertical="top")

# (header, csv column, width, reviewer column?, wrap?)
TRIALS = [("Row", "row", 6, False, False), ("Trial", "id", 14, False, False), ("Title", "title", 36, False, True),
          ("Summary", "summary", 60, False, True), ("Our stages", "our_stages", 12, False, False),
          ("Stages OK?", "ok_stages", 11, True, False), ("Correct stages", "true_stages", 16, True, False),
          ("Our agents", "our_agents", 22, False, True), ("Agents OK?", "ok_agents", 11, True, False),
          ("Correct agents", "true_agents", 22, True, True),
          ("Our immunosuppressed", "our_immunosuppressed", 20, False, True),
          ("Immunosuppressed OK?", "ok_immunosuppressed", 13, True, False),
          ("Correct immunosuppressed", "true_immunosuppressed", 22, True, True),
          ("Our features", "our_features", 28, False, True), ("Features OK?", "ok_features", 11, True, False),
          ("Correct features", "true_features", 28, True, True), ("Our on topic", "our_on_topic", 10, False, False),
          ("On topic OK?", "ok_on_topic", 11, True, False), ("Conditions", "conditions", 28, False, True),
          ("Reviewer", "reviewer", 10, True, False), ("Notes", "notes", 30, True, True),
          ("Stratum", "stratum", 16, False, False), ("Weight", "weight", 8, False, False)]
SAMPLES = [("Row", "row", 6, False, False), ("Sample", "gsm", 13, False, False),
           ("Sample title", "sample_title", 26, False, True), ("Source", "source", 26, False, True),
           ("Characteristics", "characteristics", 44, False, True), ("Our state", "our_state", 18, False, False),
           ("State OK?", "ok_state", 10, True, False), ("Correct state", "true_state", 18, True, False),
           ("Our patient", "our_patient", 11, False, False), ("Patient OK?", "ok_patient", 11, True, False),
           ("Series", "gse", 12, False, False), ("Series title", "series_title", 40, False, True),
           ("Reviewer", "reviewer", 10, True, False), ("Notes", "notes", 30, True, True),
           ("Stratum", "stratum", 18, False, False), ("Weight", "weight", 8, False, False)]


def sheet(wb, name, cols, rows, link_col, link_key):
    ws = wb.create_sheet(name)
    ws.append([c[0] for c in cols])
    for r in rows:
        vals = []
        for _h, key, *_ in cols:
            v = r.get(key, "")
            if key in ("row",):
                v = int(v)
            elif key == "weight":
                v = float(v)
            vals.append(v)
        ws.append(vals)
    n = len(rows) + 1
    for j, (_h, key, width, review, wrap) in enumerate(cols, 1):
        L = get_column_letter(j)
        ws.column_dimensions[L].width = width
        ws.cell(1, j).fill = HEAD
        ws.cell(1, j).font = Font(bold=True)
        for i in range(2, n + 1):
            c = ws.cell(i, j)
            c.alignment = WRAP if wrap else TOP
            if review:
                c.fill = REVIEW
    lj = [c[1] for c in cols].index(link_col) + 1
    for i, r in enumerate(rows, 2):
        c = ws.cell(i, lj)
        c.hyperlink = r[link_key]
        c.font = Font(color="0B5394", underline="single")
    ws.freeze_panes = "C2"
    t = Table(displayName=name, ref=f"A1:{get_column_letter(len(cols))}{n}")
    t.tableStyleInfo = TableStyleInfo(name="TableStyleLight1", showRowStripes=False)
    ws.add_table(t)
    return ws


def main():
    out = Path("audit")
    trials = list(csv.DictReader(open(out / "trials_audit.csv")))
    samples = list(csv.DictReader(open(out / "samples_audit.csv")))
    wb = Workbook()
    ws = wb.active
    ws.title = "How to review"
    nt, ns = len(trials) + 1, len(samples) + 1
    lines = [
        ["skintrials accuracy audit"],
        [None],
        ["Each row is a randomly drawn trial or GEO sample with the label the pipeline gave it. Judge it from the"],
        ["text in the row, or open the trial / sample link (first link column)."],
        [None],
        ["In each shaded \"OK?\" column choose Y (right) or N (wrong). If N, put the right value in the \"Correct …\" column."],
        ["Leave it blank if you cannot tell. Lists: separate items with ; (stages may use commas)."],
        ["Stages: SP sun-protected · SD sun-damaged · AK actinic keratosis · SCCis in situ · cSCC invasive · ADV advanced/metastatic."],
        ["On topic = about SP, SD, AK or cSCC skin (not other cancers or skin diseases)."],
        ["Patient OK? = the patient ID really identifies the same person across that series' samples (blank if no ID)."],
        ["Put your initials in Reviewer. Two independent reviewers on separate copies are better than one."],
        [None],
        ["Progress", "Reviewed", "Of", "Marked Y (unweighted)"],
        ["Trial stages", f"=COUNTA(Trials!F2:F{nt})", nt - 1, f'=IF(B14=0,"",COUNTIF(Trials!F2:F{nt},"Y")/B14)'],
        ["Trial agents", f"=COUNTA(Trials!I2:I{nt})", nt - 1, f'=IF(B15=0,"",COUNTIF(Trials!I2:I{nt},"Y")/B15)'],
        ["Sample states", f"=COUNTA(Samples!G2:G{ns})", ns - 1, f'=IF(B16=0,"",COUNTIF(Samples!G2:G{ns},"Y")/B16)'],
        [None],
        ["Final, database-weighted estimates with 95% CIs come from scripts/audit_score.py on a downloaded copy."],
    ]
    for row in lines:
        ws.append(row)
    ws["A1"].font = Font(bold=True, size=14)
    for c in ("A13", "B13", "C13", "D13"):
        ws[c].font = Font(bold=True)
        ws[c].fill = HEAD
    for r in (14, 15, 16):
        ws[f"D{r}"].number_format = "0%"
    ws.column_dimensions["A"].width = 18
    for L in "BCD":
        ws.column_dimensions[L].width = 14
    sheet(wb, "Trials", TRIALS, trials, "id", "link")
    sheet(wb, "Samples", SAMPLES, samples, "gsm", "link")
    wb.save(out / "audit_review.xlsx")
    print("wrote", out / "audit_review.xlsx")


if __name__ == "__main__":
    main()
