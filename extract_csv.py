"""Transcribe the published values from the paper's source-data workbook into CSV files.

Needs `openpyxl` and the workbook `sources/41467_2025_65358_MOESM7_ESM.xlsx` (Nature
Communications supplementary file, "Source data"). Not needed to run replay.py or checks.py:
the CSV files written here are committed. Values are written with repr(), so every stored
digit survives. `sheet_row` is the row number in the workbook.
"""
import csv
from pathlib import Path

import openpyxl

HERE = Path(__file__).resolve().parent
XLSX = HERE / "sources" / "41467_2025_65358_MOESM7_ESM.xlsx"
NAME = HERE.name

wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)


def sheet(name):
    rows = [list(r) for r in wb[name].iter_rows(values_only=True)]
    width = max(len(r) for r in rows)
    return [r + [None] * (width - len(r)) for r in rows]


def fmt(v):
    return "" if v is None else (repr(v) if isinstance(v, (int, float)) else str(v))


# --- the trace matrices: one row per time point, one column per focus (Rep1..RepN) -------------
# (sheet, header row, first data row, last data row, time column, n traces, mean column, sd column,
#  label of the mean column, label of the SD column, output file); all 1-based rows, 0-based columns
TRACES = [
    ("Figure 1d", 60, 61, 600, 11, 932, 944, 945, "Normalized Intensity (Stationary Phase)",
     "St. Deviation Norm. Intensity (Stat.)", "traces_fig1d_stationary.csv"),
    ("Figure 1d", 604, 605, 618, 11, 427, 439, 440, "Normalized Intensity (Exponential Phase)",
     "St. Deviation Norm. Intensity (Exp)", "traces_fig1d_exponential.csv"),
    ("Figure 2b", 88, 89, 488, 15, 347, 363, 364, "Normalized Intensity (CCCP)",
     "St. Deviation (CCCP)", "traces_fig2b_cccp.csv"),
    ("Figure 2b", 492, 493, 601, 15, 308, 324, 325, "Normalized Intensity (Puromycin)",
     "St. Deviation (Puromycin)", "traces_fig2b_puromycin.csv"),
    ("Figure 2b", 605, 606, 615, 15, 241, 257, 258, "Normalized Intensity (CCCP+Chlor)",
     "St. Deviation (CCCP+Chlor)", "traces_fig2b_cccp_chlor.csv"),
]
for sh, hdr, r0, r1, tc, n, mc, sc, mlab, slab, out in TRACES:
    R = sheet(sh)
    assert R[hdr - 1][tc + 1] == "Rep1" and R[hdr - 1][tc + n] == f"Rep{n}", (sh, hdr)
    with open(HERE / out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["sheet_row", "Time (s)"] + [f"Rep{i}" for i in range(1, n + 1)] + [mlab, slab])
        for r in range(r0, r1 + 1):
            row = R[r - 1]
            w.writerow([r, fmt(row[tc])] + [fmt(row[tc + 1 + i]) for i in range(n)]
                       + [fmt(row[mc]), fmt(row[sc])])
    print(out, r1 - r0 + 1, "rows")

# --- the small sheets, in long form ------------------------------------------------------------
SMALL = ["Figure 3a", "Figure 3b", "Supp Fig 11", "Supp Fig 15", "Supp Fig 1a", "Supp Fig 2"]
with open(HERE / f"{NAME}.csv", "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["sheet", "sheet_row", "column", "value"])
    for sh in SMALL:
        R = sheet(sh)
        heads = {j: h for j, h in enumerate(R[0]) if h is not None}
        for i, row in enumerate(R[1:], start=2):
            for j, v in enumerate(row):
                if v is None:
                    continue
                if j in heads:
                    w.writerow([sh, i, heads[j], fmt(v)])
                else:   # unlabelled cell (a second p-value, a mean/SD row label): keep it, by column letter
                    w.writerow([sh, i, f"(col {openpyxl.utils.get_column_letter(j + 1)})", fmt(v)])
    print(f"{NAME}.csv written")
