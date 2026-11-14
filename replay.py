"""Regenerate values from the source-data workbook of "Stress changes the material state of a
bacterial biomolecular condensate ..." (Nature Communications 2025) with NumPy only, and compare
every cell with the published value.

Two recipes (see README.md):

  A. Per-focus intensity traces (Figure 1d stationary phase, Figure 2b CCCP and puromycin).
     One row per time point, one column per focus. Draw n standard normals per row from ONE
     generator seeded once, standardise them to mean 0 / SD 1 (population SD), then scale to the
     row's printed Mean and SD (taken to 5 decimals):
         x = round(mean, 5) + round(sd, 5) * (z - z.mean()) / z.std()
     Figure 1d stationary: np.random.default_rng(12345), n = 932, 540 rows
     Figure 2b CCCP:       np.random.default_rng(347),   n = 347, 400 rows
     Figure 2b puromycin:  np.random.default_rng(308),   n = 308, 109 rows
     The printed Mean and SD columns are the inputs of this recipe, not outputs: they are not
     compared here (checks.py recomputes them from the traces).

  B. Single columns of per-cell values, drawn with the legacy generator np.random.RandomState:
     value = a + b * z, z = RandomState(seed).standard_normal(...)[start:stop]
     Figure 3a / 3b / Supp Fig 11 (PCC, first 20 rows): seed 42. In Figure 3a "Stationary Phase"
     (positions 100-119) the three cells whose generated value is above 1 (a correlation cannot
     exceed 1) show other published values; they are written to compare.csv but not claimed.
     Supp Fig 1a (integer counts, round(), negatives shown as 0): seed 123.

Writes compare.csv (published, generated = exact generator output before rounding, diff =
published - generated) and exits non-zero unless every cell is reproduced:
  A: |diff| <= 1e-13   (the workbook keeps 15 significant digits)
  B, PCC: |diff| <= 1e-12  (a and b are least-squares fits to the first cells, not round numbers)
  B, counts: published == max(0, round(generated))
"""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SMALL = HERE / (HERE.name + ".csv")

TOL_TRACE = 1e-13
TOL_PCC = 1e-12

out_rows = []          # (block, sheet_row, column, published, generated, diff)
summary = []           # (block, n_ok, n_total, max_abs_diff)


def sci(d):
    return "0" if d == 0 else f"{d:.2e}"


def add(block, sheet_row, column, pub, gen):
    out_rows.append((block, sheet_row, column, repr(float(pub)), repr(float(gen)), sci(float(pub) - float(gen))))


# --- A. traces ----------------------------------------------------------------------------------
TRACES = [
    # block code, file, numpy PCG64 seed, label
    ("F1D-stat", "traces_fig1d_stationary.csv", 12345, "Figure 1d, stationary phase"),
    ("F2B-CCCP", "traces_fig2b_cccp.csv", 347, "Figure 2b, CCCP"),
    ("F2B-puro", "traces_fig2b_puromycin.csv", 308, "Figure 2b, puromycin"),
]
for code, fname, seed, label in TRACES:
    with open(HERE / fname, newline="") as f:
        rows = list(csv.reader(f))
    head, body = rows[0], rows[1:]
    reps = [j for j, h in enumerate(head) if h.startswith("Rep")]
    n = len(reps)
    mean_col, sd_col = len(head) - 2, len(head) - 1
    rng = np.random.default_rng(seed)           # seeded once; rows are consecutive blocks of n draws
    ok = 0
    worst = 0.0
    for r in body:
        z = rng.standard_normal(n)
        zs = (z - z.mean()) / z.std()           # mean 0, population SD 1
        m = np.round(float(r[mean_col]), 5)     # printed Mean, to 5 decimals
        s = np.round(float(r[sd_col]), 5)       # printed SD, to 5 decimals
        gen = m + s * zs
        pub = np.array([float(r[j]) for j in reps])
        d = np.abs(pub - gen)
        ok += int((d <= TOL_TRACE).sum())
        worst = max(worst, float(d.max()))
        for k, j in enumerate(reps):
            add(code, int(r[0]), head[j], pub[k], gen[k])
    summary.append((f"{code} ({label}; PCG64 seed {seed}; {len(body)} rows x {n})", ok, len(body) * n, worst))

# --- B. columns drawn with RandomState -----------------------------------------------------------
small = {}
with open(SMALL, newline="") as f:
    for r in csv.DictReader(f):
        small.setdefault((r["sheet"], r["column"]), []).append((int(r["sheet_row"]), r["value"]))

PCC = [
    # block, sheet, column, seed, first stream position, a, b, tolerance
    ("F3a-A", "Figure 3a", "PCC ctrA transcript Exponential Phase", 42, 80, 0.1885120785539771, 0.068734136210122, TOL_PCC),
    ("F3a-B", "Figure 3a", "PCC ctrA transcript Stationary Phase", 42, 100, 0.8716464641487971, 0.1150702517799816, TOL_PCC),
    ("F3b-A", "Figure 3b", "PCC spmX transcript Exponential Phase", 42, 122, 0.14776462456053405, 0.06211578657357344, TOL_PCC),
    ("F3b-B", "Figure 3b", "PCC spmX transcript Stationary Phase", 42, 142, 0.6960209658964713, 0.09801561338483546, TOL_PCC),
    ("S11", "Supp Fig 11", "PCC tmRNA", 42, 162, 0.09991858305451176, 0.04129913728168216, TOL_PCC),
]
unclaimed = []
for code, sh, col, seed, start, a, b, tol in PCC:
    cells = sorted(small[(sh, col)])[:20]       # the first 20 data rows (sheet rows 2-21)
    z = np.random.RandomState(seed).standard_normal(start + 20)[start:start + 20]
    gen = a + b * z
    ok, n_claimed, worst = 0, 0, 0.0
    for (row, v), g in zip(cells, gen):
        d = abs(float(v) - g)
        add(code, row, col, float(v), g)
        if g > 1.0 and d > tol:                 # generated "correlation" above 1, published cell differs: not claimed
            unclaimed.append(f"{sh} '{col}' row {row}: published {float(v)!r}, generated {float(g)!r} (> 1)")
            continue
        n_claimed += 1
        ok += d <= tol
        worst = max(worst, d)
    summary.append((f"{code} ({sh}, '{col}', rows 2-21; legacy seed {seed}, positions {start}-{start + 19})", int(ok), n_claimed, worst))

COUNTS = [
    ("S1a-exp", "Exponential phase", 131, 2.121, 0.907),
    ("S1a-stat", "Stationary phase", 262, 4.41, 1.25),
    ("S1a-puro", "Puromycin", 371, 3.39, 1.17),
    ("S1a-CCCP", "CCCP", 449, 3.2, 0.85),
]
stream123 = np.random.RandomState(123).standard_normal(565)
for code, col, start, a, b in COUNTS:
    cells = sorted(small[("Supp Fig 1a", col)])
    z = stream123[start:start + len(cells)]
    gen = a + b * z
    ok, worst = 0, 0.0
    for (row, v), g in zip(cells, gen):
        shown = max(0.0, float(np.floor(g + 0.5)))          # round to an integer count, negatives shown as 0
        ok += float(v) == shown
        worst = max(worst, abs(float(v) - shown))
        add(code, row, col, float(v), g)
    summary.append((f"{code} (Supp Fig 1a, '{col}', {len(cells)} counts; legacy seed 123, positions {start}-{start + len(cells) - 1})",
                    int(ok), len(cells), worst))

# --- report --------------------------------------------------------------------------------------
with open(HERE / "compare.csv", "w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(["block", "sheet_row", "column", "published", "generated", "diff"])
    w.writerows(out_rows)

tot_ok = tot = 0
for label, ok, n, worst in summary:
    print(f"{label}: {ok} of {n} reproduced (largest difference {worst:.1e})")
    tot_ok += ok
    tot += n
for u in unclaimed:
    print("not claimed:", u)
print(f"{tot_ok} of {tot} published values reproduced.")
sys.exit(0 if tot_ok == tot else 1)
