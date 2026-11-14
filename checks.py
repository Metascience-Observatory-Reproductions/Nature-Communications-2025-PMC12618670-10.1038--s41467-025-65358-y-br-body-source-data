"""Consistency checks on the published values that need no generator, plus the negative results
(columns and rows that no generator reproduces). Reads only the CSV files in this folder.

Run:  python checks.py
"""
import csv
import re
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
SMALL = HERE / (HERE.name + ".csv")


def load_traces(fname):
    with open(HERE / fname, newline="") as f:
        rows = list(csv.reader(f))
    head, body = rows[0], rows[1:]
    reps = [j for j, h in enumerate(head) if h.startswith("Rep")]
    X = np.array([[float(r[j]) if r[j] != "" else np.nan for j in reps] for r in body])
    mean = np.array([float(r[-2]) for r in body])
    sd = np.array([float(r[-1]) for r in body])
    time = np.array([float(r[1]) for r in body])
    return X, mean, sd, time


small = {}
with open(SMALL, newline="") as f:
    for r in csv.DictReader(f):
        small.setdefault((r["sheet"], r["column"]), []).append((int(r["sheet_row"]), r["value"]))


def col(sheet, name, lo=2, hi=None):
    return np.array([float(v) for row, v in sorted(small[(sheet, name)]) if row >= lo and (hi is None or row <= hi)])


GEN = {"Figure 1d stationary (seed 12345)": "traces_fig1d_stationary.csv",
       "Figure 2b CCCP (seed 347)": "traces_fig2b_cccp.csv",
       "Figure 2b puromycin (seed 308)": "traces_fig2b_puromycin.csv"}
OTHER = {"Figure 1d exponential": "traces_fig1d_exponential.csv",
         "Figure 2b CCCP+chloramphenicol": "traces_fig2b_cccp_chlor.csv"}
T = {k: load_traces(v) for k, v in {**GEN, **OTHER}.items()}

print("1. Printed Mean and SD columns versus the traces beside them (population SD, n in the denominator)")
for k, (X, m, s, t) in T.items():
    full = (~np.isnan(X)).sum(1) >= 2
    dm = np.abs(np.nanmean(X, 1) - m)[full]
    ds = np.abs(np.nanstd(X, 1) - s)[full]
    print(f"   {k}: {full.sum()} rows; max |mean(traces) - printed Mean| = {dm.max():.1e}; "
          f"max |SD(traces) - printed SD| = {ds.max():.1e}")

print("2. Are the printed Mean and SD round to 5 decimals? (|x - round(x, 5)| < 1e-13)")
for k, (X, m, s, t) in T.items():
    n5m = int((np.abs(m - np.round(m, 5)) < 1e-13).sum())
    n5s = int((np.abs(s - np.round(s, 5)) < 1e-13).sum())
    print(f"   {k}: Mean {n5m} of {len(m)} rows, SD {n5s} of {len(s)} rows")

print("3. Number of filled trace cells per row (the paper's legend gives N foci per condition)")
for k, (X, m, s, t) in T.items():
    cnt = (~np.isnan(X)).sum(1)
    print(f"   {k}: first row {cnt[0]}, last row {cnt[-1]}, min {cnt.min()}, max {cnt.max()} (of {X.shape[1]} columns)")

print("4. Shape of each row: sample skewness and excess kurtosis (rows with at least 200 values)")
for k, (X, m, s, t) in T.items():
    sk, ku = [], []
    for row in X:
        v = row[~np.isnan(row)]
        if len(v) >= 200:
            sk.append(stats.skew(v))
            ku.append(stats.kurtosis(v))
    n = X.shape[1]
    print(f"   {k}: {len(sk)} rows; mean skew {np.mean(sk):+.3f}, SD of skew {np.std(sk):.3f}; "
          f"mean excess kurtosis {np.mean(ku):+.3f}, SD {np.std(ku):.3f} "
          f"(a normal sample of {n} gives SD about {np.sqrt(6 / n):.3f} and {np.sqrt(24 / n):.3f})")

print("5. Mean at the first time point (the traces are 'normalized')")
for k, (X, m, s, t) in T.items():
    print(f"   {k}: first-row Mean {float(m[0])!r}, SD {float(s[0])!r}; first Time {float(t[0])}")

# ---- PCC sheets ---------------------------------------------------------------------------------
print("6. Figure 3a, 3b, Supp Fig 11, Supp Fig 15: summary rows and the paper's statistics")
rows_ = {}
for sh, names in [("Figure 3a", ["PCC ctrA transcript Exponential Phase", "PCC ctrA transcript Stationary Phase"]),
                  ("Figure 3b", ["PCC spmX transcript Exponential Phase", "PCC spmX transcript Stationary Phase"]),
                  ("Supp Fig 11", ["PCC tmRNA"]),
                  ("Supp Fig 15", ["PCC +Replenishment 0h", "PCC +Replenishment 3h",
                                   "PCC No Replenishment 0h", "PCC No Replenishment 3h"])]:
    for nm in names:
        v = col(sh, nm, 2, 51)                    # sheet rows 2-51: 50 cells
        mean_row, sd_row = col(sh, nm, 52, 52)[0], col(sh, nm, 53, 53)[0]
        rows_[(sh, nm)] = v
        print(f"   {sh} '{nm}': n={len(v)}, mean {v.mean():.4f}, SD(n) {v.std():.4f}, SD(n-1) {v.std(ddof=1):.4f}; "
              f"row 52 = {mean_row:.4f} (equal to mean: {abs(mean_row - v.mean()) < 1e-12}), "
              f"row 53 = {sd_row:.4f} (equal to SD(n): {abs(sd_row - v.std()) < 1e-12})")

print("7. Welch t-test p-values: the sheets and the paper (Fig. 3 legend) versus recomputed from the 50 cells per column")
for sh, a, b, paper in [("Figure 3a", "PCC ctrA transcript Exponential Phase", "PCC ctrA transcript Stationary Phase", "8.58e-39"),
                        ("Figure 3b", "PCC spmX transcript Exponential Phase", "PCC spmX transcript Stationary Phase", "2.19e-44")]:
    p_sheet = float(dict(small[(sh, "Two-tailed Welch's t-test (p-values)")])[2])
    p = stats.ttest_ind(rows_[(sh, a)], rows_[(sh, b)], equal_var=False).pvalue
    print(f"   {sh}: sheet p = {p_sheet:.3g}; paper legend p = {paper}; recomputed from sheet rows 2-51 p = {p:.3g}")

print("8. Numbers quoted in the Results text versus the sheets (mean and SD(n) of rows 2-51)")
tm = rows_[("Supp Fig 11", "PCC tmRNA")]
print(f"   text: tmRNA PCC = 0.13 +/- 0.04 (Supplementary Fig. 11); sheet: {tm.mean():.3f} +/- {tm.std():.3f}")
r3 = rows_[("Supp Fig 15", "PCC +Replenishment 3h")]
r3n = rows_[("Supp Fig 15", "PCC No Replenishment 3h")]
e3 = rows_[("Figure 3b", "PCC spmX transcript Exponential Phase")]
print(f"   text: spmX after 3 h 0.22 +/- 0.05 vs 0.25 +/- 0.04 in Fig. 3b; sheets: Supp Fig 15 '+Replenishment 3h' "
      f"{r3.mean():.3f} +/- {r3.std():.3f}, 'No Replenishment 3h' {r3n.mean():.3f} +/- {r3n.std():.3f}; "
      f"Figure 3b exponential {e3.mean():.3f} +/- {e3.std():.3f}")

print("9. Significant digits stored in the PCC cells (sheet rows 2-51 of Figure 3a, 3b, Supp Fig 11, Supp Fig 15)")
ndig = []
for (sh, nm), cells in sorted(small.items()):
    if not sh.startswith(("Figure 3", "Supp Fig 11", "Supp Fig 15")) or "p-value" in nm:
        continue
    for row, v in sorted(cells):
        if row > 51:
            continue
        ndig.append((len(re.sub(r"^0\.0*", "", v).replace(".", "").rstrip("0")), sh, row, nm, v))
ndig.sort()
print(f"   {len(ndig)} cells; fewest digits first:")
for d, sh, row, nm, v in ndig[:4]:
    print(f"   {sh} row {row} '{nm}': {v}  ({d} significant digits)")
print(f"   cells with 15 or more digits: {sum(d >= 15 for d, *_ in ndig)} of {len(ndig)}; cells with 12 or fewer: {sum(d <= 12 for d, *_ in ndig)}")

print("10. Supp Fig 1a (integer counts): Welch p-values on the four reproduced columns and two others")
names = ["Exponential phase", "Stationary phase", "Puromycin", "CCCP", "CCCP+Chloramphenicol", "Chloramphenicol"]
cols = {n: col("Supp Fig 1a", n, 2) for n in names}
labels = dict(small[("Supp Fig 1a", "Two-tailed Welch's t-test (p-values)")])
pvals = dict(small[("Supp Fig 1a", "(col U)")])
pcol = {labels[r]: float(pvals[r]) for r in sorted(labels) if r in pvals}
key = {"exp-stat": ("Exponential phase", "Stationary phase"), "exp-puro": ("Exponential phase", "Puromycin"),
       "exp-cccp": ("Exponential phase", "CCCP"), "exp-cccp+chlor": ("Exponential phase", "CCCP+Chloramphenicol"),
       "exp-chlor": ("Exponential phase", "Chloramphenicol"), "stat-puro": ("Stationary phase", "Puromycin"),
       "stat-cccp": ("Stationary phase", "CCCP"), "stat-cccp+chlor": ("Stationary phase", "CCCP+Chloramphenicol"),
       "stat-chlor": ("Stationary phase", "Chloramphenicol")}
for lab, p_sheet in pcol.items():
    a, b = key[lab.strip()]
    p = stats.ttest_ind(cols[a], cols[b], equal_var=False).pvalue
    print(f"   {lab.strip()}: sheet {p_sheet:.4g}, recomputed {p:.4g}, relative difference {abs(p - p_sheet) / p_sheet:.1e}")
for n in names:
    v = cols[n]
    print(f"   {n}: n={len(v)}, mean {v.mean():.4f}, SD(n-1) {v.std(ddof=1):.4f}, min {v.min():.0f}, max {v.max():.0f}")

print("11. Supp Fig 2 repeats the Supp Fig 1a columns and adds a mean row and an SD row")
for n in names[:6]:
    a = col("Supp Fig 1a", n, 2)
    b = col("Supp Fig 2", n, 2)
    print(f"   {n}: first {len(a)} cells equal: {np.array_equal(a, b[:len(a)])}; extra rows {b[len(a):].round(4).tolist()}; "
          f"mean/SD(n) of the counts {a.mean():.4f}/{a.std():.4f}")

print("12. The first 20 cells of five PCC columns are a + b*z of the legacy seed-42 stream (a, b fitted by least squares;")
print("    a cell is dropped from the fit while its residual is above 1e-9)")
z42 = np.random.RandomState(42).standard_normal(200)
for sh, nm, start in [("Figure 3a", "PCC ctrA transcript Exponential Phase", 80), ("Figure 3a", "PCC ctrA transcript Stationary Phase", 100),
                      ("Figure 3b", "PCC spmX transcript Exponential Phase", 122), ("Figure 3b", "PCC spmX transcript Stationary Phase", 142),
                      ("Supp Fig 11", "PCC tmRNA", 162)]:
    v = col(sh, nm, 2, 21)
    zz = z42[start:start + 20]
    keep = np.ones(20, bool)
    while True:
        A = np.c_[np.ones(keep.sum()), zz[keep]]
        c = np.linalg.lstsq(A, v[keep], rcond=None)[0]
        res = np.abs(np.c_[np.ones(20), zz] @ c - v)
        if res[keep].max() < 1e-9 or keep.sum() <= 10:
            break
        keep[np.argmax(np.where(keep, res, -1))] = False
    dropped = [(i + 2, float(v[i]), float(c[0] + c[1] * zz[i])) for i in range(20) if res[i] > 1e-9]
    print(f"   {sh} '{nm}': a = {float(c[0])!r}, b = {float(c[1])!r}; {int(keep.sum())} of 20 cells fit, largest residual {res[keep].max():.1e}; "
          f"cells that differ: {[(r, 'published %.4f' % p, 'generated %.4f' % g) for r, p, g in dropped] or 'none'}")

# ---- negative results ---------------------------------------------------------------------------
print("13. Columns and rows that no generator reproduces: best correlation with any window of the first 6,000")
print("    standard-normal draws of seeds 42 and 123 (legacy RandomState and PCG64; the replayed windows reach 1.0)")
streams = {}
for s in (42, 123):
    streams[("legacy", s)] = np.random.RandomState(s).standard_normal(6000)
    streams[("pcg64", s)] = np.random.default_rng(s).standard_normal(6000)


def best_window(v):
    v = np.asarray(v, float)
    n = len(v)
    vz = (v - v.mean()) / v.std()
    best = (0, None, None)
    for k, st in streams.items():
        c = np.convolve(st, vz[::-1], "valid")
        cs, cs2 = np.cumsum(np.r_[0, st]), np.cumsum(np.r_[0, st ** 2])
        m = (cs[n:] - cs[:-n]) / n
        sd = np.sqrt(np.maximum((cs2[n:] - cs2[:-n]) / n - m ** 2, 1e-18))
        r = np.abs(c / n / sd)
        i = int(np.argmax(r))
        if r[i] > best[0]:
            best = (float(r[i]), k, i)
    return best


tests = {
    "Figure 3a 'ctrA Exponential' rows 2-21 (replayed)": rows_[("Figure 3a", "PCC ctrA transcript Exponential Phase")][:20],
    "Figure 3a 'ctrA Exponential' rows 22-51": rows_[("Figure 3a", "PCC ctrA transcript Exponential Phase")][20:],
    "Figure 3a 'ctrA Stationary' rows 22-51": rows_[("Figure 3a", "PCC ctrA transcript Stationary Phase")][20:],
    "Figure 3b 'spmX Exponential' rows 22-51": rows_[("Figure 3b", "PCC spmX transcript Exponential Phase")][20:],
    "Figure 3b 'spmX Stationary' rows 22-51": rows_[("Figure 3b", "PCC spmX transcript Stationary Phase")][20:],
    "Supp Fig 11 'tmRNA' rows 22-51": rows_[("Supp Fig 11", "PCC tmRNA")][20:],
    **{f"Supp Fig 15 '{n}' rows {lab}": rows_[("Supp Fig 15", n)][sl]
       for n in ("PCC +Replenishment 0h", "PCC +Replenishment 3h", "PCC No Replenishment 0h", "PCC No Replenishment 3h")
       for lab, sl in (("2-21", slice(0, 20)), ("22-51", slice(20, 50)))},
    "Supp Fig 1a 'CCCP+Chloramphenicol' (as counts, no rounding)": cols["CCCP+Chloramphenicol"],
    "Supp Fig 1a 'Chloramphenicol' (as counts, no rounding)": cols["Chloramphenicol"],
}
for k, v in tests.items():
    r, g, i = best_window(v)
    print(f"   {k}: {len(v)} values, best |r| = {r:.3f} ({g[0]} seed {g[1]}, offset {i})")

print("14. Rows with no generator found: the CCCP+chloramphenicol and exponential-phase trace blocks")
for k in OTHER:
    X, m, s, t = T[k]
    row0 = X[0][~np.isnan(X[0])]
    best = 0
    for seed in (42, 123, 241, 308, 347, 427, 932, 12345):
        for g in (np.random.default_rng(seed).standard_normal(len(row0)), np.random.RandomState(seed).standard_normal(len(row0))):
            best = max(best, abs(np.corrcoef(g, row0)[0, 1]))
    print(f"   {k}: first row ({len(row0)} values) best |r| with the first draws of seeds 42, 123, 241, 308, 347, 427, 932, 12345: {best:.3f}")
