"""Consistency checks on Supplementary Table S7 that need no random-number generator.

Compares the 114 rows of Table S7 (table_s7.csv) with the summaries the paper prints:
Tables 2 and 3 (group mean +- SD, t), the within-POF Pearson correlations in the Results,
Table 4 (AUC), Supplementary Tables S2 (K-S) and S3 (Pearson / Spearman). Observation 1
also asks which normal(mean, sd) constants are compatible with the printed digits, using
only the seed-42 standard normal draws (no fitting to Tables 2-3).
"""

import csv
from pathlib import Path

import numpy as np
from scipy import stats
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "table_s7.csv", newline="")))
COLS = list(rows[0].keys())[2:]
X = np.array([[float(r[c]) for c in COLS] for r in rows])
POF, CTL = X[:62], X[62:]
SHORT = ["Lactobacillus", "Bifidobacterium", "Enterococcus", "E. coli", "gmGUS",
         "AMH", "FSH", "LH", "E2"]
IDX = dict(zip(SHORT, range(9)))

# Tables 2 and 3 of the article: POF mean, SD; control mean, SD; t-value
PAPER = {
    "Lactobacillus":   (8.27, 0.95, 10.24, 1.24, 9.597),
    "Bifidobacterium": (8.18, 0.89, 10.17, 1.21, 10.099),
    "Enterococcus":    (9.15, 1.15, 8.79, 1.02, 1.752),
    "E. coli":         (10.26, 1.58, 9.79, 1.27, 1.727),
    "gmGUS":           (481.82, 34.91, 1742.17, 141.65, 46.732),
    "AMH":             (2.38, 0.44, 12.73, 2.91, 27.654),
    "FSH":             (73.72, 10.28, 6.28, 1.23, 46.993),
    "LH":              (42.84, 5.38, 4.16, 0.85, 51.275),
    "E2":              (45.28, 6.27, 179.13, 28.64, 35.819),
}
# Constants of replay.py, for observation 1
REPLAY = {
    "Lactobacillus": ((8.3, 0.9), (10.2, 1.2)), "Bifidobacterium": ((8.2, 0.9), (10.1, 1.2)),
    "Enterococcus": ((9.1, 1.1), (8.8, 1.0)), "E. coli": ((10.3, 1.6), (9.8, 1.3)),
    "gmGUS": ((482, 35), (1742, 142)), "AMH": ((2.4, 0.4), (12.7, 2.9)),
    "FSH": ((73.7, 10.3), (6.3, 1.2)), "LH": ((42.8, 5.4), (4.2, 0.9)),
    "E2": ((45.3, 6.3), (179.1, 28.6)),
}


def ms(v):
    return f"{v.mean():.2f} ± {v.std(ddof=1):.2f}"


def obs(n, title):
    print(f"\n{n}. {title}")


# ---------------------------------------------------------------------------
obs(1, "Which normal(mean, sd) constants reproduce each block? (exact intervals, linear program)")
print("   Seed-42 standard normal draws z; a block is reproduced when |round(m + s*z, 2) - printed|"
      " <= 0.005 for every row.")
print("   Allowed m and s intervals; Tables 2-3 value; replay.py constant.")
z_all = np.random.RandomState(42).standard_normal(1026)
pos = 0
n_table_inside = n_blocks = 0
for name in SHORT:
    j = IDX[name]
    for g, (vals, n) in enumerate([(POF[:, j], 62), (CTL[:, j], 52)]):
        z = z_all[pos:pos + n]
        pos += n
        tol = 0.005 - 1e-9
        A = np.vstack([np.c_[np.ones(n), z], -np.c_[np.ones(n), z]])
        b = np.r_[vals + tol, -(vals - tol)]
        lo_hi = []
        for k in range(2):
            c = np.zeros(2)
            c[k] = 1
            lo = linprog(c, A_ub=A, b_ub=b, bounds=[(None, None)] * 2).x[k]
            hi = linprog(-c, A_ub=A, b_ub=b, bounds=[(None, None)] * 2).x[k]
            lo_hi.append((lo, hi))
        (mlo, mhi), (slo, shi) = lo_hi
        pm, ps = PAPER[name][2 * g], PAPER[name][2 * g + 1]
        rm, rs = REPLAY[name][g]
        t_in = mlo <= pm <= mhi and slo <= ps <= shi
        r_in = mlo <= rm <= mhi and slo <= rs <= shi
        n_table_inside += t_in
        n_blocks += 1
        grp = "POF" if g == 0 else "Control"
        print(f"   {name:15s} {grp:7s} m in [{mlo:.4f}, {mhi:.4f}]  s in [{slo:.4f}, {shi:.4f}]"
              f"  | Tables 2-3: {pm} ± {ps} {'inside' if t_in else 'outside'}"
              f"  | replay.py: {rm}, {rs} {'inside' if r_in else 'OUTSIDE'}")
print(f"   Tables 2-3 mean and SD inside the allowed intervals: {n_table_inside} of {n_blocks} blocks;"
      " every replay.py constant is inside.")

# ---------------------------------------------------------------------------
obs(2, "Tables 2 and 3 vs the same statistics recomputed from Table S7")
print("   variable          POF: paper | S7            Control: paper | S7          t: paper | S7 (Student, |t|) | S7 p")
n_mean_match = 0
for name in SHORT:
    j = IDX[name]
    pm, ps, cm, cs, tp = PAPER[name]
    t = stats.ttest_ind(POF[:, j], CTL[:, j])
    same = (round(POF[:, j].mean(), 2) == pm) + (round(CTL[:, j].mean(), 2) == cm)
    n_mean_match += same
    print(f"   {name:15s} {pm} ± {ps} | {ms(POF[:, j]):16s} {cm} ± {cs} | {ms(CTL[:, j]):18s}"
          f" {tp} | {abs(t.statistic):.3f}   p = {t.pvalue:.2g}")
print(f"   Group means printed in Tables 2-3 that equal the S7 mean to 2 decimals: {n_mean_match} of 18.")
j1, j2 = IDX["Enterococcus"], IDX["E. coli"]
print(f"   Enterococcus: paper t = 1.752, P = 0.083; S7 gives P = "
      f"{stats.ttest_ind(POF[:, j1], CTL[:, j1]).pvalue:.3f}. E. coli: paper t = 1.727, P = 0.087; "
      f"S7 gives P = {stats.ttest_ind(POF[:, j2], CTL[:, j2]).pvalue:.3f}.")

# ---------------------------------------------------------------------------
obs(3, "Within-POF Pearson correlations printed in the Results vs Table S7 (n = 62)")
TEXT_R = {
    ("Lactobacillus", "AMH"): -0.323, ("Lactobacillus", "E2"): -0.402,
    ("Lactobacillus", "FSH"): 0.365, ("Lactobacillus", "LH"): 0.411,
    ("Bifidobacterium", "AMH"): -0.321, ("Bifidobacterium", "E2"): -0.362,
    ("Bifidobacterium", "FSH"): 0.431, ("Bifidobacterium", "LH"): 0.353,
    ("gmGUS", "AMH"): -0.402, ("gmGUS", "FSH"): -0.423,
    ("gmGUS", "LH"): -0.392, ("gmGUS", "E2"): 0.374,
}
n_sig = n_sign = 0
for (a, b), r_paper in TEXT_R.items():
    r, p = stats.pearsonr(POF[:, IDX[a]], POF[:, IDX[b]])
    n_sig += p < 0.05
    n_sign += np.sign(r) == np.sign(r_paper)
    print(f"   {a:15s} vs {b:3s}: paper r = {r_paper:+.3f}   S7 r = {r:+.3f} (p = {p:.3f})")
print(f"   Of the 12 correlations the paper reports as significant, S7 gives p < 0.05 for {n_sig}"
      f" and the same sign for {n_sign}.")
rmax = max(abs(stats.pearsonr(POF[:, i], POF[:, k])[0]) for i in range(5) for k in range(5, 9))
print(f"   Largest |r| between any of the 5 gut variables and any of the 4 hormones in the POF rows: {rmax:.3f}")

# ---------------------------------------------------------------------------
obs(4, "Supplementary Table S3 (Pearson / Spearman, group not stated) vs Table S7")
S3 = [("gmGUS", "FSH", 0.42, 0.45), ("gmGUS", "E2", -0.37, -0.35),
      ("Lactobacillus", "FSH", -0.18, -0.20), ("Bifidobacterium", "E2", 0.22, 0.24),
      ("Enterococcus", "FSH", 0.40, 0.42), ("E. coli", "E2", -0.33, -0.30)]
for a, b, rp, sp in S3:
    i, k = IDX[a], IDX[b]
    r1 = stats.pearsonr(POF[:, i], POF[:, k])[0]
    s1 = stats.spearmanr(POF[:, i], POF[:, k])[0]
    r2 = stats.pearsonr(X[:, i], X[:, k])[0]
    s2 = stats.spearmanr(X[:, i], X[:, k])[0]
    print(f"   {a:15s} vs {b:3s}: paper {rp:+.2f} / {sp:+.2f}   S7 POF rows {r1:+.2f} / {s1:+.2f}"
          f"   S7 all 114 rows {r2:+.2f} / {s2:+.2f}")
print("   Table S3's gmGUS vs FSH (+0.42) also has the opposite sign to the Results text (-0.423).")

# ---------------------------------------------------------------------------
obs(5, "Table 4 (ROC AUC, POF vs control) vs Table S7")
y = np.r_[np.ones(62), np.zeros(52)]
for name, auc_paper in [("Lactobacillus", 0.773), ("Bifidobacterium", 0.758), ("gmGUS", 0.770)]:
    v = X[:, IDX[name]]
    u = stats.mannwhitneyu(-v[:62], -v[62:]).statistic   # lower value predicts POF
    auc = u / (62 * 52)
    print(f"   {name:15s}: paper AUC = {auc_paper}   S7 AUC = {auc:.3f}")
g = X[:, IDX["gmGUS"]]
print(f"   gmGUS: highest POF value {g[:62].max():.2f}, lowest control value {g[62:].min():.2f}; "
      f"the groups do not overlap, so any cutoff between them classifies all 114 rows correctly. "
      f"Table 4's gmGUS cutoff 403.733 U/mL is below {int((g[:62] >= 403.733).sum())} of the 62 POF values.")

# ---------------------------------------------------------------------------
obs(6, "Supplementary Table S2 (Kolmogorov-Smirnov, group not stated) vs Table S7")
S2 = [("gmGUS", 0.162), ("Lactobacillus", 0.088), ("Bifidobacterium", 0.074),
      ("Enterococcus", 0.193), ("E. coli", 0.215), ("FSH", 0.096), ("E2", 0.134)]
for name, d_paper in S2:
    out = []
    for label, v in [("all", X[:, IDX[name]]), ("POF", POF[:, IDX[name]]), ("control", CTL[:, IDX[name]])]:
        d = stats.kstest(v, "norm", args=(v.mean(), v.std(ddof=1))).statistic
        out.append(f"{label} {d:.3f}")
    print(f"   {name:15s}: paper D = {d_paper}   S7 D: " + ", ".join(out))

# ---------------------------------------------------------------------------
obs(7, "Rounding and range")
dec = [len(r[c].split(".")[1]) if "." in r[c] else 0 for r in rows for c in COLS]
print(f"   Cells with 2 / 1 / 0 decimals: {dec.count(2)} / {dec.count(1)} / {dec.count(0)} "
      "(trailing zeros not printed).")
print(f"   POF FSH range {POF[:, IDX['FSH']].min()}-{POF[:, IDX['FSH']].max()} U/mL "
      "(inclusion criterion in the Methods: FSH >= 40 IU/L).")
print("   Table S4 gives amenorrhea subgroups of n = 18 and n = 22 (40 women); the POF group has 62.")
