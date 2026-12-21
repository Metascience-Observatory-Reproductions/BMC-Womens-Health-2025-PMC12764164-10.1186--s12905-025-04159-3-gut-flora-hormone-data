"""Regenerate Supplementary Table S7 ("Anonymized Numeric Data") of Zhang et al. 2025,
BMC Women's Health, with NumPy's legacy generator and compare every cell.

Recipe: np.random.seed(42), then for each of the 9 variables, in the table's column order,
np.random.normal(mean, sd, 62) for the POF rows and np.random.normal(mean, sd, 52) for the
control rows, rounded to 2 decimals. One seed, one stream, draws 0-1025.

Writes compare.csv (published, generated, diff for every cell) and exits non-zero unless
every one of the 1026 cells equals the generated value rounded to 2 decimals.
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

N_POF = 62
N_CONTROL = 52

# (column as printed in Table S7, (POF mean, POF sd), (control mean, control sd))
RECIPE = [
    ("Lactobacillus (log CFU/g)",       (8.3, 0.9),    (10.2, 1.2)),
    ("Bifidobacterium (log CFU/g)",     (8.2, 0.9),    (10.1, 1.2)),
    ("Enterococcus (log CFU/g)",        (9.1, 1.1),    (8.8, 1.0)),
    ("Escherichia coli (log CFU/g)",    (10.3, 1.6),   (9.8, 1.3)),
    ("gmGUS activity (U/mL)",           (482, 35),     (1742, 142)),
    ("AMH (ng/mL)",                     (2.4, 0.4),    (12.7, 2.9)),
    ("FSH (U/mL)",                      (73.7, 10.3),  (6.3, 1.2)),
    ("LH (U/L)",                        (42.8, 5.4),   (4.2, 0.9)),
    ("E2 (pmol/L)",                     (45.3, 6.3),   (179.1, 28.6)),
]


def generate():
    """Return {column: array of 114 unrounded values, POF rows first}, plus draw positions."""
    np.random.seed(42)
    out, where, pos = {}, {}, 0
    for col, (m_pof, s_pof), (m_ctl, s_ctl) in RECIPE:
        pof = np.random.normal(m_pof, s_pof, N_POF)
        ctl = np.random.normal(m_ctl, s_ctl, N_CONTROL)
        out[col] = np.concatenate([pof, ctl])
        where[col] = ((pos, pos + N_POF - 1), (pos + N_POF, pos + N_POF + N_CONTROL - 1))
        pos += N_POF + N_CONTROL
    return out, where, pos


def main():
    rows = list(csv.DictReader(open(HERE / "table_s7.csv", newline="")))
    assert len(rows) == N_POF + N_CONTROL
    assert [r["Group"] for r in rows] == ["POF"] * N_POF + ["Control"] * N_CONTROL

    gen, where, n_draws = generate()

    header = ["row", "Group"]
    for col, _, _ in RECIPE:
        header += [f"{col}_published", f"{col}_generated", f"{col}_diff"]

    n_ok = n_all = 0
    per_block = []
    out_rows = []
    for i, r in enumerate(rows):
        line = [r["row"], r["Group"]]
        for col, _, _ in RECIPE:
            pub = float(r[col])
            g = float(gen[col][i])
            d = pub - g
            line += [r[col], repr(g), "0" if d == 0 else f"{d:.2e}"]
            n_all += 1
            n_ok += int(round(g, 2) == pub)
        out_rows.append(line)

    with open(HERE / "compare.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(out_rows)

    for col, (m_pof, s_pof), (m_ctl, s_ctl) in RECIPE:
        for label, sl, (m, s), (a, b) in [
            ("POF", slice(0, N_POF), (m_pof, s_pof), where[col][0]),
            ("Control", slice(N_POF, None), (m_ctl, s_ctl), where[col][1]),
        ]:
            pub = np.array([float(r[col]) for r in rows[sl]])
            ok = int((np.round(gen[col][sl], 2) == pub).sum())
            per_block.append(ok)
            print(f"{col:30s} {label:7s} draws {a:4d}-{b:4d}  normal({m}, {s})  "
                  f"{ok} of {len(pub)}")

    print(f"stream: numpy RandomState seed 42, {n_draws} normal draws")
    print(f"{n_ok} of {n_all} Table S7 cells reproduced (generated value rounded to 2 decimals)")
    sys.exit(0 if n_ok == n_all else 1)


if __name__ == "__main__":
    main()
