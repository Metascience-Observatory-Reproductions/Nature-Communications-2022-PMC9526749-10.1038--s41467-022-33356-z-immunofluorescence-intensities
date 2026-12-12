"""Consistency checks that need no random-number generator.

Reads the transcription PMC9526749-source-data-images.csv and compares it with numbers
printed in the article PDF (Fig. 3, page 7) and the Supplementary Information PDF
(Supplementary Figs. 1 and 3), which are typed in below with their source.
"""

import csv
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "PMC9526749-source-data-images.csv", newline="")))
S1, S3 = "Supplementary Figure 1f,g, l", "Supplementary Figure 3a-f"


def col(r):
    return r["cell"].rstrip("0123456789")


def groups(sheet, letter):
    """Contiguous runs of one label pair in one column, in sheet order."""
    out = []
    for r in rows:
        if r["sheet"] != sheet or col(r) != letter:
            continue
        lab = (r["label_1"].strip(), r["label_2"].strip())
        if not out or out[-1][0] != lab:
            out.append((lab, [], []))
        out[-1][1].append(float(r["value"]))
        out[-1][2].append(int(r["cell"][len(letter):]))
    return [(lab, np.array(v), rr) for lab, v, rr in out]


def column(sheet, letter):
    return np.array([float(r["value"]) for r in rows if r["sheet"] == sheet and col(r) == letter])


def welch(a, b):
    return stats.ttest_ind(a, b, equal_var=False).pvalue        # R's t.test() default


def student(a, b):
    return stats.ttest_ind(a, b, equal_var=True).pvalue


def r_fmt(p):
    """How R's ggpubr/format.pval-style labels in the figure print a P value."""
    return "p< 2.2e-16" if p < 2.2e-16 else f"p={p:.4g}"


n = 0


def item(text):
    global n
    n += 1
    print(f"\n{n}. {text}")


FIG3 = {"Fig 3f": "O", "Fig 3g": "S", "Fig 3h": "W", "Fig 3i": "AA"}

# ------------------------------------------------------------------------------------------
item("Control groups average exactly 1 (Methods: 'mean relative control signal = 1').")
ctrl = []
for letter in FIG3.values():
    ctrl += [(f"Fig.3 {letter}", lab, v) for lab, v, _ in groups("Fig.3", letter) if lab[1] == "EV"]
for letter in "CG":
    ctrl += [(f"Supp1 {letter}", lab, v) for lab, v, _ in groups(S1, letter) if lab[1] == "WT"]
for letter in "HKNQ":
    ctrl += [(f"Supp3 {letter}", lab, v) for lab, v, _ in groups(S3, letter) if lab[0].startswith("EV")]
dev = max(abs(v.mean() - 1) for _, _, v in ctrl)
print(f"   {len(ctrl)} control groups in Fig. 3f-i, Supp. Figs. 1f, 1g, 3c-f; "
      f"largest |mean - 1| = {dev:.1e}")
for letter in "BE":
    for lab, v, _ in groups(S3, letter):
        if lab[0].startswith(("EV", "shCtrl")):
            print(f"   Supp3 {letter} {lab[0]}: mean {v.mean():.6f} (not rescaled to 1)")
treated_means = []
for letter in FIG3.values():
    treated_means += [v.mean() for lab, v, _ in groups("Fig.3", letter) if lab[1] == "OE"]
print(f"   the 16 Fig. 3f-i treated (OE/KD) group means range {min(treated_means):.3f}-{max(treated_means):.3f}")

# ------------------------------------------------------------------------------------------
item("Fig. 3f-i: group sizes in the source data vs the n printed in the figure (article PDF p. 7).")
# Printed under each box, left to right: top row (RNase R -: R-loop EV, OE; damage EV, OE),
# bottom row (RNase R +: ciR-loop EV, OE; damage EV, OE).
PRINTED_N = {"Fig 3f": [85, 73, 82, 81, 78, 76, 76, 83],
             "Fig 3g": [89, 78, 81, 90, 79, 83, 77, 91],
             "Fig 3h": [88, 87, 85, 90, 81, 82, 79, 91],
             "Fig 3i": [76, 80, 72, 75, 77, 79, 73, 79]}
SHEET_ORDER = [0, 1, 4, 5, 2, 3, 6, 7]   # sheet groups: R-loop-, R-loop+ ... -> printed order
same = total = 0
for panel, letter in FIG3.items():
    g = groups("Fig.3", letter)
    sizes = [len(g[i][1]) for i in SHEET_ORDER]
    for k, (a, b) in enumerate(zip(sizes, PRINTED_N[panel])):
        total += 1
        same += a == b
        if a != b:
            lab = g[SHEET_ORDER[k]][0]
            print(f"   {panel} {lab[0]} {lab[1]}: printed n = {b}, source data has {a} cells")
print(f"   {same} of {total} printed n equal the number of cells in the source data")

# ------------------------------------------------------------------------------------------
item("Fig. 3f-i: P values printed in the figure vs t-tests on the published values.")
PRINTED_P = {"Fig 3f": ["p=1.285E-08", "p=1.167E-13", "p=1.306E-14", "p< 2.2e-16"],
             "Fig 3g": ["p=1.069E-12", "p< 2.2e-16", "p< 2.2e-16", "p=4.605E-15"],
             "Fig 3h": ["p< 2.2e-16", "p< 2.2e-16", "p=8.597E-14", "p< 2.2e-16"],
             "Fig 3i": ["p=1.366E-09", "p< 2.2e-16", "p=4.102E-13", "p=1.644E-12"]}
w_ok = s_ok = 0
for panel, letter in FIG3.items():
    g = groups("Fig.3", letter)
    for k in range(4):
        ev, oe = g[2 * k][1], g[2 * k + 1][1]
        pw, ps = welch(ev, oe), student(ev, oe)
        printed = PRINTED_P[panel][k].replace("E", "e")
        w_ok += r_fmt(pw).lower() == printed.lower()
        s_ok += r_fmt(ps).lower() == printed.lower()
        print(f"   {panel} {g[2 * k][0][0]:15s} printed {PRINTED_P[panel][k]:12s} "
              f"Welch {pw:.4g}   Student (equal variances) {ps:.4g}")
print(f"   Welch t-test (R's t.test default) gives the printed value in {w_ok} of 16 comparisons; "
      f"Student's equal-variance test in {s_ok} of 16")

# ------------------------------------------------------------------------------------------
item("Supplementary Fig. 3a-f: group sizes, printed n and 'ns' (Supplementary Information PDF p. 9).")
# Printed n per panel (four boxes each): EV/eIF5A OE 65, 65, 67, 67; shCtrl/sheIF5A 63, 63, 68, 68;
# Smad3 OE 65 x 4; siSmad3 68 x 4; eIF4E OE 65 x 4; sieIF4E 67 x 4. Every comparison is marked 'ns'.
PRINTED_N3 = {"B": [65, 65, 67, 67], "E": [63, 63, 68, 68], "H": [65] * 4, "K": [68] * 4,
              "N": [65] * 4, "Q": [67] * 4}
for letter in "BEHKNQ":
    g = groups(S3, letter)
    sizes = sorted(len(v) for _, v, _ in g)
    p_r = welch(g[0][1], g[2][1])
    p_d = welch(g[1][1], g[3][1])
    print(f"   {g[0][0][0].split('_')[0]:6s} vs {g[2][0][0].split('_')[0]:8s} (column {letter}): "
          f"group sizes {sizes}, printed n {sorted(PRINTED_N3[letter])}; "
          f"Welch P R-loop {p_r:.3f}, damage {p_d:.3f}")

# ------------------------------------------------------------------------------------------
item("Supplementary Fig. 1f, g: WT vs Si (printed 'p< 2.2e-16').")
for letter in "CG":
    g = groups(S1, letter)
    for k in range(3):
        print(f"   column {letter} {g[k][0][0]:11s} WT n={len(g[k][1])}, Si n={len(g[k + 3][1])}, "
              f"Welch P = {welch(g[k][1], g[k + 3][1]):.2e}")

# ------------------------------------------------------------------------------------------
item("Columns that share a seed are exact linear functions of each other (no generator needed).")
# x = c + d * y over the first cells of two columns; residuals near 1e-15 mean that both
# columns are affine maps of the same sequence of numbers.
PAIRS = [("Supp1 C rows 3-67 vs Supp1 G rows 3-67", column(S1, "C")[:65], column(S1, "G")[:65]),
         ("Supp1 C rows 3-67 vs Supp3 H rows 3-67", column(S1, "C")[:65], column(S3, "H")[:65]),
         ("Supp3 N rows 3-67 vs Supp3 Q rows 3-67", column(S3, "N")[:65], column(S3, "Q")[:65])]
for name, x, y in PAIRS:
    A = np.vstack([np.ones_like(y), y]).T
    coef, *_ = np.linalg.lstsq(A, x, rcond=None)
    res = np.abs(A @ coef - x).max()
    r = np.corrcoef(x, y)[0, 1]
    print(f"   {name}: Pearson r = {r:.12f}, largest residual of the linear fit {res:.1e}")
x, y = column(S1, "C")[:65], column(S1, "K")[:65]
print(f"   for comparison, Supp1 C vs Supp1 K (not reproduced) rows 3-67: r = {np.corrcoef(x, y)[0, 1]:.3f}")

# ------------------------------------------------------------------------------------------
item("Columns not reproduced (screen/seed_search_100k.txt: no R seed 0-100000 hits them).")
for sheet, letters in [("Fig.3", ["B", "E", "H", "K"]), (S1, ["K"])]:
    for letter in letters:
        v = column(sheet, letter)
        print(f"   {sheet} column {letter}: {len(v)} cells, mean {v.mean():.3f}")

# ------------------------------------------------------------------------------------------
kit = HERE / "rngdetect_replay_kit" / "published_values.csv"
if kit.exists():
    item("The screen's parsed values (rngdetect_replay_kit/published_values.csv) vs this transcription.")
    tr = {(r["sheet"], r["cell"]): float(r["value"]) for r in rows}
    k_rows = list(csv.DictReader(open(kit, newline="")))
    agree = 0
    for r in k_rows:
        sheet = r["location"].split("[")[1].split("]")[0]
        cell = r["location"].split("] ")[1]
        agree += tr.get((sheet, cell)) == float(r["published"])
    print(f"   {agree} of {len(k_rows)} values in the kit equal the transcription")
