"""Search R's default generator (set.seed(s); rnorm) for the columns that are NOT reproduced.

For every group of the unflagged columns (Fig. 3a-e, Supplementary Figs. 1l, 3a, 3b, 3d),
the first 20 cells are compared with every 20-draw window of the first 1,500 standard
normals of set.seed(s), s = 0..N. A hit is |Pearson r| > 0.9999, i.e. the 20 cells are an
affine map of 20 consecutive draws (any mean and SD, as in the reproduced columns).
Normals use scipy's ndtri on R's uniforms, which equals qnorm to ~1e-15 (enough for r).

    python screen/seed_search.py 100000 > screen/seed_search_100k.txt
    python screen/seed_search.py 1300 --positive-control    # a reproduced column: hits seed 1234
"""
import csv
import sys
from pathlib import Path

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from scipy.special import ndtri

N = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 100000
L, W = 1500, 20
HERE = Path(__file__).resolve().parent.parent
UNFLAGGED = {("Fig.3", "B"), ("Fig.3", "E"), ("Fig.3", "H"), ("Fig.3", "K"),
             ("Supplementary Figure 1f,g, l", "K"), ("Supplementary Figure 3a-f", "B"),
             ("Supplementary Figure 3a-f", "E"), ("Supplementary Figure 3a-f", "K")}
if "--positive-control" in sys.argv:
    UNFLAGGED = {("Supplementary Figure 3a-f", "H")}


def r_normals(seed):
    """First L standard normals of R's set.seed(seed); rnorm()."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    rs = np.random.RandomState()
    rs.set_state(("MT19937", np.array(words[1:], dtype=np.uint32), 624, 0, 0.0))
    u = rs.randint(0, 2**32, size=2 * L, dtype=np.uint32).astype(np.float64) * 2.3283064365386963e-10
    big = 134217728.0
    return ndtri((np.floor(big * u[0::2]) + u[1::2]) / big)


groups = []
for r in csv.DictReader(open(HERE / "PMC9526749-source-data-images.csv", newline="")):
    key = (r["sheet"], r["cell"].rstrip("0123456789"))
    if key not in UNFLAGGED:
        continue
    lab = (key, r["label_1"], r["label_2"])
    if not groups or groups[-1][0] != lab:
        groups.append((lab, r["cell"], []))
    groups[-1][2].append(float(r["value"]))
targets = [(lab, cell, np.array(v[:W])) for lab, cell, v in groups if len(v) >= W]
T = np.array([(v - v.mean()) / np.linalg.norm(v - v.mean()) for _, _, v in targets])
print(f"{len(targets)} groups (first {W} cells each), seeds 0-{N}, draws 0-{L - 1}", flush=True)

hits = 0
for seed in range(N + 1):
    win = sliding_window_view(r_normals(seed), W)
    win = win - win.mean(1, keepdims=True)
    win /= np.linalg.norm(win, axis=1, keepdims=True)
    for p, k in np.argwhere(np.abs(win @ T.T) > 0.9999):
        hits += 1
        print(f"HIT seed {seed} draw {p}: {targets[k][0][0]} {targets[k][0][1:]} from cell {targets[k][1]}",
              flush=True)
print(f"done: {hits} hits")
