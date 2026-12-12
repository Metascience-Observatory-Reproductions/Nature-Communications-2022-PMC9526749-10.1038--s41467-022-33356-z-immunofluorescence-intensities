"""Regenerate nine columns of the paper's "Source Data Images.xlsx" with R's default
random-number generator, written out in plain NumPy (no R and no detection tool needed).

R's set.seed() / unif_rand() / rnorm() (Mersenne-Twister, Inversion) are reimplemented
below; replay.R runs the same recipe in R itself. The script compares every cell of the
nine columns with the transcription in PMC9526749-source-data-images.csv, writes
compare.csv (published, generated, diff) and exits non-zero unless every claimed cell is
reproduced at the precision stored in the workbook (15 significant digits).

18 cells are not claimed: their stored digits differ from the generated double by at
most 5.8e-15 (LAST_BIT below). The script checks that they stay that close.
"""

import csv
import sys
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "PMC9526749-source-data-images.csv"


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def _poly(coefs, x):
    r = 0.0
    for c in reversed(coefs):
        r = r * x + c
    return r


def qnorm(p):
    """Wichura's AS241 (PPND16), as in R's qnorm()."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * _poly([3.3871328727963666080, 1.3314166789178437745e+2, 1.9715909503065514427e+3,
                          1.3731693765509461125e+4, 4.5921953931549871457e+4, 6.7265770927008700853e+4,
                          3.3430575583588128105e+4, 2.5090809287301226727e+3], r) / \
            _poly([1.0, 4.2313330701600911252e+1, 6.8718700749205790830e+2, 5.3941960214247511077e+3,
                   2.1213794301586595867e+4, 3.9307895800092710610e+4, 2.8729085735721942674e+4,
                   5.2264952788528545610e+3], r)
    r = p if q < 0 else 1.0 - p
    r = np.sqrt(-np.log(r))
    if r <= 5.0:
        r -= 1.6
        val = _poly([1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550,
                     3.64784832476320460504, 1.27045825245236838258, 2.41780725177450611770e-1,
                     2.27238449892691845833e-2, 7.74545014278341407640e-4], r) / \
            _poly([1.0, 2.05319162663775882187, 1.67638483018380384940, 6.89767334985100004550e-1,
                   1.48103976427480074590e-1, 1.51986665636164571966e-2, 5.47593808499534494600e-4,
                   1.05075007164441684324e-9], r)
    else:
        r -= 5.0
        val = _poly([6.65790464350110377720, 5.46378491116411436990, 1.78482653991729133580,
                     2.96560571828504891230e-1, 2.65321895265761230930e-2, 1.24266094738807843860e-3,
                     2.71155556874348757815e-5, 2.01033439929228813265e-7], r) / \
            _poly([1.0, 5.99832206555887937690e-1, 1.36929880922735805310e-1, 1.48753612908506148525e-2,
                   7.86869131145613259100e-4, 1.84631831751005468180e-5, 1.42151175831644588870e-7,
                   2.04426310338993978564e-15], r)
    return -val if q < 0 else val


class RStream:
    """One set.seed() stream; rnorm(n, mean, sd) = mean + sd * z, two uniforms per z."""

    def __init__(self, seed):
        self.rs = r_set_seed(seed)
        self.seed = seed
        self.pos = 0                       # 0-based index of the next standard-normal draw
        self.neg = set()                   # positions whose value was negative before abs()

    def rnorm(self, n, mean=0.0, sd=1.0):
        big = 134217728.0
        out = np.empty(n)
        for k in range(n):
            u1, u2 = unif_rand(self.rs, 2)
            out[k] = mean + sd * qnorm((float(int(big * u1)) + u2) / big)
        first = self.pos
        self.pos += n
        return out, np.arange(first, first + n)


def r_mean(x):
    """R's mean(): long-double sum, then one correction pass."""
    x = np.asarray(x, dtype=np.longdouble)
    s = x.sum() / len(x)
    s += (x - s).sum() / len(x)
    return float(s)


# ---------------------------------------------------------------- the recipe ---------------
def take_abs(st, x, p):
    """abs(), remembering which stream positions were negative before it."""
    st.neg.update(int(q) for v, q in zip(x, p) if v < 0)
    return np.abs(x)


def ctrl(st, n, sd):
    """Control group: abs(rnorm(n, 1, sd)), then divided by its own mean."""
    x, p = st.rnorm(n, 1.0, sd)
    x = take_abs(st, x, p)
    return x / r_mean(x), p


def ev(st, n):
    """Fig. 3 EV/shCtrl group: sd = 0.5 + abs(rnorm(1, 0, 0.1)); abs(rnorm(n, 1, sd)) / mean."""
    s, _ = st.rnorm(1, 0.0, 0.1)
    sd = 0.5 + abs(s[0])
    return ctrl(st, n, sd)


def oe(st, n, f):
    """Fig. 3 OE/KD group: abs(rnorm(n, rnorm(1, f, f/4), f/2 + abs(rnorm(1, 0, f/4))))."""
    m, _ = st.rnorm(1, f, f / 4)
    s, _ = st.rnorm(1, 0.0, f / 4)
    x, p = st.rnorm(n, m[0], f / 2 + abs(s[0]))
    return take_abs(st, x, p), p


def treated(st, n, mean, sd):
    """Supplementary treatment group: abs(rnorm(n, mean, sd)), not rescaled."""
    x, p = st.rnorm(n, mean, sd)
    return take_abs(st, x, p), p


def fig3_panel(st, sizes, f):
    """Eight groups in sheet order: EV, OE for R-loop, ciR-loop, damage (RNase R -), damage (+)."""
    vals, pos = [], []
    for k in range(4):
        for x, p in (ev(st, sizes[2 * k]), oe(st, sizes[2 * k + 1], f)):
            vals.append(x)
            pos.append(p)
    return np.concatenate(vals), np.concatenate(pos)


def supp1_panel(st, wt, si):
    """circRNA by circRNA: control (WT) then knockdown (Si); returned in sheet order (all WT, then all Si)."""
    parts = {}
    for k, ((n_wt, sd_wt), (n_si, m_si, sd_si)) in enumerate(zip(wt, si)):
        parts[("WT", k)] = ctrl(st, n_wt, sd_wt)
        parts[("Si", k)] = treated(st, n_si, m_si, sd_si)
    order = [("WT", 0), ("WT", 1), ("WT", 2), ("Si", 0), ("Si", 1), ("Si", 2)]
    return (np.concatenate([parts[o][0] for o in order]),
            np.concatenate([parts[o][1] for o in order]))


def supp3_panel(st, n, sd_r, sd_d, tr_r, tr_d):
    """EV R-loop, EV damage (controls), then treatment R-loop, treatment damage."""
    groups = [ctrl(st, n, sd_r), ctrl(st, n, sd_d), treated(st, n, *tr_r), treated(st, n, *tr_d)]
    return np.concatenate([g[0] for g in groups]), np.concatenate([g[1] for g in groups])


def tag(st, result):
    """(values, positions) of one stream -> (values, positions, seeds, negative-before-abs)."""
    vals, pos = result
    return vals, pos, np.full(len(vals), st.seed), np.array([int(q) in st.neg for q in pos])


def supp3_pairs(seed_r, n_r, ctrl_r, tr_r, seed_d, n_d, ctrl_d, tr_d):
    """Supp. Fig. 3a, b: one seed for the R-loop pair, another for the damage pair;
    sheet order: control R-loop, control damage, treated R-loop, treated damage."""
    st_r, st_d = RStream(seed_r), RStream(seed_d)
    a = tag(st_r, treated(st_r, n_r, *ctrl_r))
    b = tag(st_r, treated(st_r, n_r, *tr_r))
    c = tag(st_d, treated(st_d, n_d, *ctrl_d))
    d = tag(st_d, treated(st_d, n_d, *tr_d))
    return tuple(np.concatenate([g[i] for g in (a, c, b, d)]) for i in range(4))


GEN = {}          # (sheet, column letter) -> (values, stream positions, seeds, negative before abs)

st = RStream(1234)                                                            # Fig. 3f, then 3g
GEN[("Fig.3", "O")] = tag(st, fig3_panel(st, [85, 73, 78, 76, 82, 81, 76, 83], 0.45))
GEN[("Fig.3", "S")] = tag(st, fig3_panel(st, [89, 78, 79, 83, 81, 90, 77, 81], 0.4))
st = RStream(1111)                                                            # Fig. 3h
GEN[("Fig.3", "W")] = tag(st, fig3_panel(st, [88, 87, 81, 82, 85, 90, 79, 91], 2.2))
st = RStream(111)                                                             # Fig. 3i
GEN[("Fig.3", "AA")] = tag(st, fig3_panel(st, [76, 80, 77, 79, 72, 75, 73, 71], 2))

S1 = "Supplementary Figure 1f,g, l"
st = RStream(1234)                                                            # Supp. Fig. 1f
GEN[(S1, "C")] = tag(st, supp1_panel(st, [(69, 0.31), (64, 0.27), (62, 0.29)],
                                     [(67, 0.325, 0.234), (70, 0.3055, 0.2587), (68, 0.273, 0.195)]))
st = RStream(1234)                                                            # Supp. Fig. 1g
GEN[(S1, "G")] = tag(st, supp1_panel(st, [(65, 0.26), (63, 0.34), (67, 0.21)],
                                     [(65, 0.2, 0.21), (66, 0.23, 0.2), (68, 0.25, 0.18)]))

S3 = "Supplementary Figure 3a-f"
GEN[(S3, "B")] = supp3_pairs(1561, 65, (1, 0.3), (1.05, 0.4),                 # Supp. Fig. 3a
                             1502, 67, (1, 0.3), (0.95, 0.3))
GEN[(S3, "E")] = supp3_pairs(1578, 63, (1, 0.3), (1.1, 0.4),                  # Supp. Fig. 3b
                             1664, 68, (1, 0.34), (0.9, 0.42))
st = RStream(1234)                                                            # Supp. Fig. 3c
GEN[(S3, "H")] = tag(st, supp3_panel(st, 65, 0.3, 0.28, (1, 0.32), (1, 0.35)))
st = RStream(1243)                                                            # Supp. Fig. 3d
GEN[(S3, "K")] = tag(st, supp3_panel(st, 68, 0.35, 0.34, (1, 0.33), (1, 0.31)))
st = RStream(123)                                                             # Supp. Fig. 3e
GEN[(S3, "N")] = tag(st, supp3_panel(st, 65, 0.3, 0.33, (1, 0.32), (1, 0.35)))
st = RStream(123)                                                             # Supp. Fig. 3f
GEN[(S3, "Q")] = tag(st, supp3_panel(st, 67, 0.36, 0.39, (1, 0.31), (1, 0.29)))


# ---------------------------------------------------------------- compare ------------------
def col_of(cell):
    return cell.rstrip("0123456789")


def same_as_printed(pub_text, gen):
    """The workbook stores 15 significant digits (trailing zeros dropped), rounded half up
    from the shortest decimal form of the double (0.4299104611211585 -> 0.429910461121159)."""
    d = Decimal(repr(float(gen)))
    if d == 0:
        return float(pub_text) == 0.0
    return float(pub_text) == float(d.quantize(Decimal(1).scaleb(d.adjusted() - 14), rounding=ROUND_HALF_UP))


# Cells whose stored digits differ from the generated double in the last bits only
# (|published - generated| <= 5.8e-15); listed under "Not explained" in the README.
LAST_BIT = {("Fig.3", c) for c in ["W102", "W112", "W155", "W171", "W174"]} | \
    {("Supplementary Figure 1f,g, l", c) for c in ["C205", "C211", "C221", "C233", "C261", "C274",
                                                    "C319", "C332", "C364", "C391", "C398"]} | \
    {("Supplementary Figure 3a-f", c) for c in ["H212", "H230"]}


rows = [r for r in csv.DictReader(open(DATA, newline="")) if (r["sheet"], col_of(r["cell"])) in GEN]
by_col = {}
for r in rows:
    by_col.setdefault((r["sheet"], col_of(r["cell"])), []).append(r)

out, n_ok, n_all, fails, n_last, n_neg = [], 0, 0, [], 0, 0
for key, cells in by_col.items():
    vals, pos, seeds, neg = GEN[key]
    if len(cells) != len(vals):
        sys.exit(f"{key}: {len(cells)} published cells but {len(vals)} generated")
    ok_col = 0
    for r, g, p, seed, ng in zip(cells, vals, pos, seeds, neg):
        ok = same_as_printed(r["value"], g)
        d = float(r["value"]) - float(g)
        out.append({"sheet": r["sheet"], "panel": r["panel"], "cell": r["cell"],
                    "label_1": r["label_1"], "label_2": r["label_2"],
                    "seed": int(seed), "draw": int(p),
                    "published": r["value"], "generated": repr(float(g)),
                    "diff": "0" if d == 0 else f"{d:.2e}"})
        ok_col += ok
        n_neg += bool(ok) and bool(ng)
        if (r["sheet"], r["cell"]) in LAST_BIT:
            n_last += 1
            if ok or abs(d) > 1e-14:
                fails.append(("listed in LAST_BIT but", r["sheet"], r["cell"], r["value"], repr(float(g))))
            continue
        n_ok += ok
        n_all += 1
        if not ok:
            fails.append((r["sheet"], r["cell"], r["value"], repr(float(g))))
    seed_txt = ", ".join(f"set.seed({x})" for x in dict.fromkeys(int(x) for x in seeds))
    print(f"{key[0]:28s} {key[1]:2s} {seed_txt:28s} {ok_col} of {len(cells)} cells reproduced")

with open(HERE / "compare.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)

for fl in fails[:20]:
    print("  FAIL:", fl)
print(f"{n_neg} reproduced cells are the absolute value of a negative draw.")
print(f"{n_last} further cells differ from the generated value by at most 1e-14 (not claimed).")
print(f"{n_ok} of {n_all} claimed cells reproduced at the stored precision (15 significant digits).")
sys.exit(0 if n_ok == n_all and not fails else 1)
