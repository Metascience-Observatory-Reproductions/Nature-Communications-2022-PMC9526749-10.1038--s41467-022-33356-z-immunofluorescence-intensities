"""Print the README's "Blocks by seed" table from compare.csv (run replay.py first).

A block is one group of cells (one label pair in one column), drawn as consecutive
standard normals. Draws are 0-based positions in the set.seed() stream.
"""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "compare.csv", newline="")))


def ranges(pos):
    pos = sorted(set(pos))
    out, start, prev = [], pos[0], pos[0]
    for p in pos[1:]:
        if p != prev + 1:
            out.append((start, prev))
            start = p
        prev = p
    out.append((start, prev))
    return ", ".join(f"{a}-{b}" if a != b else f"{a}" for a, b in out)


blocks = []                      # (seed, panel, column, first cell, last cell, draws)
for r in rows:
    key = (r["seed"], r["panel"], r["cell"].rstrip("0123456789"), r["label_1"].strip(), r["label_2"].strip())
    if not blocks or blocks[-1][0] != key:
        blocks.append([key, r["cell"], r["cell"], []])
    blocks[-1][2] = r["cell"]
    blocks[-1][3].append(int(r["draw"]))

print("| seed | generator | blocks | cells | draws used | where |")
print("|---|---|---|---|---|---|")
tot_b = tot_c = 0
for seed in sorted({b[0][0] for b in blocks}, key=int):
    mine = [b for b in blocks if b[0][0] == seed]
    where = {}
    for (s, panel, col, _, _), first, last, draws in mine:
        w = where.setdefault(panel.replace("Supplementary Figure", "Supp. Fig."), [[], []])
        if w[0] and int(w[0][-1][1][len(col):]) + 1 == int(first[len(col):]):
            w[0][-1][1] = last                     # rows continue the previous block
        else:
            w[0].append([first, last])
        w[1] += draws
    where_txt = "; ".join(f"{p} {', '.join(f'{a}:{b}' for a, b in w[0])} (draws {min(w[1])}-{max(w[1])})"
                          for p, w in where.items())
    n_cells = sum(len(b[3]) for b in mine)
    tot_b += len(mine)
    tot_c += n_cells
    print(f"| {seed} | R `rnorm` | {len(mine)} | {n_cells} | {ranges([d for b in mine for d in b[3]])} | {where_txt} |")
print(f"| **total** | | **{tot_b}** | **{tot_c}** | | |")
